"""Targeted single-parent BAM measurements using samtools and bcftools.

No variant absence is converted to a reference genotype. Coordinates are one-based
in result keys; BED intervals are zero-based, half-open. No biological labels or
PAV genotypes are inferred here.
"""
from __future__ import annotations

import math
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

from .bam_check import _is_depth_deletion


class BamInputError(ValueError):
    """An input or external-tool failure with a corrective diagnostic."""


def _run(args: list[str]) -> str:
    proc = subprocess.run(args, capture_output=True, text=True)
    if proc.returncode:
        raise BamInputError(f"{' '.join(args[:2])} failed: {proc.stderr.strip()}. "
                            "Check reference assembly, coordinate sorting and BAM index; "
                            "rebuild with samtools index if needed.")
    return proc.stdout


def _preflight(bam: Path, reference: Path) -> dict[str, tuple[int, int, int, int]]:
    for binary in ('samtools', 'bcftools'):
        if shutil.which(binary) is None:
            raise BamInputError(f"Missing {binary} on PATH; install samtools and bcftools before BAM typing.")
    for path, label in ((bam, 'BAM'), (reference, 'reference FASTA')):
        if not path.is_file():
            raise BamInputError(f"{label} does not exist: {path}")
    indexes = [Path(str(bam) + suffix) for suffix in ('.bai', '.csi')]
    indexes += [bam.with_suffix(suffix) for suffix in ('.bai', '.csi')]
    if not any(p.is_file() for p in indexes):
        raise BamInputError(f"Missing BAM .bai/.csi index for {bam}; run samtools index '{bam}'.")
    fai = Path(str(reference) + '.fai')
    if not fai.is_file():
        raise BamInputError(f"Missing FASTA index {fai}; run samtools faidx '{reference}'.")
    if reference.suffix.lower() in ('.gz', '.bgz', '.bgzf'):
        raise BamInputError('Use an uncompressed reference FASTA with its .fai index for indexed REF validation.')
    try:
        lengths = {}
        for line in fai.read_text().splitlines():
            fields = line.split('\t')
            lengths[fields[0]] = tuple(int(x) for x in fields[1:5])
        if any(len(v) != 4 or v[0] < 1 or v[1] < 0 or v[2] < 1 or v[3] < v[2]
               for v in lengths.values()):
            raise ValueError('invalid index dimensions')
    except (OSError, ValueError, IndexError) as exc:
        raise BamInputError(f"Invalid FASTA index {fai}; rebuild using samtools faidx: {exc}") from exc
    _run(['samtools', 'quickcheck', '-v', str(bam)])
    header = _run(['samtools', 'view', '-H', str(bam)])
    sequences, samples = {}, set()
    for line in header.splitlines():
        fields = dict(f.split(':', 1) for f in line.split('\t')[1:] if ':' in f)
        if line.startswith('@SQ\t'):
            try:
                sequences[fields['SN']] = int(fields['LN'])
            except (KeyError, ValueError) as exc:
                raise BamInputError('Malformed BAM @SQ header; regenerate the BAM with a valid sequence dictionary.') from exc
        elif line.startswith('@RG\t') and fields.get('SM'):
            samples.add(fields['SM'])
    if len(samples) > 1:
        raise BamInputError('BAM contains multiple SM samples; provide a single-parent BAM, split by sample first.')
    problems = []
    for chrom in (f'Chr{i}' for i in range(1, 13)):
        if chrom not in sequences or chrom not in lengths:
            problems.append(f'{chrom} missing from BAM @SQ or FASTA .fai')
        elif sequences[chrom] != lengths[chrom][0]:
            problems.append(f'{chrom} length BAM={sequences[chrom]} FASTA={lengths[chrom][0]}')
    if problems:
        raise BamInputError('MSU7 Chr1..Chr12 compatibility check failed: ' + '; '.join(problems)
                            + '. Use the matching MSU7 reference and aligned BAM; chromosome aliases are not silently renamed.')
    # A successful indexed region query checks more than index-file existence.
    _run(['samtools', 'view', '-c', str(bam), 'Chr1:1-1'])
    return lengths


def _sequence(reference: Path, index: dict, chrom: str, start: int, end: int) -> str:
    """Read zero-based FASTA interval through the existing .fai; no new index."""
    length, offset, bases, width = index[chrom]
    if not 0 <= start < end <= length:
        raise BamInputError(f'Target {chrom}:{start + 1}-{end} lies outside the reference contig.')
    chunks = []
    with reference.open('rb') as handle:
        while start < end:
            count = min(end - start, bases - start % bases)
            handle.seek(offset + (start // bases) * width + start % bases)
            chunks.append(handle.read(count).decode('ascii').upper())
            start += count
    return ''.join(chunks)


def _verify_ref(site: dict, reference: Path, index: dict) -> bool:
    ref, chrom = site['ref'].upper(), site['chrom']
    start, size = int(site['pos']) - 1, int(site['ref_len'])
    if re.fullmatch('[ACGTN]+', ref):
        return len(ref) == size and _sequence(reference, index, chrom, start, start + size) == ref
    shortened = re.fullmatch(r'([ACGTN]+)\.\.\.([ACGTN]+)\((\d+)BP\)', ref)
    if shortened and int(shortened[3]) == size:
        left, right = shortened[1], shortened[2]
        return (size >= len(left) + len(right)
                and _sequence(reference, index, chrom, start, start + len(left)) == left
                and _sequence(reference, index, chrom, start + size - len(right), start + size) == right)
    return False


def _number(value: str | None) -> float | int | None:
    if value is None or value == '.':
        return None
    try:
        result = float(value)
        if result < 0 or not math.isfinite(result):
            return None
        return int(result) if result.is_integer() else result
    except ValueError:
        return None


def _gq(fmt: dict[str, str]) -> float | int | None:
    quality = _number(fmt.get('GQ'))
    if quality is not None:
        return quality
    # PL is a likelihood measurement, not a made-up confidence for an absent call.
    gt = re.fullmatch(r'(\d+)[/|](\d+)', fmt.get('GT', ''))
    pls = [_number(x) for x in fmt.get('PL', '').split(',')]
    if not gt or len(pls) < 2 or any(x is None for x in pls):
        return None
    a, b = sorted(map(int, gt.groups()))
    called = b * (b + 1) // 2 + a
    if called >= len(pls):
        return None
    return max(0, min(v for i, v in enumerate(pls) if i != called) - pls[called])


def _call(bam: Path, reference: Path, sites: list[dict], mapq: int, folder: Path) -> list[dict]:
    bed, output = folder / 'targets.bed', folder / 'calls.vcf'
    intervals = sorted({(s['chrom'], int(s['bed_start']), int(s['bed_end'])) for s in sites})
    bed.write_text(''.join(f'{c}\t{a}\t{b}\n' for c, a, b in intervals))
    pileup = ['bcftools', 'mpileup', '-Ou', '-R', str(bed), '-f', str(reference),
              '-q', str(mapq), '-a', 'FORMAT/DP,FORMAT/AD', str(bam)]
    # Preserve the unseen-allele PL vector at reference sites; call otherwise
    # drops PL and GQ when emitting ALT='.'. Placeholder ALT is removed below.
    caller = ['bcftools', 'call', '-m', '-a', 'GQ', '--keep-unseen-allele', '-Ov']
    with (folder / 'pileup.log').open('w+') as pe, (folder / 'call.log').open('w+') as ce, output.open('w') as out:
        first = subprocess.Popen(pileup, stdout=subprocess.PIPE, stderr=pe)
        try:
            second = subprocess.Popen(caller, stdin=first.stdout, stdout=out, stderr=ce)
        except BaseException:
            first.stdout.close()
            first.terminate()
            first.wait()
            raise
        first.stdout.close()
        status2, status1 = second.wait(), first.wait()
        if status1 or status2:
            pe.seek(0)
            ce.seek(0)
            raise BamInputError(f'bcftools targeted calling failed: {pe.read().strip()} {ce.read().strip()}. '
                                'Check BAM/reference compatibility and installed bcftools support for FORMAT/GQ.')
    records = []
    for line in output.read_text().splitlines():
        if line.startswith('#CHROM') and len(line.split('\t')) != 10:
            raise BamInputError('bcftools produced multiple samples; provide one parent sample per BAM.')
        if line.startswith('#'):
            continue
        f = line.split('\t')
        if len(f) != 10:
            raise BamInputError('Unexpected bcftools output: expected exactly one sample.')
        fmt = dict(zip(f[8].split(':'), f[9].split(':')))
        records.append(dict(chrom=f[0], pos=int(f[1]), ref=f[3].upper(), alt=f[4].upper(), fmt=fmt))
    return records


def _short(site: dict, records: list[dict]) -> dict | None:
    chrom, pos, ref, alt = site['chrom'], int(site['pos']), site['ref'].upper(), site['alt'].upper()
    candidates, conflict = [], False
    for record in records:
        if record['chrom'] != chrom or not (record['pos'] < pos + len(ref)
                                           and record['pos'] + len(record['ref']) > pos):
            continue
        fmt = record['fmt']
        alleles = record['alt'].split(',')
        exact = record['pos'] == pos and record['ref'] == ref and alt in alleles
        called = re.fullmatch(r'(\d+)[/|](\d+)', fmt.get('GT', ''))
        foreign = called and any(int(n) > 0 and (int(n) > len(alleles)
                                 or not exact or alleles[int(n) - 1] != alt) for n in called.groups())
        conflict = conflict or bool(foreign)
        monomorphic = all(a in ('.', '<*>', '<NON_REF>') for a in alleles)
        if record['pos'] == pos and (exact or monomorphic and ref.startswith(record['ref'])):
            candidates.append((record, exact))
    if conflict:
        return dict(gt='./.', dp=None, gq=None, ref=ref, alt=alt, reason='allele_mismatch')
    if not candidates:
        return None
    record, exact = max(candidates, key=lambda x: (x[1], _number(x[0]['fmt'].get('DP')) or 0))
    fmt, gt = record['fmt'], record['fmt'].get('GT', './.')
    match = re.fullmatch(r'(\d+)([/|])(\d+)', gt)
    if not match:
        gt = './.'
    elif exact:
        target = record['alt'].split(',').index(alt) + 1
        values = [int(match[1]), int(match[3])]
        gt = match[2].join('1' if x == target else '0' for x in values)
    elif gt not in ('0/0', '0|0'):
        gt = './.'
    dp, gq = _number(fmt.get('DP')), _gq(fmt)
    if not exact and len(ref) > 1 and gt in ('0/0', '0|0'):
        # A monomorphic anchor alone says nothing about downstream REF bases.
        # Require explicit, quality-bearing reference calls throughout the span.
        base_calls = []
        for offset, base in enumerate(ref):
            matching = [r for r in records if r['chrom'] == chrom and r['pos'] == pos + offset
                        and r['ref'] == base and r['fmt'].get('GT') in ('0/0', '0|0')
                        and all(a in ('.', '<*>', '<NON_REF>') for a in r['alt'].split(','))]
            if not matching:
                return None
            base_calls.append(matching[0]['fmt'])
        depths, qualities = ([_number(f.get('DP')) for f in base_calls],
                             [_gq(f) for f in base_calls])
        dp = min(depths) if all(v is not None for v in depths) else None
        gq = min(qualities) if all(v is not None for v in qualities) else None
    return dict(gt=gt, dp=dp, gq=gq, ref=ref, alt=alt if exact else '.')


def _depth(bam: Path, chrom: str, start: int, end: int, mapq: int, folder: Path) -> float:
    if end <= start:
        return 0.0
    bed = folder / 'depth.bed'
    bed.write_text(f'{chrom}\t{start}\t{end}\n')
    # -b prevents scanning the chromosome; explicit denominator includes all zeros.
    output = _run(['samtools', 'depth', '-a', '-Q', str(mapq), '-b', str(bed),
                   '-r', f'{chrom}:{start + 1}-{end}', str(bam)])
    total = sum(int(line.split('\t')[2]) for line in output.splitlines() if line)
    return total / (end - start)


def _pav(bam: Path, site: dict, mapq: int, index: dict, folder: Path) -> dict:
    chrom, pos = site['chrom'], int(site['pos'])
    length = index[chrom][0]
    if _is_depth_deletion(site):
        # Skip the common VCF anchor: body is BED [start+1, end).
        start, end = int(site['bed_start']), int(site['bed_end'])
        body = _depth(bam, chrom, start + 1, end, 20, folder)
        flank_intervals = [(max(0, start - 500), start), (end, min(length, end + 500))]
        bases = sum(b - a for a, b in flank_intervals)
        flank = sum(_depth(bam, chrom, a, b, 20, folder) * (b - a)
                    for a, b in flank_intervals if b > a) / bases if bases else 0.0
        return dict(body_dp=body, flank_dp=flank,
                    mapq20_body_dp=body)
    dp = _depth(bam, chrom, pos - 1, pos, 0, folder)
    output = _run(['samtools', 'view', '-F', '1796', '-q', str(mapq), str(bam),
                   f'{chrom}:{max(1, pos - 10)}-{min(length, pos + 10)}'])
    cigars = [line.split('\t')[5] for line in output.splitlines() if line]
    return dict(dp=dp, softclip_frac=sum('S' in c for c in cigars) / len(cigars) if cigars else None)


def read_bam(bam: Path, reference: Path, sites: list[dict], mapq: int) -> dict[tuple, dict[str, Any]]:
    """Return explicit short calls or raw PAV measurements for curated targets.

    Missing short calls are omitted. REF conflicts return a missing GT and a reason.
    Shared coordinates use (chrom, pos, ref, alt) keys; others use (chrom, pos).
    Preflight failures raise BamInputError; mapq filters short calls and anchor reads.
    Deletion body and 500 bp flanks always use MAPQ >= 20.
    """
    bam, reference = Path(bam).expanduser().resolve(), Path(reference).expanduser().resolve()
    if isinstance(mapq, bool) or not isinstance(mapq, int) or not 0 <= mapq <= 255:
        raise BamInputError('mapq must be an integer between 0 and 255.')
    index = _preflight(bam, reference)
    result, valid, seen = {}, [], set()
    definitions = {}
    for site in sites:
        definitions.setdefault((site['chrom'], int(site['pos'])), set()).add((site['ref'], site['alt']))

    def key_for(site: dict) -> tuple:
        coordinate = site['chrom'], int(site['pos'])
        return coordinate + (site['ref'], site['alt']) if len(definitions[coordinate]) > 1 else coordinate
    for site in sites:
        chrom, pos = site['chrom'], int(site['pos'])
        if chrom not in index or not 1 <= pos <= index[chrom][0]:
            raise BamInputError(f'Target {chrom}:{pos} is outside the indexed reference.')
        start, end = int(site['bed_start']), int(site['bed_end'])
        if start != pos - 1 or end - start != int(site['ref_len']) or end > index[chrom][0]:
            raise BamInputError(f'Invalid curated BED/REF length for {chrom}:{pos}.')
        key = key_for(site)
        if key in seen:
            continue
        seen.add(key)
        if not _verify_ref(site, reference, index):
            result[key] = dict(gt='./.', dp=None, gq=None, ref=site['ref'], alt=site['alt'], reason='reference_mismatch')
        else:
            valid.append(site)
    with tempfile.TemporaryDirectory(prefix='ricenova-bam-') as temp:
        folder = Path(temp)
        short = [s for s in valid if not s['variant_class'].startswith('PAV')]
        calls = _call(bam, reference, short, mapq, folder) if short else []
        for site in valid:
            evidence = (_pav(bam, site, mapq, index, folder) if site['variant_class'].startswith('PAV')
                        else _short(site, calls))
            if evidence is not None:
                result[key_for(site)] = evidence
    return result
