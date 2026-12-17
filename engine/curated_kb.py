"""Read-only indexes for the checksum-bound MSU7 definition release and Core37."""
from __future__ import annotations

import csv
import hashlib
import io
import json
import re
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
from typing import Any, Optional

from .schema import REFERENCE_GENOME, locus_id_system

ROOT = Path(__file__).resolve().parents[1]
FILES = {
    "txt": "defined_qtns_msu7_en.txt",
    "bed": "defined_qtns_msu7.bed",
    "haplotypes": "defined_haplotypes_msu7.tsv",
}
CORE = "ricenova_qtg_qtn_core37_msu7_en"
CLASSES = ("SNP", "InDel", "PAV", "Haplotype")
Record = dict[str, Any]


def _read(path: Path, digest: str) -> bytes:
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"Release checksum mismatch: {path.name}")
    return data


def _table(data: bytes) -> list[dict[str, str]]:
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig")), delimiter="\t"))


def _length(allele: str) -> int:
    # Long alleles are display strings, e.g. GCAGGA...CTGCTG(521bp).
    if re.fullmatch("[ACGT]+", allele):
        return len(allele)
    match = re.fullmatch(r"[ACGT]+\.\.\.[ACGT]+\((\d+)bp\)", allele)
    if not match:
        raise ValueError(f"Unknown allele notation: {allele}")
    return int(match[1])


def _site(row: dict[str, str], bed: list[str]) -> Record:
    chrom, start, end, name, span, strand, ref, alt, attrs = bed
    meta = dict(item.split("=", 1) for item in attrs.split(";"))
    kind = meta["class"]
    pos, left, right = int(row["Position"]), int(start), int(end)
    nref, nalt = _length(ref), _length(alt)
    if not (chrom == row["Chr"] and meta["msu"] == row["MSU_ID"]
            and pos - 1 == left >= 0 and right - left == int(span) == nref
            and ref == row["Ref"] and row["Hap"].startswith(f"ALT={alt} | {kind}")
            and kind in CLASSES[:3]):
        raise ValueError(f"Inconsistent MSU7 TXT/BED record: {name}")
    return {
        "variant_class": kind, "variant_id": name, "pos": pos, "strand": strand,
        "bed_start": left, "bed_end": right, "bed_span": nref,
        "ref": ref, "alt": alt, "ref_len": nref, "alt_len": nalt,
        "delta_bp": nalt - nref, "source": meta["src"],
        "doi": row["Hap"].partition("; DOI=")[2],
    }


def _haplotype(row: dict[str, str], hap: dict[str, str]) -> Record:
    count = int(hap["Site_Count"])
    positions = [int(pos) for pos in hap["Position"].split(",")]
    states = hap["Hap_State"].split(",")
    if not (all(row[k] == hap[k] for k in ("QTG", "MSU_ID", "Chr", "Position", "Ref"))
            and row["Hap"].startswith(hap["Hap_State"] + " | Haplotype(")
            and len(positions) == len(states) == len(hap["Ref"].split(",")) == count):
        raise ValueError(f"Inconsistent haplotype: {hap['Hap_Block_ID']}")
    return {
        "variant_class": "Haplotype", "block_id": hap["Hap_Block_ID"],
        "site_count": count, "positions": positions, "ref": hap["Ref"],
        "hap_state": hap["Hap_State"], "label": hap["Source_Label"],
        "completeness": hap["Completeness"], "source": hap["Source"],
    }


def _identity(row: dict[str, str]) -> Record:
    locus = row["MSU_ID"]
    system = locus_id_system(locus)
    return {"qtg": row["QTG"], "msu_id": locus, "id_system": system,
            "chrom": row["Chr"], "trait": row["Trait"], "function": row["Function"]}


class CuratedKB:
    """Join in release order, verifying keys, full lengths and alleles at each row."""

    def __init__(self, root: Path = ROOT, *, kb_dir: Optional[Path] = None) -> None:
        folder = kb_dir or root / "261209QTNs"
        raw = (folder / "manifest.json").read_bytes()
        self.sha256 = hashlib.sha256(raw).hexdigest()
        manifest = json.loads(raw)
        if not manifest["reference_genome"].startswith(REFERENCE_GENOME):
            raise ValueError("Expected IRGSP-1.0 / MSU7 definitions")
        notes = "REPORT_180_vs_RiceNavi.md"
        if notes in manifest["files"]:
            _read(folder / notes, manifest["files"][notes]["sha256"])
        self.files = {key: _read(folder / name, manifest["files"][name]["sha256"])
                      for key, name in FILES.items()}
        core_meta = json.loads((root / "data" / f"{CORE}.manifest.json").read_text(encoding="utf-8"))
        core = _table(_read(root / "data" / f"{CORE}.txt", core_meta["output_sha256"]))
        rows = _table(self.files["txt"])
        bed = list(csv.reader(io.StringIO(self.files["bed"].decode()), delimiter="\t"))
        haps = _table(self.files["haplotypes"])
        if len(rows) != len(bed) + len(haps) or len(core) != core_meta["counts"]["total_rows"]:
            raise ValueError("Missing definition rows")

        self.core_rows = [{**_identity(r), "position": r["Position"], "ref": r["Ref"],
                           "definition": r["Hap"], "interval": r["Target_Interval_MSU7"],
                           "strand": r["Strand"], "region_type": r["Region_Type"],
                           "note": r["BAM_Merge_Note"]} for r in core]
        core_by_id = defaultdict(list)
        for entry in self.core_rows:
            if entry["id_system"] != "unmapped":
                core_by_id[entry["msu_id"]].append(entry)

        self.genes: dict[str, Record] = {}
        self._aliases: dict[str, str] = {}
        self.entries: list[Record] = []
        for i, row in enumerate(rows):
            meta = _identity(row)
            key = meta["msu_id"]
            if meta["id_system"] == "unmapped":
                raise ValueError(f"Missing MSU7 or RAP-DB identity at row {i+2}")
            if key not in self.genes:
                self.genes[key] = {
                    **meta, "reference_genome": REFERENCE_GENOME, "is_synthetic": False,
                    "aliases": [], "sites": [], "haplotypes": [], "core_rows": core_by_id[key],
                }
            gene = self.genes[key]
            symbol = meta["qtg"]
            if symbol not in gene["aliases"]:
                gene["aliases"].append(symbol)
                for alias in [key, symbol, *re.split(r"[/ ]", symbol)]:
                    if self._aliases.setdefault(alias.casefold(), key) != key:
                        raise ValueError(f"Ambiguous locus alias: {alias}")
            site = i < len(bed)
            definition = _site(row, bed[i]) if site else _haplotype(row, haps[i-len(bed)])
            record = {**meta, **definition, "definition": row["Hap"], "position": row["Position"]}
            self.entries.append(record)
            gene["sites" if site else "haplotypes"].append(record)

        counts = manifest["counts"]
        classes = Counter(r["variant_class"] for r in self.entries)
        if (len(self.genes) != counts["total_unique_genes"] or len(rows) != counts["total_txt_rows"]
                or len(bed) != counts["exact_qtn_sites_total"]
                or classes != {**counts["by_variant_class"], "Haplotype": counts["explicit_haplotype_definitions"]}
                or counts["fasta_verified_match"] != len(bed) or counts["fasta_mismatch"] != 0):
            raise ValueError("Definition inventory disagrees with release manifest")
        self.summary = {
            "reference_genome": REFERENCE_GENOME, "is_synthetic": False,
            "genes": len(self.genes), "exact_sites": len(bed), "haplotypes": len(haps),
            "total_rows": len(rows), "core_rows": len(core), "by_variant_class": dict(classes),
            "fasta_verified_match": counts["fasta_verified_match"],
            "fasta_match_pct": 100 * counts["fasta_verified_match"] / len(bed),
            "fasta_source": "261209QTNs/manifest.json", "downloads": FILES,
        }
        choices = "|".join(map(re.escape, sorted(self._aliases, key=len, reverse=True)))
        self._matcher = re.compile(r"(?<![a-z0-9_])(?:" + choices + r")(?![a-z0-9_])", re.I | re.ASCII)
        self._index = [(r, f"{r['qtg']} {r['msu_id']} {r['trait']}".casefold()) for r in self.entries]

    def gene_detail(self, gene_or_msu: str) -> Optional[Record]:
        return self.genes.get(self._aliases.get(gene_or_msu.strip().casefold(), ""))

    def match_genes(self, query: str) -> list[str]:
        keys = dict.fromkeys(self._aliases[m[0].casefold()] for m in self._matcher.finditer(query))
        return [self.genes[key]["qtg"] for key in keys]

    def search(self, q: str = "", vclass: str = "All", limit: int = 40, offset: int = 0) -> Record:
        bucket = vclass.casefold()
        if bucket not in {x.casefold() for x in ("All", *CLASSES)}:
            raise ValueError("未知变异类型")
        if not 1 <= limit <= 1000 or offset < 0:
            raise ValueError("limit 应为 1–1000，offset 不能为负数")
        term = q.strip().casefold()
        exact = self._aliases.get(term)
        matches = [r for r, text in self._index
                   if (bucket == "all" or r["variant_class"].casefold() == bucket)
                   and (r["msu_id"] == exact if exact else term in text)]
        # Core37 intervals and unmapped annotations never count as verified sites.
        core = [r for r in self.core_rows if term and bucket == "all"
                and (term in f"{r['qtg']} {r['msu_id']} {r['trait']}".casefold() or r["msu_id"] == exact)]
        return {"is_synthetic": False, "total": len(matches), "offset": offset,
                "results": matches[offset:offset+limit], "core_total": len(core),
                "core_rows": core[offset:offset+limit]}


@lru_cache(maxsize=4)
def get_kb(kb_dir: Optional[Path] = None) -> CuratedKB:
    return CuratedKB(kb_dir=kb_dir)
