"""Evaluate one parent against the checksum-verified IRGSP-1.0 / MSU7 release."""
from __future__ import annotations

import csv
import math
import re
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Optional
from uuid import uuid4

from .curated_kb import CLASSES, get_kb
from .schema import DEFAULT_MIN_DP, DEFAULT_MIN_GQ, REFERENCE_GENOME, TIER_DEFINITIONS

NUMBERS = ("dp", "gq", "body_dp", "flank_dp", "mapq20_body_dp", "softclip_frac")


def read_calls_tsv(path: Path) -> dict:
    """GT allele 1 refers to the curated ALT. Optional ref/alt disambiguate shared anchors."""
    calls = {}
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = reader.fieldnames or []
        required = {"chrom", "pos_1based", "gt", "dp", "gq"}
        if not required.issubset(fields) or len(set(fields)) != len(fields):
            raise ValueError("Expected unique TSV columns: chrom pos_1based gt dp gq")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Wrong number of columns on line {reader.line_num}")
            key = (row["chrom"].strip(), int(row["pos_1based"]))
            if key in calls or key[1] < 1 or not re.fullmatch(r"Chr([1-9]|1[012])", key[0]):
                raise ValueError(f"Duplicate or invalid MSU7 coordinate on line {reader.line_num}: {key}")
            call = {k: row.get(k, "").strip() for k in ("gt", "ref", "alt")}
            for k in NUMBERS:
                value = row.get(k, "").strip()
                if value in ("", ".", "NA"):
                    call[k] = None
                    continue
                n = float(value)
                if not math.isfinite(n) or n < 0 or (k == "softclip_frac" and n > 1):
                    raise ValueError(f"Invalid {k} on line {reader.line_num}")
                call[k] = int(n) if n.is_integer() else n
            calls[key] = call
    return calls


def _is_depth_deletion(site):
    """Only a >=50 bp deletion retaining one shared VCF anchor fits this model."""
    return (site["variant_class"] == "PAV"
            and site.get("delta_bp", site.get("alt_len", 0) - site.get("ref_len", 0)) <= -50
            and site.get("alt_len", len(site["alt"])) == 1
            and site["alt"] in "ACGT" and site["ref"].startswith(site["alt"]))


def classify_pav(body_dp, flank_dp, min_dp=DEFAULT_MIN_DP):
    """Depth model for deletion-type events only. No rounding at decision boundaries."""
    if flank_dp is None or flank_dp < min_dp:
        return None, "low_flank_dp"
    if body_dp is None:
        return None, "missing_body_dp"
    ratio = body_dp / flank_dp
    if ratio <= .15:
        return "1/1", ""
    if ratio >= .70 and body_dp >= min_dp:
        return "0/0", ""
    if .30 <= ratio <= .65:
        return "0/1", "heterozygous_pav"
    return None, "ambiguous_pav_ratio"


def _short(site, call, multiple, min_dp, min_gq):
    gt = call.get("gt") or ""
    if call.get("reason"):
        return None, call["reason"]
    if not re.fullmatch(r"[01][/|][01]", gt):
        return None, "missing_gt" if not gt or "." in gt else "unsupported_gt"
    if call.get("dp") is None or call["dp"] < min_dp:
        return None, "low_dp"
    if call.get("gq") is None or call["gq"] < min_gq:
        return None, "low_gq"
    ref, alt = call.get("ref"), call.get("alt")
    if ref and ref != site["ref"]:
        return None, "allele_mismatch"
    if alt and alt != site["alt"] and not (alt == "." and "1" not in gt):
        return None, "allele_mismatch"
    if "1" in gt and (site["alt"] == "." or alt == "." or (multiple and not alt)):
        return None, "ambiguous_alt"
    return gt, ""


def _finish(row, tier, reason, summary):
    resolved = tier != "E0"
    row.update(evidence_tier=tier, genotype_evidence=TIER_DEFINITIONS[tier]["genotype_evidence"],
               reason=reason, call_summary=summary, is_alt=resolved and "1" in (row["gt"] or ""),
               tier_trace=[{"tier": "E3" if row["variant_class"] == "Haplotype" else "E1",
                            "passed": resolved, "reason": reason}])
    return row


def _site_row(site, call, multiple, min_dp, min_gq):
    row = {k: site[k] for k in ("chrom", "pos", "ref", "alt", "bed_start", "bed_end",
                                 "variant_id", "variant_class", "delta_bp")}
    # Preserve the published variant class separately from the absolute length rule.
    delta = abs(site["delta_bp"])
    row["size_class"] = "SNP" if delta == 0 else "InDel" if delta < 50 else "PAV"
    row.update(gt=None, dp=call.get("dp"), gq=call.get("gq"), observed_gt=call.get("gt"),
               observed_ref=call.get("ref"), observed_alt=call.get("alt"))
    if site["variant_class"] == "PAV":
        row.update(body_mean_dp=None, flank_mean_dp=None, mapq20_body_dp=None,
                   depth_ratio=None, anchor_dp=None, softclip_frac=None)
    if not call:
        reason = "site_absent"
    elif call.get("reason"):
        reason = call["reason"]
    elif site["variant_class"] != "PAV":
        row["gt"], reason = _short(site, call, multiple, min_dp, min_gq)
    elif _is_depth_deletion(site):
        body, flank = call.get("body_dp"), call.get("flank_dp")
        row.update(body_mean_dp=body, flank_mean_dp=flank, mapq20_body_dp=call.get("mapq20_body_dp"),
                   depth_ratio=body / flank if flank and body is not None else None,
                   method="deletion_depth")
        row["gt"], reason = classify_pav(body, flank, min_dp)
        # A supplied genotype is a separate observation. Never override failed QC or disagreement.
        if row["gt"] and any(call.get(k) not in ("", None) for k in ("gt", "dp", "gq")):
            gt, failure = _short(site, call, False, min_dp, min_gq)
            if failure or sorted(gt[::2]) != sorted(row["gt"][::2]):
                row["gt"], reason = None, failure or "discordant_pav"
    else:
        frac = call.get("softclip_frac")
        row.update(anchor_dp=call.get("dp"), softclip_frac=frac, method="anchor_review")
        reason = "softclip_candidate" if frac and frac > 0 else "review_required"
    gt = row["gt"]
    summary = f"GT={gt or 'unknown'}"
    if site["variant_class"] != "PAV":
        summary += f" · DP={row['dp'] if row['dp'] is not None else '—'} · GQ={row['gq'] if row['gq'] is not None else '—'}"
    if reason:
        summary += " · " + reason
    return _finish(row, "E1" if gt else "E0", reason, summary)


def _assemble(definitions, components):
    h = definitions[0]
    row = dict(variant_class="Haplotype", variant_id=h["block_id"], block_id=h["block_id"],
               chrom=h["chrom"], pos=h["position"], ref=h["ref"], alt=None, gt=None,
               dp=None, gq=None, definition_count=len(definitions), components=components,
               matches=[])
    if any(not c["gt"] for c in components):
        return _finish(row, "E0", "missing_component", "缺失或低质量组分")
    hets = [c["gt"] for c in components if c["gt"][0] != c["gt"][2]]
    if len(hets) >= 2 and any("/" in gt for gt in hets):
        return _finish(row, "E0", "unresolved_phase", "多位点杂合，无法确定相位")
    for phase in (0, 2):
        state = ",".join(c["alt"] if c["gt"][phase] == "1" else c["ref"] for c in components)
        labels = [d["label"] for d in definitions if d["hap_state"] == state]
        if not labels:
            return _finish(row, "E0", "unmatched_haplotype", "未匹配已登记单倍型")
        row["matches"].append({"state": state, "labels": labels,
                               "completeness": [d["completeness"] for d in definitions if d["hap_state"] == state]})
    summary = " / ".join("、".join(m["labels"]) for m in row["matches"])
    return _finish(row, "E3", "", summary)


def _targets(kb):
    sites = [s for s in kb.entries if "pos" in s]
    keys = {(s["chrom"], s["pos"]) for s in sites}
    # Some invariant components occur only in the block file. Require explicit calls here too.
    for h in kb.entries:
        if "block_id" not in h:
            continue
        for pos, ref in zip(h["positions"], h["ref"].split(",")):
            key = h["chrom"], pos
            if key not in keys:
                sites.append(dict(chrom=key[0], pos=pos, bed_start=pos-1, bed_end=pos,
                                  variant_id=f"{key[0]}:{pos}", ref=ref, alt=".", ref_len=1,
                                  alt_len=1, variant_class="SNP", delta_bp=0))
                keys.add(key)
    return sites


def _component(rows, ref):
    valid = [r for r in rows if r["gt"] and r["ref"] == ref]
    chosen = valid[0] if valid else rows[0]
    fields = {k: chosen[k] for k in ("pos", "ref", "alt", "gt", "dp", "gq", "reason")}
    if not valid:
        fields["gt"] = None
    return fields


def run_bam_check(*, sample_id: str, name: str = "", subpop: str = "Unknown",
                  bam: Optional[Path] = None, reference: Optional[Path] = None,
                  from_calls_tsv: Optional[Path] = None, kb_dir: Optional[Path] = None,
                  min_dp: int = DEFAULT_MIN_DP, min_gq: int = DEFAULT_MIN_GQ, mapq: int = 20) -> dict:
    if bool(bam) == bool(from_calls_tsv) or bool(bam) != bool(reference):
        raise ValueError("Choose --bam with --reference, or --from-calls-tsv alone")
    if (any(isinstance(value, bool) or not isinstance(value, int)
            for value in (min_dp, min_gq, mapq))
            or min_dp < DEFAULT_MIN_DP or min_gq < DEFAULT_MIN_GQ or not 0 <= mapq <= 255):
        raise ValueError("Require min-dp >= 8, min-gq >= 20 and mapq in 0..255")
    if subpop not in ("Indica", "Japonica", "Aus", "Unknown"):
        raise ValueError("Unsupported subpopulation")
    if not sample_id.strip() or any(c in sample_id + name for c in "\t\r\n\0"):
        raise ValueError("Expected a nonempty sample ID and single-line metadata")
    kb = get_kb(kb_dir)
    targets = _targets(kb)
    if from_calls_tsv:
        calls = read_calls_tsv(from_calls_tsv)
    else:
        from .bam_reader import read_bam
        calls = read_bam(bam, reference, targets, mapq)
    multiplicity = Counter((s["chrom"], s["pos"]) for s in targets)
    indexed = defaultdict(list)
    by_id = {}
    for s in targets:
        key = s["chrom"], s["pos"]
        call = calls.get((*key, s["ref"], s["alt"]), calls.get(key, {}))
        row = _site_row(s, call, multiplicity[key] > 1, min_dp, min_gq)
        indexed[key].append(row)
        by_id[s["variant_id"]] = row

    qtns, genes = [], []
    for gene in kb.genes.values():
        rows = [by_id[s["variant_id"]] for s in gene["sites"]]
        blocks = defaultdict(list)
        for h in gene["haplotypes"]:
            blocks[h["block_id"]].append(h)
        for definitions in blocks.values():
            h = definitions[0]
            components = [_component(indexed[h["chrom"], p], ref)
                          for p, ref in zip(h["positions"], h["ref"].split(","))]
            rows.append(_assemble(definitions, components))
        for row in rows:
            row.update(gene_id=gene["qtg"], msu_id=gene["msu_id"], aliases=gene["aliases"])
        genes.append(dict(gene_id=gene["qtg"], msu_id=gene["msu_id"], offset=len(qtns),
                          count=len(rows), covered=any(r["evidence_tier"] != "E0" for r in rows)))
        qtns.extend(rows)
    tiers = Counter(r["evidence_tier"] for r in qtns)
    classes = Counter(r["variant_class"] for r in qtns)
    summary = dict(total_genes=len(genes), covered_genes=sum(g["covered"] for g in genes),
                   total_records=len(qtns), total_qtns=kb.summary["exact_sites"], haplotype_definitions=kb.summary["haplotypes"],
                   tier_counts={k: tiers[k] for k in TIER_DEFINITIONS},
                   by_variant_class={k: classes[k] for k in CLASSES},
                   alt_count=sum(r["is_alt"] for r in qtns),
                   pav_checked=sum(r["variant_class"] == "PAV" and r["evidence_tier"] == "E1" for r in qtns))
    mode = "bam" if bam else "calls_tsv"
    source = dict(bam_path=str(bam.resolve()) if bam else None,
                  reference_path=str(reference.resolve()) if reference else None,
                  calls_tsv_path=str(from_calls_tsv.resolve()) if from_calls_tsv else None,
                  min_dp=min_dp, min_gq=min_gq, mapq=mapq, source_mode=mode)
    return dict(report_version="bam_check_report", check_id=uuid4().hex, is_synthetic=False,
                generated_at=datetime.now(timezone.utc).isoformat(), reference_genome=REFERENCE_GENOME,
                kb_sha256=kb.sha256, source_mode=mode, bam_source=source,
                sample=dict(sample_id=sample_id.strip(), name=name.strip() or sample_id.strip(),
                            subpopulation=subpop, is_parent=True, is_synthetic=False),
                summary=summary, genes=genes, qtns=qtns)
