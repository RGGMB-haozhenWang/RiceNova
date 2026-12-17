"""Fail-closed, three-tier QTN typing for observed or synthetic diploid calls.

E1 is direct target-event evidence, E2 a linked chip tag, E3 a complete local
haplotype projection. Tiers are evaluated independently for an auditable trace;
only the highest passing tier supplies the decision. None of these labels turns
synthetic records into laboratory observations.
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from typing import Any, Optional

from .schema import (
    DEFAULT_MIN_DP, DEFAULT_MIN_GQ, TIER_DEFINITIONS, CallQCResult,
    classify_variant_size, gt_to_unphased, is_het, is_phased, normalize_gt,
)


def _number(value: Any) -> bool:
    if not isinstance(value, (int, float)) or isinstance(value, bool):
        return False
    try:
        return math.isfinite(value)
    except (ValueError, OverflowError):
        return False


def evaluate_site_qc(
    call: Optional[dict[str, Any]],
    min_dp: int = DEFAULT_MIN_DP,
    min_gq: int = DEFAULT_MIN_GQ,
) -> CallQCResult:
    """Require an explicit biallelic diploid GT, finite DP/GQ and QC floors."""
    if call is None:
        return CallQCResult(False, "./.", "site_absent")
    if not isinstance(call, Mapping):
        return CallQCResult(False, "./.", "malformed_call")
    gt = normalize_gt(call.get("gt"))
    if gt == "./.":
        return CallQCResult(False, gt, "missing_gt")
    if any(a not in ("0", "1") for a in gt.replace("|", "/").split("/")):
        return CallQCResult(False, gt, "multiallelic_unsupported")
    if not _number(min_dp) or not _number(min_gq) or min_dp < 0 or min_gq < 0:
        return CallQCResult(False, gt, "invalid_qc_threshold")
    min_dp, min_gq = max(DEFAULT_MIN_DP, min_dp), max(DEFAULT_MIN_GQ, min_gq)
    for key, threshold in (("dp", min_dp), ("gq", min_gq)):
        value = call.get(key)
        if value is None:
            return CallQCResult(False, gt, "missing_" + key)
        if not _number(value) or value < 0:
            return CallQCResult(False, gt, "invalid_" + key)
        if value < threshold:
            return CallQCResult(False, gt, f"low_{key} ({value}<{threshold})")
    return CallQCResult(True, gt, "pass")


def _qc_detail(call: Any, spec: Mapping) -> dict[str, Any]:
    min_dp = spec.get("min_dp", DEFAULT_MIN_DP)
    min_gq = spec.get("min_gq", DEFAULT_MIN_GQ)
    result = evaluate_site_qc(call, min_dp, min_gq)
    return {
        "passed": result.passed, "gt": result.gt_norm,
        "dp": call.get("dp") if isinstance(call, Mapping) else None,
        "gq": call.get("gq") if isinstance(call, Mapping) else None,
        "min_dp": max(DEFAULT_MIN_DP, min_dp) if _number(min_dp) else None,
        "min_gq": max(DEFAULT_MIN_GQ, min_gq) if _number(min_gq) else None,
        "reason": result.reason,
    }


def _evaluate_single_site_tier(
    tier_spec: Optional[dict[str, Any]],
    sample_calls: dict[str, dict[str, Any]],
    tier_code: str,
) -> dict[str, Any]:
    detail = {
        "tier": tier_code, "status": "not_defined", "allele_id": None,
        "site_id": None, "chrom": None, "pos": None,
        "gt": "./.", "dp": None, "gq": None, "qc": None,
        "reason": "tier_not_defined_for_gene",
    }
    if tier_spec is None:
        return detail
    if not isinstance(tier_spec, Mapping):
        detail.update(status="invalid_definition", reason="malformed_tier_definition")
        return detail
    sid = tier_spec.get("site_id")
    detail.update(site_id=sid, chrom=tier_spec.get("chrom"), pos=tier_spec.get("pos"))
    if not isinstance(sid, str) or not sid:
        detail.update(status="invalid_definition", reason="invalid_site_id")
        return detail
    qc = _qc_detail(sample_calls.get(sid), tier_spec)
    detail.update(qc=qc, **{key: qc[key] for key in ("gt", "dp", "gq")})
    if not qc["passed"]:
        detail.update(status="failed_or_missing", reason=qc["reason"])
        return detail
    try:
        variant_class = classify_variant_size(
            tier_spec.get("ref"), tier_spec.get("alt"), tier_spec.get("sv_len", 0)
        )
    except (ValueError, TypeError):
        detail.update(status="invalid_definition", reason="invalid_target_event" if tier_code == "E1" else "invalid_tag_event")
        return detail
    if tier_code == "E1" and tier_spec.get("variant_class", variant_class) != variant_class:
        detail.update(status="invalid_definition", reason="inconsistent_variant_class")
        return detail
    if tier_code == "E2":
        ld_r2 = tier_spec.get("ld_r2")
        if variant_class != "SNP" or not _number(ld_r2) or not 0 < ld_r2 <= 1:
            detail.update(status="invalid_definition", reason="invalid_linked_tag_definition")
            return detail
    allele_map = tier_spec.get("gt_to_allele", {})
    gt = gt_to_unphased(qc["gt"])
    allele_id = allele_map.get(gt) if isinstance(allele_map, Mapping) else None
    if not isinstance(allele_id, str) or not allele_id:
        detail.update(status="unmapped_gt", reason=f"unmapped_gt ({gt})")
        return detail
    detail.update(status="resolved", allele_id=allele_id, reason="qc_pass")
    return detail


def _build_haplotype_strands(
    site_specs: list[dict[str, Any]], gts: list[str],
) -> tuple[Optional[str], Optional[str], str]:
    """Resolve complete strands only when heterozygote phase is identifiable."""
    if len(site_specs) != len(gts) or len(gts) < 2:
        return None, None, "incomplete_haplotype_sites"
    normalized = [normalize_gt(gt) for gt in gts]
    if "./." in normalized:
        return None, None, "missing_gt"
    unphased_hets = sum(is_het(gt) and not is_phased(gt) for gt in normalized)
    if unphased_hets >= 2:
        return None, None, "unphased_multi_het"
    if unphased_hets and sum(is_het(gt) for gt in normalized) > 1:
        return None, None, "mixed_phase_ambiguous"
    strands = ([], [])
    for spec, gt in zip(site_specs, normalized):
        if not isinstance(spec, Mapping):
            return None, None, "malformed_haplotype_site"
        alleles = (spec.get("ref"), spec.get("alt"))
        if not all(isinstance(a, str) and a for a in alleles) or alleles[0] == alleles[1]:
            return None, None, "invalid_haplotype_alleles"
        indices = gt.replace("|", "/").split("/")
        if any(idx not in ("0", "1") for idx in indices):
            return None, None, "multiallelic_unsupported"
        for strand, idx in zip(strands, indices):
            strand.append(alleles[int(idx)])
    return "".join(strands[0]), "".join(strands[1]), "resolved"


def _evaluate_haplotype_tier(
    hap_spec: Optional[dict[str, Any]], sample_calls: dict[str, dict[str, Any]], gene: Mapping,
) -> dict[str, Any]:
    detail = {
        "tier": "E3", "status": "not_defined", "allele_id": None,
        "haplotype_id": None, "signature": None, "site_gts": {}, "site_qc": {},
        "reason": "tier_not_defined_for_gene",
    }
    if hap_spec is None:
        return detail
    if not isinstance(hap_spec, Mapping):
        detail.update(status="invalid_definition", reason="malformed_haplotype_definition")
        return detail
    sites = hap_spec.get("sites")
    if not isinstance(sites, list) or len(sites) < 2:
        detail.update(status="invalid_definition", reason="haplotype_requires_multiple_sites")
        return detail
    site_ids = [s.get("site_id") if isinstance(s, Mapping) else None for s in sites]
    if any(not isinstance(sid, str) or not sid for sid in site_ids) or len(set(site_ids)) != len(sites):
        detail.update(status="invalid_definition", reason="invalid_or_duplicate_haplotype_sites")
        return detail
    # Check the strand-aware coordinates, not just the block name. The frozen
    # panel also registers auxiliary UTR/intron markers in three signatures.
    # They must pass QC but never satisfy the required coding/promoter roles.
    start, end, strand = gene.get("gene_start"), gene.get("gene_end"), gene.get("strand")
    if (not isinstance(start, int) or not isinstance(end, int) or start > end
            or strand not in ("+", "-")):
        detail.update(status="invalid_definition", reason="invalid_gene_interval")
        return detail
    roles = {}
    for site in sites:
        pos = site.get("pos")
        label = str(site.get("region", "")).lower()
        if site.get("chrom") != gene.get("chrom") or not isinstance(pos, int):
            detail.update(status="invalid_definition", reason="invalid_haplotype_coordinate")
            return detail
        distance = start - pos if strand == "+" else pos - end
        if "promoter" in label and 1 <= distance <= 2000:
            role = "promoter"
        elif start <= pos <= end and ("cds" in label or "exon" in label):
            role = "coding"
        elif start <= pos <= end and ("utr" in label or "intron" in label):
            role = "auxiliary"
        else:
            detail.update(status="invalid_definition", reason="haplotype_site_outside_region")
            return detail
        roles[site["site_id"]] = role
    detail["site_roles"] = roles
    if not {"coding", "promoter"}.issubset(roles.values()):
        detail.update(status="invalid_definition", reason="requires_cds_and_upstream_2kb_promoter")
        return detail
    failed = []
    gts = []
    for site in sites:
        sid = site["site_id"]
        qc = _qc_detail(sample_calls.get(sid), hap_spec)
        detail["site_qc"][sid] = qc
        detail["site_gts"][sid] = qc["gt"]
        gts.append(qc["gt"])
        if not qc["passed"]:
            failed.append(f"{sid}:{qc['reason']}")
    if failed:
        detail.update(status="failed_or_missing", reason="incomplete_haplotype_sites (" + ", ".join(failed) + ")")
        return detail
    a, b, reason = _build_haplotype_strands(sites, gts)
    if a is None or b is None:
        detail.update(status="ambiguous_phase", reason=reason)
        return detail
    registry = hap_spec.get("haplotypes")
    if not isinstance(registry, list) or not registry:
        detail.update(status="invalid_definition", reason="invalid_haplotype_registry")
        return detail
    lookup = {}
    for hap in registry:
        if (not isinstance(hap, Mapping)
                or any(not isinstance(hap.get(k), str) or not hap.get(k)
                       for k in ("signature", "hap_id", "allele_id"))
                or hap["signature"] in lookup):
            detail.update(status="invalid_definition", reason="invalid_or_ambiguous_haplotype_registry")
            return detail
        lookup[hap["signature"]] = hap
    detail["signature"] = a if a == b else f"{a}/{b}"
    match_a, match_b = lookup.get(a), lookup.get(b)
    if not match_a or not match_b:
        reason = f"unregistered_haplotype ({a})" if a == b else f"unregistered_het_haplotype ({a}/{b})"
        detail.update(status="novel_haplotype", reason=reason)
    elif a == b:
        detail.update(status="resolved", allele_id=match_a["allele_id"],
                      haplotype_id=match_a["hap_id"], reason="haplotype_match")
    else:
        het_id = hap_spec.get("het_allele_id")
        if not isinstance(het_id, str) or not het_id:
            detail.update(status="invalid_definition", reason="missing_het_allele_id")
        else:
            detail.update(status="resolved", allele_id=het_id,
                          haplotype_id=f"{match_a['hap_id']}/{match_b['hap_id']}",
                          reason="haplotype_het_match")
    return detail


def classify_sample_gene(
    gene: dict[str, Any], sample_calls: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Return the existing report schema plus complete per-tier QC and usage.

    ``status`` describes each independent evaluation. ``usage`` is selected,
    not_used (a higher tier won), or rejected; ``usage_reason`` explains why.
    Only QC-passing explicit all-reference calls may resolve a reference allele.
    """
    gene = gene if isinstance(gene, Mapping) else {}
    calls = sample_calls if isinstance(sample_calls, Mapping) else {}
    tiers = gene.get("tiers", {})
    tiers = tiers if isinstance(tiers, Mapping) else {}
    trace = {
        "E1": _evaluate_single_site_tier(tiers.get("causal_variant"), calls, "E1"),
        "E2": _evaluate_single_site_tier(tiers.get("locus_site"), calls, "E2"),
        "E3": _evaluate_haplotype_tier(tiers.get("haplotype"), calls, gene),
    }
    alleles = gene.get("alleles", [])
    alleles = alleles if isinstance(alleles, list) else []
    lookup = {}
    duplicate_ids = set()
    for allele in alleles:
        if isinstance(allele, Mapping) and isinstance(allele.get("allele_id"), str):
            aid = allele["allele_id"]
            if aid in lookup:
                duplicate_ids.add(aid)
            lookup[aid] = allele
    winner = "E0"
    for code, detail in trace.items():
        if detail["status"] == "resolved":
            info = lookup.get(detail["allele_id"])
            reason = None
            if info is None or detail["allele_id"] in duplicate_ids:
                reason = "unregistered_or_ambiguous_allele"
            elif info.get("is_reference"):
                observed = list(detail["site_gts"].values()) if code == "E3" else [detail["gt"]]
                if not observed or any(gt_to_unphased(gt) != "0/0" for gt in observed):
                    reason = "reference_requires_explicit_0/0"
            if reason:
                detail.update(status="invalid_definition", allele_id=None, reason=reason)
            elif winner == "E0":
                winner = code
    for code, detail in trace.items():
        selected = code == winner
        unused = winner != "E0" and int(code[1]) > int(winner[1])
        detail.update(
            evaluated=True, selected=selected,
            genotype_evidence=TIER_DEFINITIONS[code]["genotype_evidence"],
            usage="selected" if selected else "not_used" if unused else "rejected",
            usage_reason="highest_passing_tier" if selected else f"higher_priority_{winner}" if unused else detail["reason"],
        )
    winning = trace[winner] if winner != "E0" else {
        "tier": "E0", "status": "unresolved", "allele_id": "unknown",
        "reason": "; ".join(f"{code}:{detail['reason']}" for code, detail in trace.items()),
    }
    allele_id = winning["allele_id"] or "unknown"
    unknown = {
        "allele_id": "unknown", "label": "Unknown / 未定型", "short_label": "Unknown",
        "is_reference": False, "trait_effects": [],
        "functional_note": "证据不足或未通过质控，未作参考型推断。",
    }
    info = lookup.get(allele_id, unknown)
    meta = TIER_DEFINITIONS[winner]
    return {
        "gene_id": gene.get("gene_id", "unknown"), "msu_id": gene.get("msu_id", "unknown"),
        "evidence_tier": winner, "evidence_key": meta["key"],
        "evidence_label_zh": meta["label_zh"], "evidence_short_zh": meta["short_zh"],
        "genotype_evidence": meta["genotype_evidence"], "allele_id": allele_id,
        "allele_label": info.get("label", allele_id),
        "allele_short_label": info.get("short_label", allele_id),
        "allele_info": info, "winning_detail": winning, "tier_trace": trace,
    }
