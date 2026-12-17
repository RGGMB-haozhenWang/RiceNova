"""Parent QTN report generator for RiceNova (JSON / Markdown / TSV)."""

from __future__ import annotations

import csv
import io
import json
from datetime import datetime, timezone
from typing import Any, Optional

from .schema import REFERENCE_GENOME, TIER_ORDER, TRAIT_METADATA
from .stats import DatasetStore
from .typing_engine import classify_sample_gene


def _summarize_qtn_record(
    gene: dict[str, Any],
    typing_result: dict[str, Any],
    pheno_map: Optional[dict[str, float]] = None,
    percentiles: Optional[dict[str, Optional[float]]] = None,
) -> dict[str, Any]:
    """Combine gene locus metadata, 3-tier typing result, and phenotype context."""
    allele_info = typing_result["allele_info"]
    winning = typing_result["winning_detail"]
    cv_spec = gene["tiers"]["causal_variant"]
    tag_spec = gene["tiers"]["locus_site"]
    hap_spec = gene["tiers"]["haplotype"]

    effects = allele_info.get("trait_effects", [])
    primary_effect = next(
        (e for e in effects if e["trait_id"] == gene["primary_trait"]),
        None,
    )

    # Human-readable coordinate & observed call summary
    tier = typing_result["evidence_tier"]
    if tier == "E1":
        locus_used = f"{cv_spec['chrom']}:{cv_spec['pos']} ({cv_spec['variant_class'].split(' (')[0]})"
        call_summary = f"GT={winning['gt']}, DP={winning['dp']}, GQ={winning['gq']}"
    elif tier == "E2":
        locus_used = f"{tag_spec['chrom']}:{tag_spec['pos']} (Tag SNP, r²={tag_spec['ld_r2']})"
        call_summary = f"GT={winning['gt']}, DP={winning['dp']}, GQ={winning['gq']}"
    elif tier == "E3":
        locus_used = f"{hap_spec['block_id']} ({len(hap_spec['sites'])} sites)"
        call_summary = f"{winning['haplotype_id']} ({winning['signature']})"
    else:
        locus_used = "—"
        call_summary = "未定型，保留缺失"

    pheno_context: list[dict[str, Any]] = []
    if pheno_map:
        for tid in gene["linked_traits"]:
            if tid in pheno_map:
                tmeta = TRAIT_METADATA[tid]
                pheno_context.append(
                    {
                        "trait_id": tid,
                        "trait_name_zh": tmeta["name_zh"],
                        "unit": tmeta["unit"],
                        "value": pheno_map[tid],
                        "panel_percentile": percentiles.get(tid) if percentiles else None,
                    }
                )

    return {
        "gene_id": gene["gene_id"],
        "symbol": gene["symbol"],
        "id_system": gene["id_system"],
        "msu_id": gene["msu_id"],
        "chrom": gene["chrom"],
        "gene_interval": f"{gene['chrom']}:{gene['gene_start']}-{gene['gene_end']} ({gene['strand']})",
        "causal_site": f"{cv_spec['chrom']}:{cv_spec['pos']} {cv_spec['ref']}>{cv_spec['alt']} ({cv_spec['variant_class'].split(' (')[0]})",
        "primary_trait": gene["primary_trait"],
        "primary_trait_zh": TRAIT_METADATA[gene["primary_trait"]]["name_zh"],
        "allele_id": typing_result["allele_id"],
        "allele_label": typing_result["allele_label"],
        "allele_short_label": typing_result["allele_short_label"],
        "evidence_tier": tier,
        "evidence_label_zh": typing_result["evidence_label_zh"],
        "evidence_short_zh": typing_result["evidence_short_zh"],
        "genotype_evidence": typing_result["genotype_evidence"],
        "locus_used": locus_used,
        "call_summary": call_summary,
        "trait_direction": primary_effect["trait_direction"] if primary_effect else "unknown",
        "breeding_value": primary_effect["breeding_value"] if primary_effect else "unknown",
        "trait_effects": effects,
        "functional_note": allele_info.get("functional_note", ""),
        "mechanism_summary": gene["mechanism_summary"],
        "pheno_context": pheno_context,
        "tier_trace": typing_result["tier_trace"],
    }


def _build_report_envelope(
    store: DatasetStore,
    sample_meta: dict[str, Any],
    qtn_records: list[dict[str, Any]],
    pheno_map: Optional[dict[str, float]] = None,
    is_custom: bool = False,
) -> dict[str, Any]:
    tier_counts = {t: 0 for t in TIER_ORDER}
    favourable_genes: list[str] = []
    unresolved_genes: list[str] = []
    het_genes: list[str] = []

    for rec in qtn_records:
        tier_counts[rec["evidence_tier"]] += 1
        if rec["breeding_value"] == "favourable":
            favourable_genes.append(f"{rec['gene_id']} ({rec['evidence_tier']})")
        if rec["evidence_tier"] == "E0":
            unresolved_genes.append(rec["gene_id"])
        if rec["allele_id"].endswith("-Het") or rec["allele_id"] == "Het":
            het_genes.append(rec["gene_id"])

    highlights = []
    if favourable_genes:
        highlights.append("按面板目标性状，" + "、".join(favourable_genes) + " 的等位型标为有利。")
    proxies = [q["gene_id"] for q in qtn_records if q["evidence_tier"] in ("E2", "E3")]
    if proxies:
        highlights.append("、".join(proxies) + " 采用标签或单倍型推断，需复核目标变异。")
    if het_genes:
        highlights.append("、".join(het_genes) + " 为杂合型。")
    if unresolved_genes:
        highlights.append("、".join(unresolved_genes) + " 未定型，不能据此判为参考型。")
    if not highlights:
        highlights.append("按面板目标性状，暂无标为有利的等位型。")

    return {
        "report_version": "ricenova-report-v2",
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "dataset_id": store.manifest["dataset_id"],
        "is_synthetic": bool(store.manifest.get("is_synthetic", True)),
        "is_synthetic_dataset": store.manifest["is_synthetic"],
        "is_custom_input": is_custom,
        "reference_genome": REFERENCE_GENOME,
        "sample": sample_meta,
        "phenotypes": pheno_map or {},
        "summary": {
            "total_qtns": len(qtn_records),
            "tier_counts": tier_counts,
            "favourable_count": len(favourable_genes),
            "het_count": len(het_genes),
            "unresolved_count": len(unresolved_genes),
            "highlights": highlights,
        },
        "qtns": qtn_records,
    }


def build_parent_report(store: DatasetStore, sample_id: str) -> Optional[dict[str, Any]]:
    """Generate a full QTN report for an accession in the dataset."""
    acc = store.accession_map.get(sample_id)
    if not acc:
        return None
    pheno_map = store.phenotypes.get(sample_id, {})
    percentiles = {tid: store.get_trait_percentile(sample_id, tid) for tid in pheno_map}

    qtn_records: list[dict[str, Any]] = []
    for gene in store.genes:
        res = store.typing_matrix[sample_id][gene["gene_id"]]
        qtn_records.append(_summarize_qtn_record(gene, res, pheno_map=pheno_map, percentiles=percentiles))

    return _build_report_envelope(store, acc, qtn_records, pheno_map=pheno_map, is_custom=False)


def build_custom_parent_report(
    store: DatasetStore,
    sample_id: str,
    name: str,
    subpopulation: str,
    site_calls: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Generate a QTN report for a user-supplied parent genotype payload."""
    sample_meta = {
        "sample_id": sample_id or "CUSTOM-PARENT",
        "name": name or "自定义输入亲本",
        "subpopulation": subpopulation or "Unknown",
        "is_parent": True,
        "role_note": "实时自定义输入亲本分型评估",
    }
    qtn_records: list[dict[str, Any]] = []
    for gene in store.genes:
        res = classify_sample_gene(gene, site_calls)
        qtn_records.append(_summarize_qtn_record(gene, res, pheno_map=None, percentiles=None))

    return _build_report_envelope(store, sample_meta, qtn_records, pheno_map=None, is_custom=True)


def _cell(value: Any) -> str:
    clean = " ".join(str(value).splitlines())
    return clean.replace("\\", "\\\\").replace("|", "\\|").replace("<", "&lt;").replace(">", "&gt;")


def _row(*values: Any) -> str:
    return "| " + " | ".join(map(_cell, values)) + " |"


def render_report_markdown(report: dict[str, Any]) -> str:
    if report.get("check_id"):
        return _checked_markdown(report)
    s, summary = report["sample"], report["summary"]
    source = "自定义输入 · 虚拟面板定义" if report["is_custom_input"] else "虚拟私域面板 · 模拟数据"
    lines = [
        f"# RiceNova 亲本 QTN 分级证据报告 — {_cell(s['name'])} ({_cell(s['sample_id'])})", "",
        f"{source} · {_cell(s['subpopulation'])} · {REFERENCE_GENOME} · {report['generated_at']}", "",
        " · ".join(f"**{t}** {n}" for t, n in summary["tier_counts"].items()), "",
        *(f"- {line}" for line in summary["highlights"]), "",
        _row("基因", "模型 ID", "性状", "等位型", "证据", "依据", "分型 / QC", "表型方向", "育种价值"),
        _row(*(["---"] * 9)),
    ]
    for q in report["qtns"]:
        lines.append(_row(q["gene_id"], f"{q['id_system']} {q['msu_id']}", q["primary_trait_zh"],
                          q["allele_id"], f"{q['evidence_tier']} · {q['genotype_evidence']}",
                          q["locus_used"], q["call_summary"], q["trait_direction"], q["breeding_value"]))
    if report["phenotypes"]:
        lines += ["", "## 模拟表型", "", " · ".join(
            f"{TRAIT_METADATA[t]['name_zh']} {v} {TRAIT_METADATA[t]['unit']}"
            for t, v in report["phenotypes"].items())]
    return "\n".join(lines) + "\n"


def render_report_tsv(report: dict[str, Any]) -> str:
    if report.get("check_id"):
        return _checked_tsv(report)
    buf = io.StringIO(newline="")
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    common = ("sample_id", "sample_name", "subpopulation", "reference_genome", "is_synthetic", "is_custom_input")
    cols = ("gene_id", "id_system", "msu_id", "gene_interval", "causal_site", "primary_trait",
            "allele_id", "allele_label", "evidence_tier", "genotype_evidence", "locus_used",
            "call_summary", "trait_direction", "breeding_value", "functional_note")
    writer.writerow([*common, *cols])
    sample = report["sample"]
    prefix = [sample["sample_id"], sample["name"], sample["subpopulation"], REFERENCE_GENOME,
              report["is_synthetic"], report["is_custom_input"]]
    for q in report["qtns"]:
        writer.writerow([*prefix, *(q[c] for c in cols)])
    return buf.getvalue()


def render_report(report: dict[str, Any], fmt: str) -> str:
    if fmt == "json":
        return json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    if fmt == "md":
        return render_report_markdown(report)
    if fmt == "tsv":
        return render_report_tsv(report)
    raise ValueError("报告格式应为 md、tsv 或 json")


_DEPTH = ("body_mean_dp", "flank_mean_dp", "depth_ratio", "mapq20_body_dp", "anchor_dp", "softclip_frac")


def _checked_markdown(report: dict) -> str:
    sample, summary = report["sample"], report["summary"]
    source = "BAM 实测" if report["source_mode"] == "bam" else "TSV 预调用"
    lines = [
        f"# RiceNova · {_cell(sample['name'])} ({_cell(sample['sample_id'])})", "",
        f"{source} · {_cell(sample['subpopulation'])} · {REFERENCE_GENOME} · {report['generated_at']}",
        "", f"检查 ID `{report['check_id']}` · KB SHA-256 `{report['kb_sha256']}`", "",
        f"覆盖 QTG {summary['covered_genes']}/{summary['total_genes']} · ALT {summary['alt_count']} · "
        + " · ".join(f"{t} {n}" for t, n in summary["tier_counts"].items()), "",
        "E0 为未知。PAV 缺失按深度比估计，插入需复核。单倍型按区块计数。", "",
        _row("基因", "模型", "类型", "位置 / 区块", "REF → ALT", "证据", "分型 / QC", "深度证据"),
        _row(*(["---"] * 8))]
    for q in report["qtns"]:
        locus = q.get("block_id") or f"{q['chrom']}:{q['pos']}"
        metrics = " · ".join(f"{k}={q[k]:.4g}" for k in _DEPTH if q.get(k) is not None)
        lines.append(_row(q["gene_id"], q["msu_id"], q["variant_class"], locus,
                          f"{q['ref']} → {q['alt']}" if q["alt"] else "—",
                          f"{q['evidence_tier']} · {q['genotype_evidence']}", q["call_summary"], metrics))
    return "\n".join(lines) + "\n"


def _checked_tsv(report: dict) -> str:
    buf = io.StringIO(newline="")
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    meta = {**report["sample"], **{k: report[k] for k in
            ("check_id", "source_mode", "reference_genome", "kb_sha256", "generated_at")}}
    cols = ("gene_id", "msu_id", "variant_class", "size_class", "delta_bp", "variant_id", "chrom", "pos", "ref", "alt",
            "gt", "dp", "gq", "evidence_tier", "genotype_evidence", "reason", "call_summary", *_DEPTH)
    writer.writerow([*meta, *cols])
    for q in report["qtns"]:
        writer.writerow([*meta.values(), *(q.get(k) for k in cols)])
    return buf.getvalue()
