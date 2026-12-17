"""Team observation import and exact joint-carrier counts, without imputation.

Pasted tables contain no depth/quality or laboratory identity chain: their calls
remain E0 even when a gene links to a T1 paper or an exact BED definition.
Stacking reads the existing DatasetStore typing matrix and is synthetic only.
"""
from __future__ import annotations

import csv
import io
import re
from collections import Counter
from typing import Any


_REQUIRED = ("编号", "性状", "基因", "染色体", "基因型", "表现型")
_OPTIONAL = ("位点", "试验编号")
_UNKNOWN = {"", ".", "./.", ".|.", "na", "n/a", "nan", "null", "none", "unknown", "未定型", "缺失", "-", "--"}


def _unknown(value: Any) -> bool:
    text = str(value).strip()
    if text.casefold() in _UNKNOWN:
        return True
    # A partial/multisite missing token stays unresolved, while periods inside
    # user-defined allele names (e.g. Hap1.2) do not imply a missing call.
    return any(part.casefold() in _UNKNOWN
               for token in re.split(r"[;,\s]+", text) if token
               for part in re.split(r"[/|]", token))


def _links(gene: str, v21: Any, kb: Any) -> tuple[Any, Any]:
    """Resolve identity once; a shared symbol never overrides discordant IDs."""
    detail = v21.gene_detail(gene) if v21 is not None else None
    literature = None
    if detail:
        literature = {key: detail.get(key, "") for key in
                      ("gene_id", "qtg", "msu_id", "rap_id", "evidence_tier", "source_doi")}
        literature["detail_id"] = detail.get("gene_id", gene)
    # Reuse the verified ID join, including multi-ID records. Ambiguous
    # symbols cannot use an independent BED alias to bypass disambiguation.
    curated = detail.get("curated") if detail else None
    if not detail and v21 is None and kb is not None:
        curated = kb.gene_detail(gene)
    sites = curated.get("sites", []) if curated else []
    exact_bed = None
    if sites:
        exact_bed = {"msu_id": curated["msu_id"], "qtg": curated["qtg"],
                     "site_count": len(sites),
                     "variant_ids": [row["variant_id"] for row in sites],
                     "detail_id": curated["msu_id"]}
    return literature, exact_bed


def parse_table(text: str, v21: Any, kb: Any) -> dict[str, Any]:
    """Read quoted TSV/CSV, retaining original calls, IDs and phenotype text.

    Both 表型 and 表现型 map to the canonical exported 表现型. Extra columns
    are preserved, so measured units or trial notes survive a round trip.
    Malformed row widths fail explicitly rather than silently shifting fields.
    """
    if not isinstance(text, str) or not text.strip():
        raise ValueError("请粘贴带表头的 TSV 或 CSV 观测表")
    if len(text) > 5_000_000:
        raise ValueError("观测表超过 5 MB，请分批导入")
    source = text.lstrip("\ufeff")
    if not source.strip():
        raise ValueError("观测表为空")
    first_line = source.splitlines()[0]
    delimiter = "\t" if "\t" in first_line else ","
    try:
        parsed = list(csv.reader(io.StringIO(source, newline=""), delimiter=delimiter, strict=True))
    except csv.Error as exc:
        raise ValueError("观测表引号或分隔符格式错误：" + str(exc)) from exc
    header = [name.strip() for name in parsed[0]]
    header = ["表现型" if name == "表型" else name for name in header]
    if len(set(header)) != len(header) or any(not name for name in header):
        raise ValueError("表头含重复列（含表型/表现型别名）或空列名")
    missing = [name for name in _REQUIRED if name not in header]
    if missing:
        raise ValueError("缺少必需列：" + "、".join(missing))
    columns = list(_REQUIRED) + [name for name in _OPTIONAL if name in header]
    columns += [name for name in header if name not in columns]
    rows, export_rows, cache = [], [], {}
    for line, cells in enumerate(parsed[1:], 2):
        if not cells or not any(cell.strip() for cell in cells):
            continue
        if len(cells) != len(header):
            raise ValueError("第 %d 条记录列数不符：应为 %d 列，实际 %d 列" % (line, len(header), len(cells)))
        original = dict(zip(header, cells))
        values = {key: value.strip() for key, value in original.items()}
        if not values["编号"]:
            raise ValueError("第 %d 条记录缺少编号" % line)
        gene = values["基因"]
        if gene not in cache:
            cache[gene] = _links(gene, v21, kb) if gene else (None, None)
        literature, exact_bed = cache[gene]
        unknown = _unknown(values["基因型"])
        warnings = ["粘贴表无测序质控及身份链，保留原始填写值，未判定功能等位型。"]
        if unknown:
            warnings.append("缺测保持 unknown；未补齐为参考型。")
        if not gene:
            warnings.append("基因名称为空，无法关联定义。")
        elif not literature and not exact_bed:
            warnings.append("未找到可核对的基因定义。")
        if exact_bed:
            warnings.append("BED 链接仅说明该基因有精确定义，不证明本行检出了该事件。")
        rows.append({"row_number": line, "sample_id": values["编号"],
                     "trait": values["性状"], "gene": gene, "chrom": values["染色体"],
                     "genotype": original["基因型"], "phenotype": original["表现型"],
                     "site": values.get("位点", ""), "experiment_id": values.get("试验编号", ""),
                     "status": "unknown" if unknown else "observed_unverified",
                     "allele_id": "unknown", "evidence_tier": "E0", "genotype_evidence": "unknown",
                     "literature": literature, "exact_bed": exact_bed,
                     "warnings": warnings, "original": original})
        export_rows.append(original)
    if not rows:
        raise ValueError("观测表没有有效数据行")
    out = io.StringIO(newline="")
    writer = csv.DictWriter(out, fieldnames=columns, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(export_rows)
    unknown_count = sum(row["status"] == "unknown" for row in rows)
    return {"columns": columns, "standardized_tsv": out.getvalue(), "rows": rows,
            "summary": {"total_rows": len(rows), "sample_count": len({row["sample_id"] for row in rows}),
                        "unknown_genotypes": unknown_count, "observed_unverified": len(rows) - unknown_count,
                        "e0_count": len(rows), "literature_linked": sum(bool(r["literature"]) for r in rows),
                        "exact_bed_linked": sum(bool(r["exact_bed"]) for r in rows)},
            "warnings": ["仅整理用户填写的观测表；文献 T1–T4 与本材料 E0 分型证据分开，不推定 E1。"]}


def _sample_ids(sample_ids: Any) -> Any:
    if sample_ids is None or (isinstance(sample_ids, str) and not sample_ids.strip()):
        return None
    if isinstance(sample_ids, str):
        ids = re.split(r"[\s,;，；]+", sample_ids.lstrip("\ufeff").strip())
        ids = [item for item in ids if item]
        if ids and ids[0].casefold() in {"编号", "sample_id", "sampleid", "id"}:
            ids = ids[1:]
    elif isinstance(sample_ids, list):
        if any(not isinstance(item, str) or not item.strip() for item in sample_ids):
            raise ValueError("样本编号必须为非空字符串，数字编号请保留前导零")
        ids = [item.strip() for item in sample_ids]
    else:
        raise ValueError("样本编号应为粘贴文本或字符串数组")
    return list(dict.fromkeys(ids))


def _counts(rows: list[dict[str, Any]], index: Any = None) -> dict[str, Any]:
    total = len(rows)
    if index is None:
        complete = [r for r in rows if r["status"] != "unknown"]
        carriers = sum(r["status"] == "carrier" for r in complete)
    else:
        complete = [r for r in rows if not r["calls"][index]["is_unknown"]]
        carriers = sum(r["calls"][index]["matches"] for r in complete)
    return {"total": total, "called": len(complete), "complete_count": len(complete),
            "e0_count": total - len(complete), "carrier_count": carriers,
            "frequency": carriers / len(complete) if complete else None,
            "frequency_all": carriers / total if total else None}


def stack(store: Any, targets: Any, sample_ids: Any = None) -> dict[str, Any]:
    """Count exact target allele labels on the same complete synthetic samples.

    Frequencies are accession carrier frequencies, not chromosome allele
    frequencies, predicted offspring rates, or products of marginal rates.
    """
    if store.manifest.get("is_synthetic") is not True:
        raise ValueError("该聚合入口仅支持明确标记的模拟面板")
    if not isinstance(targets, list) or not 1 <= len(targets) <= 4:
        raise ValueError("请选择 1–4 个基因及其明确目标等位型")
    normalized, seen = [], set()
    for target in targets:
        if not isinstance(target, dict):
            raise ValueError("每个目标需包含 gene 和 allele")
        gid, aid = target.get("gene"), target.get("allele")
        if not isinstance(gid, str) or gid not in store.gene_map:
            raise ValueError("模拟面板未收录基因：" + str(gid))
        if gid in seen:
            raise ValueError("每个基因只能选择一个目标等位型：" + gid)
        if not isinstance(aid, str) or aid not in {a["allele_id"] for a in store.gene_map[gid]["alleles"]}:
            raise ValueError("该基因未收录目标等位型：" + str(aid))
        seen.add(gid)
        normalized.append({"gene": gid, "allele": aid})
    requested = _sample_ids(sample_ids)
    selected = list(store.accession_map) if requested is None else [sid for sid in requested if sid in store.accession_map]
    unmatched = [] if requested is None else [sid for sid in requested if sid not in store.accession_map]
    rows = []
    for sid in selected:
        accession = store.accession_map[sid]
        calls = []
        for target in normalized:
            call = store.typing_matrix.get(sid, {}).get(target["gene"], {})
            aid, tier = call.get("allele_id", "unknown"), call.get("evidence_tier", "E0")
            registered = {a["allele_id"] for a in store.gene_map[target["gene"]]["alleles"]}
            unknown = tier not in {"E1", "E2", "E3"} or aid not in registered
            calls.append({"gene": target["gene"], "allele": "unknown" if unknown else aid,
                          "target_allele": target["allele"], "evidence_tier": "E0" if unknown else tier,
                          "genotype_evidence": "unknown" if unknown else call.get("genotype_evidence", "unknown"),
                          "matches": not unknown and aid == target["allele"], "is_unknown": unknown})
        status = "unknown" if any(c["is_unknown"] for c in calls) else (
            "carrier" if all(c["matches"] for c in calls) else "noncarrier")
        rows.append({"sample_id": sid, "name": accession.get("name", sid),
                     "subpopulation": accession.get("subpopulation", "Unknown"),
                     "is_parent": accession.get("is_parent", False), "calls": calls, "status": status})
    # Keep all panel subpopulation denominators visible, even for empty subsets.
    subpops = list(dict.fromkeys(a.get("subpopulation", "Unknown") for a in store.accessions))
    def grouped(index: Any = None) -> list[dict[str, Any]]:
        return [{"subpopulation": pop, **_counts([r for r in rows if r["subpopulation"] == pop], index)}
                for pop in subpops]
    per_gene = [{**target, **_counts(rows, i), "subpopulations": grouped(i),
                 "tier_counts": dict(Counter(r["calls"][i]["evidence_tier"] for r in rows))}
                for i, target in enumerate(normalized)]
    joint = {**_counts(rows), "subpopulations": grouped()}
    return {"is_synthetic": True, "targets": normalized, "sample_count": len(rows),
            "requested_sample_count": len(store.accession_map) if requested is None else len(requested),
            "unmatched_ids": unmatched, "per_gene": per_gene, "joint": joint,
            "carriers": [r for r in rows if r["status"] == "carrier"],
            "unresolved": [r for r in rows if r["status"] == "unknown"], "rows": rows,
            "frequency_definition": "carrier_count / called; joint uses samples called at every target; empty denominators are null",
            "warnings": ["仅模拟面板；频率按材料计数，不代表后代概率或实测育种收益。",
                         "E0 从可判定分母分开列示；未匹配编号不进入分母。"]}
