#!/usr/bin/env python3
"""Build unified MSU7 QTG-QTN + Core37 table in strict 8-column TSV format:

    QTG  Trait  Function  MSU_ID  Chr  Position  Ref  Hap

Sources (all anchored to IRGSP-1.0 / MSU7):
  1. Verified 477-gene QTN review release (local rice_gp_prior.txt, receipt-bound)
  2. RiceFlux verified MSU7 haplotype/allele definitions (docs/prior/prior_events.tsv + v4_prior_genes.tsv)
  3. RiceFlux MSU7 gene coordinate catalog (docs/datasets/cloned_catalog/genes.tsv.gz) for gene-level intervals
  4. Verified Core 37 marker tables (ZT core37_local/private_site/local-data/)
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import re
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple

DEFAULT_PRIOR_TXT = Path(
    "inputs/qtn_review_release/"
    "20261103T144347.290597+0800/independent_txt/"
    "event_projection_validation_osbzip06_retry_synced/rice_gp_prior.txt"
)
DEFAULT_RICEFLUX_PRIOR_DIR = Path(
    "inputs/riceflux/prior"
)
DEFAULT_CLONED_CATALOG_GZ = Path(
    "inputs/riceflux/datasets/cloned_catalog/genes.tsv.gz"
)
DEFAULT_REFERENCE_JSON_GZ = Path(
    "inputs/riceflux/datasets/reference.json.gz"
)
DEFAULT_CORE37_DIR = Path(
    "inputs/riceflux_stability/"
    "20261202T212339.723544+0800/core37_local/private_site/local-data"
)
DEFAULT_OUT_TXT = Path(
    "data/ricenova_qtg_qtn_core37_msu7.txt"
)

OUTPUT_COLUMNS = ["QTG", "Trait", "Function", "MSU_ID", "Chr", "Position", "Ref", "Hap"]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def clean_cell(val: Any) -> str:
    if val is None:
        return ""
    return re.sub(r"[\t\r\n]+", " ", str(val)).strip()


def extract_msu_id(text: str) -> str:
    m = re.search(r"LOC_Os\d{2}g\d{5}", text or "")
    if m:
        return m.group(0)
    m2 = re.search(r"Os\d{2}g\d{7}", text or "")
    if m2:
        return m2.group(0)
    return ""


def load_prior_477(prior_txt: Path) -> List[Dict[str, str]]:
    lines = prior_txt.read_text(encoding="utf-8").splitlines()
    header_idx = None
    for idx, line in enumerate(lines):
        if line.startswith("QTG\tGene_ID\tLocus_ID\t"):
            header_idx = idx
            break
    if header_idx is None:
        raise ValueError(f"Could not find TSV header in {prior_txt}")
    return list(csv.DictReader(lines[header_idx:], delimiter="\t"))


def load_tsv(path: Path) -> List[Dict[str, str]]:
    with path.open("r", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_msu7_gene_coords(reference_json_gz: Path, catalog_gz: Path) -> Dict[str, Tuple[str, str]]:
    """Return map of MSU/RAP ID -> (Chr, start-end) on MSU7 from reference.json.gz + cloned_catalog."""
    coords: Dict[str, Tuple[str, str]] = {}

    # 1) Primary: RiceFlux reference.json.gz (485 curated genes with exact MSU7 gene_start/gene_end)
    with gzip.open(reference_json_gz, "rt", encoding="utf-8") as fh:
        ref_data = json.load(fh)
    for g in ref_data.get("genes", []):
        chrom = clean_cell(g.get("chromosome"))
        start = g.get("gene_start")
        end = g.get("gene_end")
        if not (chrom and start and end):
            continue
        if not chrom.startswith("Chr"):
            chrom = f"Chr{chrom}"
        interval = f"{start}-{end}"
        keys = [clean_cell(g.get("id"))]
        model = clean_cell(g.get("model"))
        if model:
            keys.append(model.split(".")[0])
        for k in keys:
            if k and k not in coords:
                coords[k] = (chrom, interval)

    # 2) Secondary: cloned_catalog/genes.tsv.gz (5,698 genes)
    with gzip.open(catalog_gz, "rt", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            chrom = clean_cell(r.get("chr"))
            start = clean_cell(r.get("gene_start"))
            end = clean_cell(r.get("gene_end"))
            if not (chrom and start and end):
                continue
            if not chrom.startswith("Chr"):
                chrom = f"Chr{chrom}"
            interval = f"{start}-{end}"
            for key_col in ("msu", "rap", "gene_id"):
                k = clean_cell(r.get(key_col))
                if k and k not in coords:
                    coords[k] = (chrom, interval)
    return coords


def build_unified_table(
    prior_txt: Path = DEFAULT_PRIOR_TXT,
    riceflux_prior_dir: Path = DEFAULT_RICEFLUX_PRIOR_DIR,
    reference_json_gz: Path = DEFAULT_REFERENCE_JSON_GZ,
    cloned_catalog_gz: Path = DEFAULT_CLONED_CATALOG_GZ,
    core37_dir: Path = DEFAULT_CORE37_DIR,
    out_txt: Path = DEFAULT_OUT_TXT,
) -> Dict[str, Any]:
    prior_rows = load_prior_477(prior_txt)
    gene_coords = load_msu7_gene_coords(reference_json_gz, cloned_catalog_gz)

    # Load RiceFlux 485 prior genes (for RAP -> MSU mapping & gene metadata) and 425 MSU7 haplotype events
    v4_genes = load_tsv(riceflux_prior_dir / "v4_prior_genes.tsv")
    rap_to_msu: Dict[str, str] = {}
    msu_to_v4: Dict[str, Dict[str, str]] = {}
    for g in v4_genes:
        rap = clean_cell(g.get("rap"))
        msu = clean_cell(g.get("msu")) or clean_cell(g.get("id"))
        if rap and msu:
            rap_to_msu[rap] = msu
        if msu:
            msu_to_v4[msu] = g

    rf_events = load_tsv(riceflux_prior_dir / "prior_events.tsv")

    # Load Core 37 tables
    c37_notes = load_tsv(core37_dir / "core_app_marker_notes.txt")
    c37_events = load_tsv(core37_dir / "core_app_known_events.txt")
    c37_regions = load_tsv(core37_dir / "core_app_vcf_regions.txt")
    c37_anchors = load_tsv(core37_dir / "core_app_disease_marker_anchors.txt")

    marker_msu: Dict[str, str] = {}
    marker_interval: Dict[str, Tuple[str, str]] = {}
    preferred_kinds = ("gene_model", "primary_gene", "reference_candidate", "locus", "candidate_interval")
    for r in c37_regions:
        mid = r["marker_id"]
        if r.get("assembly") != "MSU7":
            continue
        msu = extract_msu_id(r.get("anchor_or_boundary", ""))
        kind = r.get("region_kind", "")
        if mid not in marker_msu and msu:
            marker_msu[mid] = msu
        elif msu and kind in preferred_kinds and not marker_msu.get(mid, "").startswith("LOC_Os"):
            marker_msu[mid] = msu
        if mid not in marker_interval and r.get("chrom") and r.get("start_1based") and r.get("end_1based"):
            if kind in preferred_kinds or not kind.startswith(("upstream", "downstream")):
                marker_interval[mid] = (r["chrom"], f"{r['start_1based']}-{r['end_1based']}")

    core37_event_keys: Dict[Tuple[str, str, str, str], str] = {}
    events_by_marker: Dict[str, List[Dict[str, str]]] = {}
    for ev in c37_events:
        mid = ev["marker_id"]
        events_by_marker.setdefault(mid, []).append(ev)
        if ev.get("assembly") == "MSU7" and ev.get("chrom") and ev.get("pos_1based"):
            key = (
                clean_cell(ev["chrom"]),
                clean_cell(ev["pos_1based"]),
                clean_cell(ev.get("ref", "")),
                clean_cell(ev.get("alt", "")),
            )
            core37_event_keys[key] = f"Core37:{ev['marker']}({mid})"

    anchors_by_marker: Dict[str, List[Dict[str, str]]] = {}
    for anc in c37_anchors:
        anchors_by_marker.setdefault(anc["marker_id"], []).append(anc)

    out_rows: List[Dict[str, str]] = []
    seen_exact_site_keys: Set[Tuple[str, str, str, str]] = set()
    prior_genes: Set[str] = set()
    prior_msu7_exact_rows = 0
    prior_msu7_interval_filled = 0
    prior_unlocated_rows = 0
    overlapped_core37_events: Set[Tuple[str, str, str, str]] = set()

    # 1) Emit all 477-gene reviewed QTN rows (filling MSU7 gene interval when no exact site coordinate)
    for row in prior_rows:
        qtg = clean_cell(row.get("QTG"))
        msu_id = clean_cell(row.get("Gene_ID"))
        prior_genes.add(qtg or msu_id)

        trait = clean_cell(row.get("Locus_trait")) or clean_cell(row.get("Gene_trait")) or clean_cell(row.get("Trait_class"))
        var_fn = clean_cell(row.get("Var_function"))
        gene_fn = clean_cell(row.get("Function"))
        if var_fn and gene_fn and var_fn not in gene_fn:
            func = f"{var_fn}；{gene_fn}"
        else:
            func = var_fn or gene_fn

        assembly = clean_cell(row.get("Assembly"))
        chrom = clean_cell(row.get("Chr"))
        pos = clean_cell(row.get("Pos"))
        ref = clean_cell(row.get("Ref"))
        alt = clean_cell(row.get("Alt"))
        hap_raw = clean_cell(row.get("Hap"))
        alleles_raw = clean_cell(row.get("Alleles"))
        ev_class = clean_cell(row.get("Class"))
        ev_type = clean_cell(row.get("Evidence"))

        hap_parts: List[str] = []
        if alt:
            hap_parts.append(f"ALT={alt}")
        if hap_raw:
            hap_parts.append(hap_raw)
        elif alleles_raw:
            hap_parts.append(alleles_raw)

        if assembly.upper() == "MSU7" and chrom and pos:
            chrom_out, pos_out, ref_out = chrom, pos, ref
            prior_msu7_exact_rows += 1
            site_key = (chrom_out, pos_out, ref_out, alt)
            seen_exact_site_keys.add(site_key)
            if site_key in core37_event_keys:
                hap_parts.append(f"[{core37_event_keys[site_key]}]")
                overlapped_core37_events.add(site_key)
        else:
            # Fill MSU7 gene interval from cloned_catalog (Ref remains empty so interval != SNP)
            if msu_id in gene_coords:
                chrom_out, pos_out = gene_coords[msu_id]
                ref_out = ""
                prior_msu7_interval_filled += 1
            else:
                chrom_out, pos_out, ref_out = "", "", ""
                prior_unlocated_rows += 1
            if not hap_parts:
                hap_parts.append(ev_class or ev_type or "gene_only")

        out_rows.append(
            {
                "QTG": qtg,
                "Trait": trait,
                "Function": func,
                "MSU_ID": msu_id,
                "Chr": chrom_out,
                "Position": pos_out,
                "Ref": ref_out,
                "Hap": " | ".join(hap_parts),
            }
        )

    # 2) Append RiceFlux 425 verified MSU7 multi-site haplotype/allele definitions (prior_events.tsv)
    rf_events_added = 0
    for ev in rf_events:
        rap = clean_cell(ev.get("RAP"))
        msu_id = rap_to_msu.get(rap, rap)
        qtg = clean_cell(ev.get("gene"))
        v4 = msu_to_v4.get(msu_id, {})
        trait = clean_cell(v4.get("traits")) or clean_cell(v4.get("categories"))
        func = clean_cell(v4.get("gene_function")) or clean_cell(ev.get("evidence"))
        chrom = clean_cell(ev.get("chr"))
        pos = clean_cell(ev.get("pos_in_source_order"))
        ref = clean_cell(ev.get("reference"))
        state = clean_cell(ev.get("reported_state"))
        label = clean_cell(ev.get("source_label"))
        comp = clean_cell(ev.get("completeness"))
        hap_str = f"{state} | {label} ({comp})" if state else f"{label} ({comp})"

        key = (chrom, pos, ref, state)
        if key in seen_exact_site_keys:
            continue
        seen_exact_site_keys.add(key)

        out_rows.append(
            {
                "QTG": qtg,
                "Trait": trait,
                "Function": func,
                "MSU_ID": msu_id,
                "Chr": chrom,
                "Position": pos,
                "Ref": ref,
                "Hap": hap_str,
            }
        )
        rf_events_added += 1

    # 3) Append Core 37 markers (all 37/37 markers: exact MSU7 events, SSR/InDel anchors, or cluster intervals)
    core37_added_rows = 0
    core37_covered_markers: Set[str] = set()

    for note in c37_notes:
        mid = clean_cell(note["marker_id"])
        marker = clean_cell(note["marker"])
        trait = clean_cell(note["trait"])
        effect = clean_cell(note.get("effect"))
        method = clean_cell(note.get("method"))
        input_type = clean_cell(note.get("input_type"))
        msu_id = marker_msu.get(mid, "")
        func = effect if not method else f"{effect}（分型依据：{method}）"

        marker_emitted = False

        for ev in events_by_marker.get(mid, []):
            if ev.get("assembly") == "MSU7" and ev.get("chrom") and ev.get("pos_1based"):
                chrom = clean_cell(ev["chrom"])
                pos = clean_cell(ev["pos_1based"])
                ref = clean_cell(ev.get("ref"))
                alt = clean_cell(ev.get("alt"))
                role = clean_cell(ev.get("evidence_role"))
                key = (chrom, pos, ref, alt)
                if key in seen_exact_site_keys:
                    marker_emitted = True
                    continue
                seen_exact_site_keys.add(key)
                hap_str = (
                    f"ALT={alt} | Core37:{marker} ({mid}, {input_type}, {role})"
                    if alt
                    else f"Core37:{marker} ({mid}, {input_type}, {role})"
                )
                out_rows.append(
                    {
                        "QTG": marker,
                        "Trait": trait,
                        "Function": func,
                        "MSU_ID": msu_id,
                        "Chr": chrom,
                        "Position": pos,
                        "Ref": ref,
                        "Hap": hap_str,
                    }
                )
                core37_added_rows += 1
                marker_emitted = True

        for anc in anchors_by_marker.get(mid, []):
            if anc.get("assembly") == "MSU7" and anc.get("chrom") and anc.get("start_1based"):
                chrom = clean_cell(anc["chrom"])
                pos = f"{clean_cell(anc['start_1based'])}-{clean_cell(anc['end_1based'])}"
                cand = clean_cell(anc.get("candidate_id"))
                assay = clean_cell(anc.get("assay_id"))
                mtype = clean_cell(anc.get("marker_type"))
                out_rows.append(
                    {
                        "QTG": f"{marker} ({cand})",
                        "Trait": trait,
                        "Function": func,
                        "MSU_ID": msu_id,
                        "Chr": chrom,
                        "Position": pos,
                        "Ref": "",
                        "Hap": f"Core37:{assay} ({mid}, {mtype}, donor={clean_cell(anc.get('donor'))})",
                    }
                )
                core37_added_rows += 1
                marker_emitted = True

        if not marker_emitted:
            chrom, pos = marker_interval.get(mid, ("", ""))
            out_rows.append(
                {
                    "QTG": marker,
                    "Trait": trait,
                    "Function": func,
                    "MSU_ID": msu_id,
                    "Chr": chrom,
                    "Position": pos,
                    "Ref": "",
                    "Hap": f"Core37:{marker} ({mid}, {input_type}, 区间/结构标记)",
                }
            )
            core37_added_rows += 1

        core37_covered_markers.add(mid)

    out_txt.parent.mkdir(parents=True, exist_ok=True)
    with out_txt.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=OUTPUT_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    manifest = {
        "output_file": str(out_txt),
        "output_sha256": sha256_file(out_txt),
        "reference_genome": "IRGSP-1.0 / MSU7",
        "columns": OUTPUT_COLUMNS,
        "counts": {
            "total_rows": len(out_rows),
            "prior_477_genes": len(prior_genes),
            "prior_477_rows": len(prior_rows),
            "prior_exact_msu7_site_rows": prior_msu7_exact_rows,
            "prior_msu7_gene_interval_rows": prior_msu7_interval_filled,
            "prior_unlocated_rows": prior_unlocated_rows,
            "riceflux_msu7_haplotype_event_rows": rf_events_added,
            "core37_markers_covered": len(core37_covered_markers),
            "core37_added_rows": core37_added_rows,
            "core37_exact_site_overlaps_tagged": len(overlapped_core37_events),
        },
        "sources": {
            "prior_477_txt": {"path": str(prior_txt), "sha256": sha256_file(prior_txt)},
            "riceflux_prior_events": {
                "path": str(riceflux_prior_dir / "prior_events.tsv"),
                "sha256": sha256_file(riceflux_prior_dir / "prior_events.tsv"),
            },
            "cloned_catalog_genes": {
                "path": str(cloned_catalog_gz),
                "sha256": sha256_file(cloned_catalog_gz),
            },
            "core37_dir": str(core37_dir),
        },
    }
    manifest_path = out_txt.with_suffix(".manifest.json")
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return manifest


if __name__ == "__main__":
    result = build_unified_table()
    print(json.dumps(result, ensure_ascii=False, indent=2))
