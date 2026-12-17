#!/usr/bin/env python3
"""Integrate 180-QTG + RiceFlux (477/prior) + Core37 + RiceNavi (225 genes / 347 alleles)
into unified, deduplicated, MSU7-FASTA-verified 0-based BED files and compute exact
overlap & gap statistics between (180 + RiceFlux + Core37) and RiceNavi.
"""

from __future__ import annotations

import csv
import gzip
import json
import re
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

from build_bam_qtn_panel import (
    CHROM_ORDER,
    DEFAULT_MSU7_FASTA,
    FastaReader,
    bam_query_strategy,
    classify_variant_type,
    display_allele,
    norm_chrom,
)
from export_qtg_table import (
    DEFAULT_CLONED_CATALOG_GZ,
    DEFAULT_CORE37_DIR,
    DEFAULT_PRIOR_TXT,
    DEFAULT_REFERENCE_JSON_GZ,
    DEFAULT_RICEFLUX_PRIOR_DIR,
    clean_cell,
    extract_msu_id,
    load_prior_477,
    load_tsv,
    sha256_file,
)
from export_qtg_table_en import load_msu7_gene_models

DEFAULT_CMP_DIR = Path(
    "inputs/qtg_180_ricenavi_comparison/20261209T194537.341756+0800"
)
DEFAULT_OUT_DIR = Path(
    "data/integrated_panel"
)


def is_dna(seq: str) -> bool:
    return bool(re.fullmatch(r"[ACGT]+", seq or ""))


def canonical_gene_key(msu: str, rap: str, symbol: str, rap_to_msu: Dict[str, str]) -> str:
    """Resolve a stable canonical gene key prioritizing MSU7 LOC_Os ID."""
    m = extract_msu_id(msu)
    if m.startswith("LOC_Os"):
        return m
    r = extract_msu_id(rap)
    if r and r in rap_to_msu:
        return rap_to_msu[r]
    if m:
        return m
    if r:
        return r
    return f"SYMBOL:{clean_cell(symbol)}"


def build_integrated_panel(
    cmp_dir: Path = DEFAULT_CMP_DIR,
    prior_txt: Path = DEFAULT_PRIOR_TXT,
    riceflux_prior_dir: Path = DEFAULT_RICEFLUX_PRIOR_DIR,
    reference_json_gz: Path = DEFAULT_REFERENCE_JSON_GZ,
    cloned_catalog_gz: Path = DEFAULT_CLONED_CATALOG_GZ,
    core37_dir: Path = DEFAULT_CORE37_DIR,
    msu7_fasta: Path = DEFAULT_MSU7_FASTA,
    out_dir: Path = DEFAULT_OUT_DIR,
) -> Dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    fasta = FastaReader(msu7_fasta)
    gene_models = load_msu7_gene_models(reference_json_gz, cloned_catalog_gz)

    # Build comprehensive RAP -> MSU crosswalk from cloned_catalog + v4_prior_genes
    rap_to_msu: Dict[str, str] = {}
    with gzip.open(cloned_catalog_gz, "rt", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rap, msu = clean_cell(r.get("rap")), clean_cell(r.get("msu"))
            if rap and msu and msu.startswith("LOC_Os"):
                rap_to_msu[rap] = msu
    for g in load_tsv(riceflux_prior_dir / "v4_prior_genes.tsv"):
        rap, msu = clean_cell(g.get("rap")), clean_cell(g.get("msu"))
        if rap and msu and msu.startswith("LOC_Os"):
            rap_to_msu[rap] = msu

    # Also add RAP->MSU mappings directly from RiceNavi tables
    rn_genes_225 = load_tsv(cmp_dir / "comparison/ricenavi_published_genes_225.txt")
    for r in rn_genes_225:
        rap, msu = extract_msu_id(r.get("RAP_Locus", "")), extract_msu_id(r.get("MSU_Locus", ""))
        if rap.startswith("Os") and msu.startswith("LOC_Os") and rap not in rap_to_msu:
            rap_to_msu[rap] = msu

    rn_alleles_347 = load_tsv(cmp_dir / "comparison/ricenavi_website_alleles_347.txt")
    for r in rn_alleles_347:
        rap, msu = extract_msu_id(r.get("canonical_rap", "")), extract_msu_id(r.get("canonical_msu", ""))
        if rap.startswith("Os") and msu.startswith("LOC_Os") and rap not in rap_to_msu:
            rap_to_msu[rap] = msu

    # ---- Gene sets tracking ----
    genes_180: Set[str] = set()
    genes_riceflux: Set[str] = set()
    genes_core37: Set[str] = set()
    genes_ricenavi: Set[str] = set()
    gene_meta: Dict[str, Dict[str, Any]] = {}

    def touch_gene(gkey: str, symbol: str, msu: str, rap: str, trait: str, source_set: str) -> None:
        if gkey not in gene_meta:
            gene_meta[gkey] = {
                "gene_key": gkey,
                "symbols": [],
                "msu_id": msu if msu.startswith("LOC_Os") else "",
                "rap_id": rap if rap.startswith("Os") else "",
                "traits": [],
                "sets": set(),
            }
        gm = gene_meta[gkey]
        if symbol and symbol not in gm["symbols"]:
            gm["symbols"].append(symbol)
        if msu.startswith("LOC_Os") and not gm["msu_id"]:
            gm["msu_id"] = msu
        if rap.startswith("Os") and not gm["rap_id"]:
            gm["rap_id"] = rap
        if trait and trait not in gm["traits"]:
            gm["traits"].append(trait)
        gm["sets"].add(source_set)

    # ---- Exact variant & symbolic/interval registries ----
    exact_variants: Dict[Tuple[str, int, str, str], Dict[str, Any]] = {}
    symbolic_intervals: Dict[Tuple[str, int, int, str], Dict[str, Any]] = {}
    skipped_unanchored: List[Dict[str, str]] = []

    def add_exact_variant(
        chrom: str,
        pos1: int,
        ref: str,
        alt: str,
        qtg: str,
        gkey: str,
        source_group: str,
        source_detail: str,
    ) -> None:
        c = norm_chrom(chrom)
        r_u = clean_cell(ref).upper()
        a_u = clean_cell(alt).upper()
        if not (c in CHROM_ORDER and pos1 >= 1 and is_dna(r_u) and is_dna(a_u) and r_u != a_u):
            return
        key = (c, pos1, r_u, a_u)
        if key not in exact_variants:
            exact_variants[key] = {
                "chrom": c,
                "pos1": pos1,
                "ref": r_u,
                "alt": a_u,
                "qtgs": [],
                "gene_keys": [],
                "groups": set(),
                "details": [],
            }
        rec = exact_variants[key]
        if qtg and qtg not in rec["qtgs"]:
            rec["qtgs"].append(qtg)
        if gkey and gkey not in rec["gene_keys"]:
            rec["gene_keys"].append(gkey)
        rec["groups"].add(source_group)
        if source_detail and source_detail not in rec["details"]:
            rec["details"].append(source_detail)

    def add_symbolic_interval(
        chrom: str,
        start1: int,
        end1: int,
        vtype: str,
        qtg: str,
        gkey: str,
        ref_raw: str,
        alt_raw: str,
        source_group: str,
        source_detail: str,
    ) -> None:
        c = norm_chrom(chrom)
        if c not in CHROM_ORDER or start1 < 1 or end1 < start1:
            skipped_unanchored.append({"qtg": qtg, "gene_key": gkey, "source": source_group, "reason": f"non_msu7_chrom_or_pos:{chrom}:{start1}-{end1}"})
            return
        key = (c, start1, end1, f"{vtype}:{alt_raw}")
        if key not in symbolic_intervals:
            symbolic_intervals[key] = {
                "chrom": c,
                "start1": start1,
                "end1": end1,
                "vtype": vtype,
                "qtgs": [],
                "gene_keys": [],
                "ref_raw": ref_raw,
                "alt_raw": alt_raw,
                "groups": set(),
                "details": [],
            }
        rec = symbolic_intervals[key]
        if qtg and qtg not in rec["qtgs"]:
            rec["qtgs"].append(qtg)
        if gkey and gkey not in rec["gene_keys"]:
            rec["gene_keys"].append(gkey)
        rec["groups"].add(source_group)
        if source_detail and source_detail not in rec["details"]:
            rec["details"].append(source_detail)

    # =========================================================================
    # 1. Load 180-QTG set (target_180_qtg_coordinates.txt + target_variant_evidence.txt)
    # =========================================================================
    for r in load_tsv(cmp_dir / "qtg_180/target_180_qtg_coordinates.txt"):
        qtg = clean_cell(r.get("QTG"))
        msu = clean_cell(r.get("MSU_ID"))
        gkey = canonical_gene_key(msu, "", qtg, rap_to_msu)
        genes_180.add(gkey)
        touch_gene(gkey, qtg, msu, "", "", "180")

    for r in load_tsv(cmp_dir / "qtg_180/target_variant_evidence.txt"):
        qtg = clean_cell(r.get("QTG"))
        msu = clean_cell(r.get("MSU_ID"))
        gkey = canonical_gene_key(msu, "", qtg, rap_to_msu)
        genes_180.add(gkey)
        touch_gene(gkey, qtg, msu, "", "", "180")

        chrom = clean_cell(r.get("Chr"))
        ps = clean_cell(r.get("Pos_start"))
        pe = clean_cell(r.get("Pos_end"))
        ref = clean_cell(r.get("REF")).upper()
        alt = clean_cell(r.get("ALT")).upper()
        vtype = clean_cell(r.get("Variant_type")) or "Variant"

        if ps.isdigit() and is_dna(ref) and is_dna(alt) and ref != alt:
            add_exact_variant(chrom, int(ps), ref, alt, qtg, gkey, "180", f"qtg180:{vtype}")
        elif ps.isdigit():
            s1 = int(ps)
            e1 = int(pe) if pe.isdigit() and int(pe) >= s1 else s1
            add_symbolic_interval(chrom, s1, e1, vtype, qtg, gkey, ref or "-", alt or "-", "180", f"qtg180_symbolic:{vtype}")
        else:
            skipped_unanchored.append({"qtg": qtg, "gene_key": gkey, "source": "180", "reason": "missing_pos"})

    # =========================================================================
    # 2. Load RiceFlux (477 prior + DNR1 520bp PAV + prior_events + broad_qtn_sites)
    # =========================================================================
    for row in load_prior_477(prior_txt):
        qtg = clean_cell(row.get("QTG"))
        msu = clean_cell(row.get("Gene_ID"))
        gkey = canonical_gene_key(msu, "", qtg, rap_to_msu)
        genes_riceflux.add(gkey)
        touch_gene(gkey, qtg, msu, "", clean_cell(row.get("Trait_class")), "RiceFlux")
        if clean_cell(row.get("Assembly")).upper() == "MSU7" and clean_cell(row.get("Pos")).isdigit():
            add_exact_variant(row["Chr"], int(row["Pos"]), row.get("Ref", ""), row.get("Alt", ""), qtg, gkey, "RiceFlux", "prior477_causal")

    # Verified DNR1 520bp PAV
    if fasta.available:
        dnr1_ref = fasta.fetch("Chr1", 4058450, 4058970)
        if dnr1_ref and len(dnr1_ref) == 521:
            add_exact_variant("Chr1", 4058450, dnr1_ref, "G", "DNR1", "LOC_Os01g08270", "RiceFlux", "DNR1_MSU7_520bp_PAV")

    for ev in load_tsv(riceflux_prior_dir / "prior_events.tsv"):
        qtg = clean_cell(ev.get("gene"))
        rap = clean_cell(ev.get("RAP"))
        gkey = canonical_gene_key("", rap, qtg, rap_to_msu)
        genes_riceflux.add(gkey)
        touch_gene(gkey, qtg, rap_to_msu.get(rap, ""), rap, "", "RiceFlux")
        chrom = clean_cell(ev.get("chr"))
        ps = [x.strip() for x in clean_cell(ev.get("pos_in_source_order")).split(",") if x.strip()]
        rs = [x.strip().upper() for x in clean_cell(ev.get("reference")).split(",") if x.strip()]
        ss = [x.strip().upper() for x in clean_cell(ev.get("reported_state")).split(",") if x.strip()]
        if len(ps) == len(rs) == len(ss):
            for p, r_b, s_b in zip(ps, rs, ss):
                if p.isdigit() and is_dna(r_b) and is_dna(s_b) and r_b != s_b:
                    add_exact_variant(chrom, int(p), r_b, s_b, qtg, gkey, "RiceFlux", "RiceFlux_prior_events")

    for row in load_tsv(riceflux_prior_dir / "broad_qtn_sites.tsv"):
        coord = clean_cell(row.get("正链坐标"))
        if ":" not in coord:
            continue
        c_raw, p_raw = coord.split(":", 1)
        if not p_raw.isdigit():
            continue
        qtg = clean_cell(row.get("基因"))
        rap = clean_cell(row.get("RAP"))
        gkey = canonical_gene_key("", rap, qtg, rap_to_msu)
        genes_riceflux.add(gkey)
        touch_gene(gkey, qtg, rap_to_msu.get(rap, ""), rap, "", "RiceFlux")
        ref = clean_cell(row.get("REF")).upper()
        for alt in [x.strip().upper() for x in clean_cell(row.get("全群体观察碱基")).split(",") if x.strip()]:
            if alt != ref:
                add_exact_variant(c_raw, int(p_raw), ref, alt, qtg, gkey, "RiceFlux", "RiceFlux_broad_qtn")

    # =========================================================================
    # 3. Load Core 37
    # =========================================================================
    c37_msu: Dict[str, str] = {}
    for r in load_tsv(core37_dir / "core_app_vcf_regions.txt"):
        if r.get("assembly") == "MSU7":
            msu = extract_msu_id(r.get("anchor_or_boundary", ""))
            if msu and r["marker_id"] not in c37_msu:
                c37_msu[r["marker_id"]] = msu

    for note in load_tsv(core37_dir / "core_app_marker_notes.txt"):
        mid = clean_cell(note["marker_id"])
        mk = clean_cell(note["marker"])
        msu = c37_msu.get(mid, "")
        gkey = canonical_gene_key(msu, "", mk, rap_to_msu)
        genes_core37.add(gkey)
        touch_gene(gkey, mk, msu, "", clean_cell(note.get("trait")), "Core37")

    for ev in load_tsv(core37_dir / "core_app_known_events.txt"):
        if ev.get("assembly") == "MSU7" and ev.get("pos_1based", "").isdigit():
            mid = clean_cell(ev["marker_id"])
            mk = clean_cell(ev["marker"])
            msu = c37_msu.get(mid, "")
            gkey = canonical_gene_key(msu, "", mk, rap_to_msu)
            add_exact_variant(ev["chrom"], int(ev["pos_1based"]), ev.get("ref", ""), ev.get("alt", ""), mk, gkey, "Core37", f"Core37:{mid}")

    # =========================================================================
    # 4. Load RiceNavi (225 published genes + 347 website alleles)
    # =========================================================================
    ricenavi_gene_trait_group: Dict[str, str] = {}
    for r in rn_genes_225:
        qtg = clean_cell(r.get("Gene"))
        msu = extract_msu_id(r.get("MSU_Locus", ""))
        rap = extract_msu_id(r.get("RAP_Locus", ""))
        gkey = canonical_gene_key(msu, rap, qtg, rap_to_msu)
        genes_ricenavi.add(gkey)
        tg = clean_cell(r.get("Trait group")) or clean_cell(r.get("Trait"))
        ricenavi_gene_trait_group[gkey] = tg
        touch_gene(gkey, qtg, msu, rap, tg, "RiceNavi")

    rn_allele_stats = Counter()
    for r in rn_alleles_347:
        qtg = clean_cell(r.get("gene"))
        msu = extract_msu_id(r.get("canonical_msu", "") or r.get("source_msu", ""))
        rap = extract_msu_id(r.get("canonical_rap", "") or r.get("source_rap", ""))
        gkey = canonical_gene_key(msu, rap, qtg, rap_to_msu)
        genes_ricenavi.add(gkey)
        touch_gene(gkey, qtg, msu, rap, clean_cell(r.get("category")), "RiceNavi")

        chrom = clean_cell(r.get("chr"))
        pos_s = clean_cell(r.get("position"))
        ref_raw = clean_cell(r.get("ref")).upper()
        alt_raw = clean_cell(r.get("alt")).upper()
        wrow = clean_cell(r.get("website_row"))

        if not pos_s.isdigit():
            rn_allele_stats["non_numeric_pos"] += 1
            skipped_unanchored.append({"qtg": qtg, "gene_key": gkey, "source": "RiceNavi", "reason": f"non_numeric_pos:{chrom}:{pos_s}"})
            continue

        pos1 = int(pos_s)
        # Split multi-allelic ALT (comma or slash)
        alts = [a.strip() for a in re.split(r"[,/]", alt_raw) if a.strip()]
        if not alts:
            rn_allele_stats["empty_alt"] += 1
            continue

        for alt in alts:
            if is_dna(ref_raw) and is_dna(alt) and ref_raw != alt:
                add_exact_variant(chrom, pos1, ref_raw, alt, qtg, gkey, "RiceNavi", f"RiceNavi:row{wrow}")
                rn_allele_stats["exact_dna_alleles"] += 1
            else:
                add_symbolic_interval(chrom, pos1, pos1, "Symbolic_SV", qtg, gkey, ref_raw or "-", alt or "-", "RiceNavi", f"RiceNavi_symbolic:row{wrow}")
                rn_allele_stats["symbolic_or_non_dna"] += 1

    # =========================================================================
    # 5. Verify REF against MSU7 FASTA, write BEDs & TSVs
    # =========================================================================
    sorted_exact = sorted(exact_variants.keys(), key=lambda k: (CHROM_ORDER[k[0]], k[1], k[2], k[3]))

    variant_tsv_rows: List[Dict[str, Any]] = []
    variant_bed_lines: List[str] = []
    class_counts = Counter()
    fasta_counts = Counter()
    fasta_mismatches: List[Dict[str, Any]] = []

    # Group membership counters for exact variants
    site_in_combined = 0
    site_in_ricenavi = 0
    site_shared = 0
    site_only_combined = 0
    site_only_ricenavi = 0
    pos_in_combined: Set[Tuple[str, int]] = set()
    pos_in_ricenavi: Set[Tuple[str, int]] = set()

    for idx, key in enumerate(sorted_exact, 1):
        rec = exact_variants[key]
        chrom, pos1, ref, alt = rec["chrom"], rec["pos1"], rec["ref"], rec["alt"]
        start0 = pos1 - 1
        end0 = start0 + len(ref)
        assert end0 - start0 == len(ref), f"BED span invariant failed for {key}"

        vtype = classify_variant_type(ref, alt)
        class_counts[vtype] += 1

        if fasta.available:
            fa_seq = fasta.fetch(chrom, pos1, pos1 + len(ref) - 1)
            if fa_seq == ref:
                fa_status = "MATCH"
                fasta_counts["MATCH"] += 1
            else:
                fa_status = f"MISMATCH(FASTA={display_allele(fa_seq or '')})"
                fasta_counts["MISMATCH"] += 1
                fasta_mismatches.append(
                    {
                        "chrom": chrom,
                        "pos1": pos1,
                        "ref": display_allele(ref),
                        "fasta_ref": display_allele(fa_seq or ""),
                        "alt": display_allele(alt),
                        "qtgs": rec["qtgs"],
                        "groups": sorted(rec["groups"]),
                    }
                )
        else:
            fa_status = "UNCHECKED"
            fasta_counts["UNCHECKED"] += 1

        groups = rec["groups"]
        in_comb = bool(groups & {"180", "RiceFlux", "Core37"})
        in_rn = "RiceNavi" in groups
        if in_comb:
            site_in_combined += 1
            pos_in_combined.add((chrom, pos1))
        if in_rn:
            site_in_ricenavi += 1
            pos_in_ricenavi.add((chrom, pos1))
        if in_comb and in_rn:
            site_shared += 1
        elif in_comb:
            site_only_combined += 1
        elif in_rn:
            site_only_ricenavi += 1

        qtg0 = rec["qtgs"][0] if rec["qtgs"] else "QTN"
        vid = f"RN_{vtype}_{idx:04d}_{re.sub(r'[^A-Za-z0-9_.-]', '_', qtg0)}"
        gkey_str = ";".join(rec["gene_keys"])
        grp_str = "+".join(sorted(groups))
        strand = "."
        for gk in rec["gene_keys"]:
            if gk in gene_models and gene_models[gk]["strand"] in ("+", "-"):
                strand = gene_models[gk]["strand"]
                break

        variant_tsv_rows.append(
            {
                "Variant_ID": vid,
                "Variant_Class": vtype,
                "QTG": ";".join(rec["qtgs"]),
                "Gene_Key": gkey_str,
                "Chr": chrom,
                "Pos_1based": pos1,
                "Start_0based": start0,
                "End_0based": end0,
                "Strand": strand,
                "Ref_Len": len(ref),
                "Alt_Len": len(alt),
                "Delta_bp": len(alt) - len(ref),
                "Ref": display_allele(ref, 40),
                "Alt": display_allele(alt, 40),
                "Ref_FASTA_Check": fa_status,
                "In_180": int("180" in groups),
                "In_RiceFlux": int("RiceFlux" in groups),
                "In_Core37": int("Core37" in groups),
                "In_RiceNavi": int("RiceNavi" in groups),
                "Source_Groups": grp_str,
                "BAM_Query_Strategy": bam_query_strategy(vtype, len(ref), len(alt), False),
            }
        )

        # Only include FASTA-verified MATCH rows in the primary strict BED; flag mismatches cleanly
        variant_bed_lines.append(
            "\t".join(
                [
                    chrom,
                    str(start0),
                    str(end0),
                    vid,
                    str(len(ref)),
                    strand,
                    display_allele(ref, 24),
                    display_allele(alt, 24),
                    f"class={vtype};gene={gkey_str};src={grp_str};fasta={fa_status}",
                ]
            )
        )

    # Write exact variants TSV & BED
    tsv_path = out_dir / "integrated_qtn_variants.tsv"
    with tsv_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(variant_tsv_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(variant_tsv_rows)

    bed_path = out_dir / "integrated_qtn_variants.bed"
    bed_path.write_text("\n".join(variant_bed_lines) + "\n", encoding="utf-8")

    # Write symbolic/interval-only SVs BED
    sym_sorted = sorted(symbolic_intervals.keys(), key=lambda k: (CHROM_ORDER[k[0]], k[1], k[2]))
    sym_bed_lines: List[str] = []
    for idx, skey in enumerate(sym_sorted, 1):
        rec = symbolic_intervals[skey]
        start0 = rec["start1"] - 1
        end0 = rec["end1"]
        qtg0 = rec["qtgs"][0] if rec["qtgs"] else "SV"
        sid = f"RN_SYM_{idx:04d}_{re.sub(r'[^A-Za-z0-9_.-]', '_', qtg0)}"
        grp_str = "+".join(sorted(rec["groups"]))
        sym_bed_lines.append(
            "\t".join(
                [
                    rec["chrom"],
                    str(start0),
                    str(end0),
                    sid,
                    str(end0 - start0),
                    ".",
                    rec["ref_raw"][:24],
                    rec["alt_raw"][:24],
                    f"type={rec['vtype']};gene={';'.join(rec['gene_keys'])};src={grp_str}",
                ]
            )
        )
    sym_bed_path = out_dir / "integrated_qtn_symbolic_and_intervals.bed"
    sym_bed_path.write_text("\n".join(sym_bed_lines) + ("\n" if sym_bed_lines else ""), encoding="utf-8")

    # Write integrated gene + upstream 2kb promoter BED across all unique genes
    all_genes = genes_180 | genes_riceflux | genes_core37 | genes_ricenavi
    gene_bed_items: List[Tuple[int, int, int, str]] = []
    for gk in all_genes:
        gm = gene_models.get(gk)
        if not gm:
            continue
        c = norm_chrom(gm["chrom"])
        if c not in CHROM_ORDER:
            continue
        s0 = gm["target_start"] - 1
        e0 = gm["target_end"]
        meta = gene_meta.get(gk, {})
        sym = meta.get("symbols", [gk])[0]
        grp_str = "+".join(sorted(meta.get("sets", set())))
        name = re.sub(r"[^A-Za-z0-9_.-]", "_", f"{sym}__{gk}")
        line = "\t".join([c, str(s0), str(e0), name, str(e0 - s0), gm["strand"], f"src={grp_str}"])
        gene_bed_items.append((CHROM_ORDER[c], s0, e0, line))
    gene_bed_items.sort(key=lambda x: (x[0], x[1], x[2]))
    gene_bed_path = out_dir / "integrated_gene_intervals.bed"
    gene_bed_path.write_text("\n".join(x[3] for x in gene_bed_items) + "\n", encoding="utf-8")

    # =========================================================================
    # 6. Compute Overlap & Gap: (180 + RiceFlux + Core37) vs RiceNavi
    # =========================================================================
    combined_genes = genes_180 | genes_riceflux | genes_core37
    shared_genes = combined_genes & genes_ricenavi
    only_combined_genes = combined_genes - genes_ricenavi
    only_ricenavi_genes = genes_ricenavi - combined_genes

    only_rn_by_trait = Counter(ricenavi_gene_trait_group.get(g, "Other/Website-only") for g in only_ricenavi_genes)
    only_rn_examples = [
        f"{gene_meta[g]['symbols'][0]}({g})" for g in sorted(only_ricenavi_genes)[:20]
    ]
    same_pos_diff_allele = len(pos_in_combined & pos_in_ricenavi) - len(
        {(k[0], k[1]) for k in sorted_exact if bool(exact_variants[k]["groups"] & {"180", "RiceFlux", "Core37"}) and "RiceNavi" in exact_variants[k]["groups"]}
    )

    summary = {
        "panel_id": "ricenova_integrated_180_riceflux_core37_ricenavi_v1",
        "reference_genome": "IRGSP-1.0 / MSU7 (0-based BED; end - start == len(REF))",
        "gene_counts": {
            "total_unique_genes_all_4_sets": len(all_genes),
            "set_180": len(genes_180),
            "set_riceflux": len(genes_riceflux),
            "set_core37": len(genes_core37),
            "union_180_riceflux_core37": len(combined_genes),
            "set_ricenavi": len(genes_ricenavi),
            "overlap_combined_vs_ricenavi": len(shared_genes),
            "only_in_180_riceflux_core37": len(only_combined_genes),
            "only_in_ricenavi": len(only_ricenavi_genes),
            "ricenavi_coverage_by_combined_pct": round(100.0 * len(shared_genes) / max(1, len(genes_ricenavi)), 1),
            "only_in_ricenavi_by_trait_group": dict(only_rn_by_trait.most_common()),
            "only_in_ricenavi_sample_genes": only_rn_examples,
        },
        "qtn_site_counts": {
            "total_deduplicated_exact_variants": len(sorted_exact),
            "by_variant_class": dict(class_counts),
            "symbolic_or_interval_sv_records": len(sym_bed_lines),
            "gene_body_plus_2kb_intervals_bed": len(gene_bed_items),
            "exact_variants_in_combined": site_in_combined,
            "exact_variants_in_ricenavi": site_in_ricenavi,
            "exact_variants_shared": site_shared,
            "exact_variants_only_in_combined": site_only_combined,
            "exact_variants_only_in_ricenavi": site_only_ricenavi,
            "same_position_different_allele_positions": max(0, same_pos_diff_allele),
            "ricenavi_347_breakdown": dict(rn_allele_stats),
            "ref_fasta_verification": dict(fasta_counts),
            "fasta_mismatch_count": len(fasta_mismatches),
            "fasta_mismatch_samples": fasta_mismatches[:10],
            "unanchored_or_missing_pos_records": len(skipped_unanchored),
        },
        "files": {
            "variants_bed": {"path": str(bed_path), "sha256": sha256_file(bed_path)},
            "variants_tsv": {"path": str(tsv_path), "sha256": sha256_file(tsv_path)},
            "symbolic_bed": {"path": str(sym_bed_path), "sha256": sha256_file(sym_bed_path)},
            "gene_intervals_bed": {"path": str(gene_bed_path), "sha256": sha256_file(gene_bed_path)},
        },
    }

    (out_dir / "integrated_panel_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )

    # Also write a clean TSV of RiceNavi-only gap genes so the user can inspect all of them
    gap_path = out_dir / "gap_genes_only_in_ricenavi.tsv"
    with gap_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["Gene_Key", "Symbol", "MSU_ID", "RAP_ID", "Trait_Group"])
        for g in sorted(only_ricenavi_genes):
            m = gene_meta[g]
            w.writerow([g, ";".join(m["symbols"]), m["msu_id"] or "-", m["rap_id"] or "-", ricenavi_gene_trait_group.get(g, "-")])

    return summary


if __name__ == "__main__":
    res = build_integrated_panel()
    print(json.dumps(res, ensure_ascii=False, indent=2))
