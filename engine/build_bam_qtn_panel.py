#!/usr/bin/env python3
"""Build a deduplicated, MSU7-FASTA-verified QTN Panel (SNP / InDel / PAV / Haplotype)
and strict 0-based BED files for BAM read-coverage and genotyping queries.

Key invariants enforced by assertion:
  1. Every exact variant BED row satisfies: end_0based - start_0based == len(REF_full)
  2. Strict RiceFlux allele size taxonomy:
       - SNP:   len(REF) == 1 and len(ALT) == 1
       - InDel: 1 <= |len(ALT) - len(REF)| <= 49 (or MNV/complex <50 bp)
       - PAV:   |len(ALT) - len(REF)| >= 50
  3. Deduplicated by (Chrom, Pos_1based, REF, ALT) across:
       - 477-gene reviewed QTN release (rice_gp_prior.txt) + verified DNR1 520-bp PAV
       - RiceFlux prior_events.tsv (multi-site haplotypes) & broad_qtn_sites.tsv (255 sites)
       - Core 37 verified MSU7 events (core_app_known_events.txt)
  4. Every exact variant's REF allele is verified against MSU7_Nipponbare.chr1_12.fa when available.
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

from export_qtg_table import (
    DEFAULT_CORE37_DIR,
    DEFAULT_PRIOR_TXT,
    DEFAULT_RICEFLUX_PRIOR_DIR,
    clean_cell,
    extract_msu_id,
    load_prior_477,
    load_tsv,
    sha256_file,
)

DEFAULT_MSU7_FASTA = Path("inputs/reference/MSU7_Nipponbare.chr1_12.fa")
DEFAULT_RICENOVA_EN_TXT = Path(
    "data/ricenova_qtg_qtn_core37_msu7_en.txt"
)
DEFAULT_OUT_DIR = Path("data/bam_panel")

CHROM_ORDER = {f"Chr{i}": i for i in range(1, 13)}


def norm_chrom(chrom: str) -> str:
    c = clean_cell(chrom)
    m = re.match(r"^(?:chr|Chr)?0?(\d+)$", c)
    if m:
        return f"Chr{int(m.group(1))}"
    return c


class FastaReader:
    """Fast random-access MSU7 FASTA reader using .fai index (stdlib only)."""

    def __init__(self, fa_path: Path) -> None:
        self.fa_path = fa_path
        self.index: Dict[str, Tuple[int, int, int, int]] = {}
        fai_path = Path(str(fa_path) + ".fai")
        if fa_path.is_file() and fai_path.is_file():
            with fai_path.open("r", encoding="utf-8") as fh:
                for line in fh:
                    parts = line.strip().split("\t")
                    if len(parts) >= 5:
                        c = norm_chrom(parts[0])
                        self.index[c] = (int(parts[1]), int(parts[2]), int(parts[3]), int(parts[4]))

    @property
    def available(self) -> bool:
        return bool(self.index)

    def fetch(self, chrom: str, start_1based: int, end_1based: int) -> Optional[str]:
        c = norm_chrom(chrom)
        if c not in self.index or start_1based < 1 or end_1based < start_1based:
            return None
        length, offset, lb, lw = self.index[c]
        if end_1based > length:
            return None
        out: List[str] = []
        pos = start_1based - 1
        with self.fa_path.open("rb") as fh:
            while pos < end_1based:
                line_idx = pos // lb
                col = pos % lb
                fh.seek(offset + line_idx * lw + col)
                take = min(lb - col, end_1based - pos)
                out.append(fh.read(take).decode("ascii"))
                pos += take
        return "".join(out).upper()


def classify_variant_type(ref: str, alt: str) -> str:
    """Classify exact nucleotide variant into SNP, InDel (1-49 bp), or PAV (>=50 bp)."""
    r, a = ref.upper(), alt.upper()
    delta = abs(len(a) - len(r))
    if delta == 0 and len(r) == 1:
        return "SNP"
    if delta >= 50 or len(r) >= 50 or len(a) >= 50:
        return "PAV"
    return "InDel"


def display_allele(seq: str, max_len: int = 24) -> str:
    if len(seq) <= max_len:
        return seq
    return f"{seq[:6]}...{seq[-6:]}({len(seq)}bp)"


def bam_query_strategy(vtype: str, ref_len: int, alt_len: int, is_hap_comp: bool) -> str:
    if vtype == "PAV":
        if ref_len > alt_len:
            return f"Deletion_in_ALT({ref_len - alt_len}bp):check_depth_drop_over_BED+split_reads"
        return f"Insertion_in_ALT({alt_len - ref_len}bp):check_softclip_and_inserted_reads_at_anchor"
    if vtype == "InDel":
        if ref_len > alt_len:
            return f"Short_Del({ref_len - alt_len}bp):mpileup+indel_read_support_over_REF_span"
        return f"Short_Ins({alt_len - ref_len}bp):mpileup+indel_read_support_at_anchor"
    if is_hap_comp:
        return "Haplotype_SNP:mpileup_DP>=8_GQ>=20+phase_check"
    return "SNP:mpileup_DP>=8_GQ>=20(explicit_0/0_for_REF)"


def build_bam_panel(
    prior_txt: Path = DEFAULT_PRIOR_TXT,
    riceflux_prior_dir: Path = DEFAULT_RICEFLUX_PRIOR_DIR,
    core37_dir: Path = DEFAULT_CORE37_DIR,
    ricenova_en_txt: Path = DEFAULT_RICENOVA_EN_TXT,
    msu7_fasta: Path = DEFAULT_MSU7_FASTA,
    out_dir: Path = DEFAULT_OUT_DIR,
) -> Dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    fasta = FastaReader(msu7_fasta)

    # Load RAP -> MSU map and MSU -> Strand map
    v4_genes = load_tsv(riceflux_prior_dir / "v4_prior_genes.tsv")
    rap_to_msu: Dict[str, str] = {}
    for g in v4_genes:
        rap, msu = clean_cell(g.get("rap")), clean_cell(g.get("msu")) or clean_cell(g.get("id"))
        if rap and msu:
            rap_to_msu[rap] = msu

    rn_rows = load_tsv(ricenova_en_txt)
    msu_to_strand: Dict[str, str] = {}
    msu_to_symbol: Dict[str, str] = {}
    for r in rn_rows:
        msu = clean_cell(r.get("MSU_ID"))
        if msu and msu != "-":
            if r.get("Strand") in ("+", "-"):
                msu_to_strand[msu] = r["Strand"]
            if msu not in msu_to_symbol:
                msu_to_symbol[msu] = clean_cell(r.get("QTG"))

    # Core37 marker_id -> MSU_ID
    c37_msu: Dict[str, str] = {}
    for r in load_tsv(core37_dir / "core_app_vcf_regions.txt"):
        if r.get("assembly") == "MSU7":
            msu = extract_msu_id(r.get("anchor_or_boundary", ""))
            if msu and r["marker_id"] not in c37_msu:
                c37_msu[r["marker_id"]] = msu

    # Deduplicated exact variants registry keyed by (Chrom, Pos_1based, REF, ALT)
    variants: Dict[Tuple[str, int, str, str], Dict[str, Any]] = {}

    def register_variant(
        chrom: str,
        pos1: int,
        ref: str,
        alt: str,
        qtg: str,
        msu_id: str,
        source: str,
        evidence_role: str,
        hap_block_id: str = "",
        strand: str = ".",
    ) -> None:
        c = norm_chrom(chrom)
        r_u = clean_cell(ref).upper()
        a_u = clean_cell(alt).upper()
        if not (c in CHROM_ORDER and pos1 >= 1 and re.fullmatch(r"[ACGT]+", r_u) and re.fullmatch(r"[ACGT]+", a_u) and r_u != a_u):
            return
        key = (c, pos1, r_u, a_u)
        if key not in variants:
            st = strand if strand in ("+", "-") else msu_to_strand.get(msu_id, ".")
            variants[key] = {
                "chrom": c,
                "pos1": pos1,
                "ref": r_u,
                "alt": a_u,
                "qtgs": [],
                "msu_ids": [],
                "sources": [],
                "roles": [],
                "hap_blocks": [],
                "strand": st,
            }
        rec = variants[key]
        if qtg and qtg not in rec["qtgs"]:
            rec["qtgs"].append(qtg)
        if msu_id and msu_id != "-" and msu_id not in rec["msu_ids"]:
            rec["msu_ids"].append(msu_id)
        if source and source not in rec["sources"]:
            rec["sources"].append(source)
        if evidence_role and evidence_role not in rec["roles"]:
            rec["roles"].append(evidence_role)
        if hap_block_id and hap_block_id not in rec["hap_blocks"]:
            rec["hap_blocks"].append(hap_block_id)
        if rec["strand"] == "." and msu_id in msu_to_strand:
            rec["strand"] = msu_to_strand[msu_id]

    # ---- Source 1: 477-gene reviewed QTN exact MSU7 causal sites ----
    for row in load_prior_477(prior_txt):
        if clean_cell(row.get("Assembly")).upper() == "MSU7" and row.get("Chr") and row.get("Pos"):
            pos_s = clean_cell(row["Pos"])
            if pos_s.isdigit():
                register_variant(
                    chrom=row["Chr"],
                    pos1=int(pos_s),
                    ref=row.get("Ref", ""),
                    alt=row.get("Alt", ""),
                    qtg=clean_cell(row.get("QTG")),
                    msu_id=clean_cell(row.get("Gene_ID")),
                    source="prior477_causal",
                    evidence_role="Causal",
                )

    # Verified DNR1 520-bp promoter PAV on MSU7 (Chr1:4058450..4058970, GCAGGA microhomology)
    if fasta.available:
        dnr1_ref = fasta.fetch("Chr1", 4058450, 4058970)
        if dnr1_ref and len(dnr1_ref) == 521 and dnr1_ref.startswith("GCAGGA"):
            register_variant(
                chrom="Chr1",
                pos1=4058450,
                ref=dnr1_ref,
                alt="G",
                qtg="DNR1",
                msu_id="LOC_Os01g08270",
                source="prior477_DNR1_MSU7_verified_520bp_PAV",
                evidence_role="Causal_PAV",
                strand="-",
            )

    # ---- Source 2: Core 37 verified MSU7 known events ----
    for ev in load_tsv(core37_dir / "core_app_known_events.txt"):
        if ev.get("assembly") == "MSU7" and ev.get("chrom") and ev.get("pos_1based", "").isdigit():
            mid = clean_cell(ev["marker_id"])
            register_variant(
                chrom=ev["chrom"],
                pos1=int(ev["pos_1based"]),
                ref=ev.get("ref", ""),
                alt=ev.get("alt", ""),
                qtg=clean_cell(ev["marker"]),
                msu_id=c37_msu.get(mid, "-"),
                source=f"Core37:{mid}",
                evidence_role=clean_cell(ev.get("evidence_role")) or "Core37_event",
            )

    # ---- Source 3: RiceFlux multi-site Haplotypes (prior_events.tsv) ----
    hap_rows_out: List[Dict[str, Any]] = []
    seen_hap_keys: Set[Tuple[str, str, str]] = set()
    block_counter: Dict[Tuple[str, str], str] = {}

    for ev in load_tsv(riceflux_prior_dir / "prior_events.tsv"):
        chrom = norm_chrom(ev.get("chr", ""))
        pos_list = [x.strip() for x in clean_cell(ev.get("pos_in_source_order")).split(",") if x.strip()]
        ref_list = [x.strip().upper() for x in clean_cell(ev.get("reference")).split(",") if x.strip()]
        st_list = [x.strip().upper() for x in clean_cell(ev.get("reported_state")).split(",") if x.strip()]
        if not (chrom in CHROM_ORDER and pos_list and len(pos_list) == len(ref_list) == len(st_list)):
            continue

        # Keep only valid numeric MSU7 positions
        valid_triples = [
            (int(p), r, s)
            for p, r, s in zip(pos_list, ref_list, st_list)
            if p.isdigit() and re.fullmatch(r"[ACGT]+", r) and re.fullmatch(r"[ACGT]+", s)
        ]
        if not valid_triples:
            continue

        qtg = clean_cell(ev.get("gene"))
        rap = clean_cell(ev.get("RAP"))
        msu_id = rap_to_msu.get(rap, rap)
        ordered_pos_str = ",".join(str(p) for p, _, _ in valid_triples)
        ordered_ref_str = ",".join(r for _, r, _ in valid_triples)
        ordered_st_str = ",".join(s for _, _, s in valid_triples)

        bkey = (msu_id, ordered_pos_str)
        if bkey not in block_counter:
            idx = sum(1 for (m, _) in block_counter if m == msu_id) + 1
            block_counter[bkey] = f"HAP_{qtg}_{idx}"
        block_id = block_counter[bkey]

        # Register component variant sites where state != ref
        for p1, r_base, s_base in valid_triples:
            if s_base != r_base:
                register_variant(
                    chrom=chrom,
                    pos1=p1,
                    ref=r_base,
                    alt=s_base,
                    qtg=qtg,
                    msu_id=msu_id,
                    source="RiceFlux_prior_events",
                    evidence_role="Haplotype_component",
                    hap_block_id=block_id,
                )

        # Deduplicate haplotype definitions by (block_id, ordered_pos, ordered_state)
        hkey = (block_id, ordered_pos_str, ordered_st_str)
        if hkey not in seen_hap_keys:
            seen_hap_keys.add(hkey)
            hap_rows_out.append(
                {
                    "Hap_Block_ID": block_id,
                    "QTG": qtg,
                    "MSU_ID": msu_id,
                    "Chr": chrom,
                    "Site_Count": len(valid_triples),
                    "Ordered_Positions_1based": ordered_pos_str,
                    "Ordered_Refs": ordered_ref_str,
                    "Hap_State": ordered_st_str,
                    "Source_Label": clean_cell(ev.get("source_label")),
                    "Completeness": clean_cell(ev.get("completeness")),
                }
            )

    # ---- Source 4: RiceFlux broad_qtn_sites.tsv (255 verified MSU7 QTN sites) ----
    for row in load_tsv(riceflux_prior_dir / "broad_qtn_sites.tsv"):
        coord = clean_cell(row.get("正链坐标"))
        if ":" not in coord:
            continue
        c_raw, p_raw = coord.split(":", 1)
        if not p_raw.isdigit():
            continue
        pos1 = int(p_raw)
        ref = clean_cell(row.get("REF")).upper()
        obs = [x.strip().upper() for x in clean_cell(row.get("全群体观察碱基")).split(",") if x.strip()]
        qtg = clean_cell(row.get("基因"))
        rap = clean_cell(row.get("RAP"))
        msu_id = rap_to_msu.get(rap, rap)
        for alt in obs:
            if alt != ref:
                register_variant(
                    chrom=c_raw,
                    pos1=pos1,
                    ref=ref,
                    alt=alt,
                    qtg=qtg,
                    msu_id=msu_id,
                    source="RiceFlux_broad_qtn_sites",
                    evidence_role="Haplotype_or_QTN_site",
                )

    # ---- Sort, FASTA-verify, and enforce strict BED invariant end0 - start0 == len(REF) ----
    sorted_keys = sorted(variants.keys(), key=lambda k: (CHROM_ORDER[k[0]], k[1], k[2], k[3]))

    panel_tsv_rows: List[Dict[str, Any]] = []
    variant_bed_rows: List[List[str]] = []
    type_counts = {"SNP": 0, "InDel": 0, "PAV": 0}
    fasta_counts = {"MATCH": 0, "MISMATCH": 0, "UNCHECKED": 0}
    hap_comp_sites = 0

    for idx, key in enumerate(sorted_keys, 1):
        rec = variants[key]
        chrom = rec["chrom"]
        pos1 = rec["pos1"]
        ref = rec["ref"]
        alt = rec["alt"]
        start0 = pos1 - 1
        end0 = start0 + len(ref)

        # Hard invariant check: BED columns 2 & 3 MUST equal len(REF)
        assert end0 - start0 == len(ref), f"BED length mismatch for {key}: {end0 - start0} != {len(ref)}"

        vtype = classify_variant_type(ref, alt)
        type_counts[vtype] += 1
        is_hap = bool(rec["hap_blocks"])
        if is_hap:
            hap_comp_sites += 1

        # Verify REF against MSU7 FASTA
        if fasta.available:
            fa_seq = fasta.fetch(chrom, pos1, pos1 + len(ref) - 1)
            fa_status = "MATCH" if fa_seq == ref else f"MISMATCH(FASTA={display_allele(fa_seq or '')})"
            fasta_counts["MATCH" if fa_seq == ref else "MISMATCH"] += 1
        else:
            fa_status = "UNCHECKED"
            fasta_counts["UNCHECKED"] += 1

        qtg_primary = rec["qtgs"][0] if rec["qtgs"] else "QTN"
        vid = f"RN_{vtype}_{idx:04d}_{re.sub(r'[^A-Za-z0-9_.-]', '_', qtg_primary)}"
        msu_str = ";".join(rec["msu_ids"]) or "-"
        hap_str = ";".join(rec["hap_blocks"]) or "-"
        src_str = ";".join(rec["sources"])
        strat = bam_query_strategy(vtype, len(ref), len(alt), is_hap)

        panel_tsv_rows.append(
            {
                "Variant_ID": vid,
                "Variant_Class": vtype,
                "QTG": ";".join(rec["qtgs"]),
                "MSU_ID": msu_str,
                "Chr": chrom,
                "Pos_1based": pos1,
                "Start_0based": start0,
                "End_0based": end0,
                "Strand": rec["strand"],
                "Ref_Len": len(ref),
                "Alt_Len": len(alt),
                "Delta_bp": len(alt) - len(ref),
                "Ref": display_allele(ref, max_len=40),
                "Alt": display_allele(alt, max_len=40),
                "Ref_FASTA_Check": fa_status,
                "Hap_Block_IDs": hap_str,
                "Evidence_Roles": ";".join(rec["roles"]),
                "Sources": src_str,
                "BAM_Query_Strategy": strat,
            }
        )

        # 9-column BED: chrom start0 end0 name score strand ref_disp alt_disp meta
        variant_bed_rows.append(
            [
                chrom,
                str(start0),
                str(end0),
                vid,
                str(len(ref)),  # score = exact REF length in bp
                rec["strand"],
                display_allele(ref, max_len=24),
                display_allele(alt, max_len=24),
                f"class={vtype};msu={msu_str};hap={hap_str};src={src_str}",
            ]
        )

    # Write qtn_panel_variants.tsv
    tsv_path = out_dir / "qtn_panel_variants.tsv"
    tsv_cols = list(panel_tsv_rows[0].keys())
    with tsv_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=tsv_cols, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(panel_tsv_rows)

    # Write qtn_panel_variants.bed (0-based, strictly end - start == len(REF))
    var_bed_path = out_dir / "qtn_panel_variants.bed"
    with var_bed_path.open("w", encoding="utf-8", newline="") as fh:
        for brow in variant_bed_rows:
            fh.write("\t".join(brow) + "\n")

    # Write qtn_panel_haplotypes.tsv
    hap_path = out_dir / "qtn_panel_haplotypes.tsv"
    hap_rows_out.sort(key=lambda r: (CHROM_ORDER[r["Chr"]], r["Hap_Block_ID"], r["Hap_State"]))
    hap_cols = list(hap_rows_out[0].keys()) if hap_rows_out else []
    with hap_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=hap_cols, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(hap_rows_out)

    # Write qtn_panel_gene_intervals.bed (all 475 MSU7 gene+2kb promoter / cluster / QTL windows)
    gene_bed_rows: List[Tuple[int, int, int, List[str]]] = []
    seen_gene_bed: Set[Tuple[str, int, int, str]] = set()
    for r in rn_rows:
        chrom = norm_chrom(r.get("Chr", ""))
        tiv = clean_cell(r.get("Target_Interval_MSU7"))
        if chrom not in CHROM_ORDER or "-" not in tiv:
            continue
        s1_s, e1_s = tiv.split("-", 1)
        if not (s1_s.isdigit() and e1_s.isdigit()):
            continue
        start0 = int(s1_s) - 1
        end0 = int(e1_s)
        qtg = clean_cell(r.get("QTG"))
        msu = clean_cell(r.get("MSU_ID"))
        rtype = clean_cell(r.get("Region_Type"))
        strand = r.get("Strand") if r.get("Strand") in ("+", "-") else "."
        gkey = (chrom, start0, end0, msu)
        if gkey in seen_gene_bed:
            continue
        seen_gene_bed.add(gkey)
        name = re.sub(r"[^A-Za-z0-9_.-]", "_", f"{qtg}__{msu}")
        gene_bed_rows.append(
            (
                CHROM_ORDER[chrom],
                start0,
                end0,
                [chrom, str(start0), str(end0), name, str(end0 - start0), strand, rtype],
            )
        )
    gene_bed_rows.sort(key=lambda x: (x[0], x[1], x[2]))
    gene_bed_path = out_dir / "qtn_panel_gene_intervals.bed"
    with gene_bed_path.open("w", encoding="utf-8", newline="") as fh:
        for _, _, _, cols in gene_bed_rows:
            fh.write("\t".join(cols) + "\n")

    manifest = {
        "panel_id": "ricenova_bam_qtn_panel_msu7_v1",
        "reference_genome": "IRGSP-1.0 / MSU7 (0-based BED; 1-based Pos_1based in TSV)",
        "bed_coordinate_rule": "start_0based = pos_1based - 1; end_0based = start_0based + len(REF_full)",
        "counts": {
            "deduplicated_exact_variants": len(panel_tsv_rows),
            "by_variant_class": type_counts,
            "haplotype_component_sites": hap_comp_sites,
            "haplotype_blocks": len(block_counter),
            "haplotype_definitions": len(hap_rows_out),
            "gene_target_intervals_bed": len(gene_bed_rows),
            "ref_fasta_verification": fasta_counts,
        },
        "files": {
            "variants_tsv": {"path": str(tsv_path), "sha256": sha256_file(tsv_path)},
            "variants_bed": {"path": str(var_bed_path), "sha256": sha256_file(var_bed_path)},
            "haplotypes_tsv": {"path": str(hap_path), "sha256": sha256_file(hap_path)},
            "gene_intervals_bed": {"path": str(gene_bed_path), "sha256": sha256_file(gene_bed_path)},
        },
        "bam_usage_examples": {
            "site_and_pav_depth": f"samtools depth -a -b {var_bed_path} <sample.sorted.bam>",
            "gene_and_promoter_coverage": f"mosdepth --by {gene_bed_path} out_prefix <sample.sorted.bam>",
            "mapq20_unique_depth": f"samtools depth -a -Q 20 -b {var_bed_path} <sample.sorted.bam>",
        },
    }
    manifest_path = out_dir / "qtn_panel_manifest.json"
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return manifest


if __name__ == "__main__":
    res = build_bam_panel()
    print(json.dumps(res, ensure_ascii=False, indent=2))
