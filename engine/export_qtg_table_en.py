#!/usr/bin/env python3
"""Build a concise, publication-grade Academic English MSU7 QTG-QTN + Core37 master table
with strand-aware MSU7 interval annotations ready for merging with external riceQTNs tables
and BAM read-coverage checks.

Output format (strict 12-column TSV, 1 consolidated row per unique QTG/Core37 locus):
    QTG  Trait  Function  MSU_ID  Chr  Position  Ref  Hap  Strand  Target_Interval_MSU7  Region_Type  BAM_Merge_Note

All coordinates are 1-based inclusive on IRGSP-1.0 / MSU7. Zero Chinese characters in output.
"""

from __future__ import annotations

import csv
import gzip
import json
import re
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple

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

DEFAULT_OUT_EN_TXT = Path(
    "data/ricenova_qtg_qtn_core37_msu7_en.txt"
)

OUTPUT_COLUMNS_EN = [
    "QTG",
    "Trait",
    "Function",
    "MSU_ID",
    "Chr",
    "Position",
    "Ref",
    "Hap",
    "Strand",
    "Target_Interval_MSU7",
    "Region_Type",
    "BAM_Merge_Note",
]

TRAIT_KEYWORD_MAP: List[Tuple[str, str]] = [
    ("千粒重", "1000-grain weight"),
    ("单粒重", "Grain weight"),
    ("五百粒重", "Grain weight"),
    ("粒重", "Grain weight"),
    ("粒长宽比", "Grain length-to-width ratio"),
    ("粒长", "Grain length"),
    ("粒宽", "Grain width"),
    ("粒厚", "Grain thickness"),
    ("粒形", "Grain shape"),
    ("籽粒大小", "Grain size"),
    ("每穗粒数", "Grain number/panicle"),
    ("主穗粒数", "Grain number/panicle"),
    ("主穗实粒数", "Filled grains/panicle"),
    ("每穗颖花数", "Spikelets/panicle"),
    ("颖花数", "Spikelet number"),
    ("一次枝梗", "Primary branch number"),
    ("二次枝梗", "Secondary branch number"),
    ("穗长", "Panicle length"),
    ("穗型", "Panicle architecture"),
    ("穗数", "Panicle number"),
    ("结实率", "Seed setting rate"),
    ("籽粒产量", "Grain yield"),
    ("小区产量", "Plot grain yield"),
    ("单株产量", "Grain yield/plant"),
    ("产量", "Grain yield"),
    ("株高", "Plant height"),
    ("分蘖角", "Tiller angle"),
    ("分蘖", "Tiller number"),
    ("抽穗期", "Heading date"),
    ("开花", "Flowering time"),
    ("生育期", "Growth duration"),
    ("直链淀粉", "Amylose content"),
    ("糊化温度", "Gelatinization temperature"),
    ("胶稠度", "Gel consistency"),
    ("垩白", "Grain chalkiness"),
    ("香味", "Grain fragrance"),
    ("食味", "Eating quality"),
    ("米质", "Grain quality"),
    ("淀粉", "Starch quality"),
    ("蛋白", "Grain protein"),
    ("稻瘟病", "Blast resistance"),
    ("白叶枯病", "Bacterial blight resistance"),
    ("褐飞虱", "Brown planthopper resistance"),
    ("稻曲病", "False smut resistance"),
    ("黑条矮缩", "SRBSDV resistance"),
    ("纹枯病", "Sheath blight resistance"),
    ("抗病", "Disease resistance"),
    ("耐冷", "Cold tolerance"),
    ("耐热", "Heat tolerance"),
    ("耐盐", "Salt tolerance"),
    ("耐旱", "Drought tolerance"),
    ("抗倒", "Lodging resistance"),
    ("氮", "Nitrogen use efficiency"),
    ("磷", "Phosphorus efficiency"),
    ("镉", "Low grain cadmium"),
    ("锌", "Grain zinc content"),
    ("铁", "Grain iron content"),
    ("除草剂", "Herbicide tolerance"),
    ("杂交育性", "Indica-japonica hybrid fertility"),
    ("雄性不育恢复", "CMS fertility restoration"),
    ("温敏雄性不育", "TGMS sterility"),
    ("育性", "Fertility"),
    ("花粉", "Pollen fertility"),
    ("萌发", "Seed germination"),
    ("休眠", "Seed dormancy"),
    ("穗发芽", "Pre-harvest sprouting"),
    ("落粒", "Seed shattering"),
    ("芒", "Awn development"),
    ("叶角", "Leaf angle"),
    ("叶形", "Leaf morphology"),
    ("剑叶", "Flag leaf morphology"),
    ("光合", "Photosynthesis"),
    ("衰老", "Leaf senescence"),
    ("根", "Root architecture"),
    ("茎秆", "Culm strength"),
    ("灌浆", "Grain filling"),
]

CORE37_EN_META: Dict[str, Tuple[str, str, str, bool]] = {
    # marker_id: (Name, Trait, Concise Function, is_nlr_or_pav_cluster)
    "coreapp-01": ("Pi1", "Blast resistance", "Donor-specific paired NLR genes (Pik cluster) conferring blast resistance", True),
    "coreapp-02": ("Pi2", "Blast resistance", "NLR resistance locus in Pi2/Piz-t cluster conferring broad-spectrum blast resistance", True),
    "coreapp-03": ("Pi9", "Blast resistance", "Wild-rice-derived NLR locus (O. minuta) conferring broad-spectrum blast resistance", True),
    "coreapp-04": ("Pigm", "Blast resistance", "Paired NLR cluster (PigmR/PigmS) balancing broad blast resistance and yield", True),
    "coreapp-05": ("Piz-t", "Blast resistance", "NLR allele in Pi2/Piz-t cluster recognizing AvrPiz-t for blast resistance", True),
    "coreapp-06": ("Bph6", "Brown planthopper resistance", "Exocyst-associated resistance protein conferring broad-spectrum BPH resistance", False),
    "coreapp-07": ("Bph9", "Brown planthopper resistance", "CC-NB-LRR resistance locus conferring brown planthopper resistance", True),
    "coreapp-08": ("Bph14", "Brown planthopper resistance", "CC-NB-LRR protein activating salicylic acid signaling against brown planthopper", True),
    "coreapp-09": ("Bph15", "Brown planthopper resistance", "Lectin receptor kinase locus conferring brown planthopper resistance", True),
    "coreapp-10": ("xa5", "Bacterial blight resistance", "TFIIAgamma5 V39E missense allele conferring recessive bacterial blight resistance", False),
    "coreapp-11": ("Xa7", "Bacterial blight resistance", "Executor R gene induced by AvrXa7 conferring durable bacterial blight resistance", True),
    "coreapp-12": ("xa13", "Bacterial blight resistance", "OsSWEET11 promoter variant blocking TAL effector induction for blight resistance", False),
    "coreapp-13": ("Xa21", "Bacterial blight resistance", "Receptor-like kinase conferring broad-spectrum bacterial blight resistance", True),
    "coreapp-14": ("Xa23", "Bacterial blight resistance", "Executor R gene conferring broad-spectrum resistance to Xanthomonas oryzae", True),
    "coreapp-15": ("BADH2 (fgr)", "Grain fragrance", "Betaine aldehyde dehydrogenase 2 loss-of-function (8-bp del) elevating 2-AP aroma", False),
    "coreapp-16": ("ALK (SSIIa)", "Gelatinization temperature", "Starch synthase IIa functional SNPs governing amylopectin chain length and GT", False),
    "coreapp-17": ("Wx (GBSSI)", "Amylose content; Eating quality", "Granule-bound starch synthase I alleles controlling amylose content and viscosity", False),
    "coreapp-18": ("TT1", "Heat tolerance", "26S proteasome alpha2 subunit (OgTT1) enhancing thermotolerance by degrading cytotoxic proteins", False),
    "coreapp-19": ("ALS", "Herbicide tolerance", "Acetolactate synthase point mutations conferring imidazolinone/sulfonylurea tolerance", False),
    "coreapp-20": ("S5", "Indica-japonica hybrid fertility", "Tripartite ORF3/4/5 killer-protector system controlling indica-japonica embryo sac fertility", False),
    "coreapp-21": ("Sa", "Indica-japonica hybrid fertility", "Two-gene (SaF/SaM) locus governing indica-japonica hybrid male sterility", False),
    "coreapp-22": ("S7", "Indica-japonica hybrid fertility", "Hybrid sterility locus regulating female gamete fertility in inter-subspecific crosses", False),
    "coreapp-23": ("f5", "Indica-japonica hybrid fertility", "Pollen fertility locus controlling indica-japonica F1 male fertility", False),
    "coreapp-24": ("OsNramp5-126", "Low grain cadmium", "Mn/Cd transporter OsNramp5 loss-of-function allele reducing cadmium uptake", False),
    "coreapp-25": ("qRFS12.01 (False smut)", "False smut resistance", "Linked QTL/SSR anchor interval associated with rice false smut resistance", False),
    "coreapp-26": ("qSRBSDV9 (SRBSDV)", "SRBSDV resistance", "Linked QTL/InDel anchor locus associated with southern rice black-streaked dwarf resistance", False),
    "coreapp-27": ("tms5", "TGMS sterility", "RNase Z(S1) point mutation conferring thermo-sensitive genic male sterility for two-line hybrids", False),
    "coreapp-28": ("OsNramp5-157", "Low grain cadmium", "OsNramp5 InDel variant reducing root cadmium uptake and grain Cd accumulation", False),
    "coreapp-29": ("OsNramp5-266", "Low grain cadmium", "OsNramp5 InDel variant reducing root cadmium uptake and grain Cd accumulation", False),
    "coreapp-30": ("S5-n", "Indica-japonica hybrid fertility", "Wide-compatibility neutral allele at S5 overcoming indica-japonica female sterility", False),
    "coreapp-31": ("f5-n", "Indica-japonica hybrid fertility", "Wide-compatibility neutral allele at f5 improving indica-japonica pollen fertility", False),
    "coreapp-32": ("Sc-j", "Indica-japonica hybrid fertility", "DUF1618-family copy-number/SNP locus regulating indica-japonica hybrid pollen fertility", True),
    "coreapp-33": ("pf12-j", "Indica-japonica hybrid fertility", "Pollen fertility locus regulating hybrid male sterility in indica-japonica crosses", True),
    "coreapp-34": ("Rf1a (RF-FA)", "CMS fertility restoration", "PPR protein restoring fertility to BT-type cytoplasmic male sterile lines", True),
    "coreapp-35": ("OsACC1 (ACC)", "Herbicide tolerance", "Acetyl-CoA carboxylase target-site variants conferring ACCase-inhibitor tolerance", False),
    "coreapp-36": ("Rf4", "CMS fertility restoration", "PPR protein restoring pollen fertility to WA-type cytoplasmic male sterile lines", True),
    "coreapp-37": ("DEP1", "Panicle architecture; Grain yield", "G-protein gamma subunit exon 5 truncation conferring dense, erect panicles and high yield", False),
}


def has_cjk(text: str) -> bool:
    return bool(re.search(r"[\u4e00-\u9fff]", text or ""))


def normalize_traits_en(locus_trait: str, gene_trait: str, trait_class: str) -> str:
    combined = f"{locus_trait}; {gene_trait}"
    found: List[str] = []
    for kw, en in TRAIT_KEYWORD_MAP:
        if kw in combined and en not in found:
            if en == "Grain weight" and "1000-grain weight" in found:
                continue
            found.append(en)
        if len(found) >= 3:
            break
    if found:
        return "; ".join(found)
    tc = clean_cell(trait_class)
    if tc and not has_cjk(tc):
        parts = [p.strip().capitalize() for p in tc.split(";") if p.strip()]
        return "; ".join(dict.fromkeys(parts))[:80]
    return "Agronomic / Yield-related trait"


def load_msu7_gene_models(
    reference_json_gz: Path,
    catalog_gz: Path,
) -> Dict[str, Dict[str, Any]]:
    """Return map of MSU/RAP ID -> {chrom, gene_start, gene_end, strand, target_start, target_end}."""
    models: Dict[str, Dict[str, Any]] = {}

    def add_model(keys: List[str], chrom: str, gs: int, ge: int, strand: str, ts: int, te: int) -> None:
        if not chrom.startswith("Chr"):
            chrom = f"Chr{chrom}"
        entry = {
            "chrom": chrom,
            "gene_start": gs,
            "gene_end": ge,
            "strand": strand if strand in ("+", "-") else "-",
            "target_start": max(1, ts),
            "target_end": te,
        }
        for k in keys:
            if k and k not in models:
                models[k] = entry

    # 1) RiceFlux reference.json.gz (includes exact strand & promoter 2kb)
    with gzip.open(reference_json_gz, "rt", encoding="utf-8") as fh:
        ref_data = json.load(fh)
    for g in ref_data.get("genes", []):
        chrom = clean_cell(g.get("chromosome"))
        gs, ge = g.get("gene_start"), g.get("gene_end")
        if not (chrom and gs and ge):
            continue
        gs, ge = int(gs), int(ge)
        strand = clean_cell(g.get("strand"))
        prom = g.get("promoter") or {}
        if prom.get("start") and prom.get("end"):
            ts = min(gs, int(prom["start"]))
            te = max(ge, int(prom["end"]))
        elif strand == "+":
            ts, te = max(1, gs - 2000), ge
        elif strand == "-":
            ts, te = gs, ge + 2000
        else:
            ts, te = max(1, gs - 2000), ge + 2000
        keys = [clean_cell(g.get("id"))]
        model = clean_cell(g.get("model"))
        if model:
            keys.append(model.split(".")[0])
        add_model(keys, chrom, gs, ge, strand, ts, te)

    # 2) cloned_catalog/genes.tsv.gz fallback
    with gzip.open(catalog_gz, "rt", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            chrom = clean_cell(r.get("chr"))
            gs_s, ge_s = clean_cell(r.get("gene_start")), clean_cell(r.get("gene_end"))
            if not (chrom and gs_s.isdigit() and ge_s.isdigit()):
                continue
            gs, ge = int(gs_s), int(ge_s)
            strand = clean_cell(r.get("strand"))
            if strand == "+":
                ts, te = max(1, gs - 2000), ge
            elif strand == "-":
                ts, te = gs, ge + 2000
            else:
                ts, te = max(1, gs - 2000), ge + 2000
            add_model(
                [clean_cell(r.get("msu")), clean_cell(r.get("rap")), clean_cell(r.get("gene_id"))],
                chrom, gs, ge, strand, ts, te,
            )
    return models


def load_english_gene_annotations(catalog_gz: Path) -> Dict[str, str]:
    ann: Dict[str, str] = {}
    skip_phrases = {
        "expressed protein",
        "hypothetical protein",
        "conserved hypothetical protein",
        "unknown protein",
    }
    with gzip.open(catalog_gz, "rt", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            sa = r.get("source_annotations")
            if not sa:
                continue
            try:
                arr = json.loads(sa)
            except ValueError:
                continue
            best = ""
            for item in arr:
                for key in ("rap_annotation", "msu_annotation"):
                    cand = clean_cell(item.get(key))
                    if not cand or has_cjk(cand):
                        continue
                    for seg in re.split(r"[;|]", cand):
                        seg = seg.strip().rstrip(".")
                        seg = re.sub(r"^Similar to\s+", "", seg, flags=re.IGNORECASE)
                        if not seg or seg.lower() in skip_phrases or seg.lower().startswith("cdna clone"):
                            continue
                        best = seg
                        break
                    if best:
                        break
                if best:
                    break
            if best:
                if len(best) > 105:
                    best = best[:102].rstrip(" ,;") + "..."
                for k in (r.get("msu"), r.get("rap"), r.get("gene_id")):
                    if k and k not in ann:
                        ann[k] = best
    return ann


def _interval_span(interval_str: str) -> int:
    if "-" not in interval_str:
        return 0
    a, b = interval_str.split("-", 1)
    if a.isdigit() and b.isdigit():
        return abs(int(b) - int(a)) + 1
    return 0


def build_english_master_table(
    prior_txt: Path = DEFAULT_PRIOR_TXT,
    riceflux_prior_dir: Path = DEFAULT_RICEFLUX_PRIOR_DIR,
    reference_json_gz: Path = DEFAULT_REFERENCE_JSON_GZ,
    cloned_catalog_gz: Path = DEFAULT_CLONED_CATALOG_GZ,
    core37_dir: Path = DEFAULT_CORE37_DIR,
    out_txt: Path = DEFAULT_OUT_EN_TXT,
) -> Dict[str, Any]:
    prior_rows = load_prior_477(prior_txt)
    gene_models = load_msu7_gene_models(reference_json_gz, cloned_catalog_gz)
    en_anns = load_english_gene_annotations(cloned_catalog_gz)

    v4_genes = load_tsv(riceflux_prior_dir / "v4_prior_genes.tsv")
    rap_to_msu: Dict[str, str] = {}
    for g in v4_genes:
        rap = clean_cell(g.get("rap"))
        msu = clean_cell(g.get("msu")) or clean_cell(g.get("id"))
        if rap and msu:
            rap_to_msu[rap] = msu

    rf_events_by_msu: Dict[str, List[Dict[str, str]]] = {}
    for ev in load_tsv(riceflux_prior_dir / "prior_events.tsv"):
        rap = clean_cell(ev.get("RAP"))
        msu = rap_to_msu.get(rap, rap)
        pos_v = clean_cell(ev.get("pos_in_source_order"))
        ref_v = clean_cell(ev.get("reference"))
        st_v = clean_cell(ev.get("reported_state"))
        if (
            ev.get("chr")
            and pos_v and pos_v.upper() != "NA"
            and ref_v and ref_v.upper() != "NA"
            and st_v and st_v.upper() != "NA"
        ):
            rf_events_by_msu.setdefault(msu, []).append(ev)

    c37_notes = load_tsv(core37_dir / "core_app_marker_notes.txt")
    c37_events = load_tsv(core37_dir / "core_app_known_events.txt")
    c37_regions = load_tsv(core37_dir / "core_app_vcf_regions.txt")
    c37_anchors = load_tsv(core37_dir / "core_app_disease_marker_anchors.txt")

    c37_msu: Dict[str, str] = {}
    c37_interval: Dict[str, Tuple[str, str, str]] = {}  # mid -> (chrom, gene_iv, target_with_up2k)
    c37_strand: Dict[str, str] = {}
    pref_kinds = ("gene_model", "primary_gene", "reference_candidate", "locus", "candidate_interval")
    for r in c37_regions:
        mid = r["marker_id"]
        if r.get("assembly") != "MSU7":
            continue
        msu = extract_msu_id(r.get("anchor_or_boundary", ""))
        kind = r.get("region_kind", "")
        note_s = r.get("note", "")
        if "链 +" in note_s or "strand +" in note_s:
            c37_strand[mid] = "+"
        elif "链 -" in note_s or "strand -" in note_s:
            c37_strand[mid] = "-"
        if mid not in c37_msu and msu:
            c37_msu[mid] = msu
        elif msu and kind in pref_kinds and not c37_msu.get(mid, "").startswith("LOC_Os"):
            c37_msu[mid] = msu
        if mid not in c37_interval and r.get("chrom") and r.get("start_1based") and r.get("end_1based"):
            if kind in pref_kinds or not kind.startswith(("upstream", "downstream")):
                s1, e1 = int(r["start_1based"]), int(r["end_1based"])
                st = c37_strand.get(mid, "-")
                ts = max(1, s1 - 2000) if st == "+" else s1
                te = e1 + 2000 if st == "-" else e1
                if e1 - s1 > 50000:
                    ts, te = s1, e1  # do not expand Mb-scale QTL windows
                c37_interval[mid] = (r["chrom"], f"{s1}-{e1}", f"{ts}-{te}")

    c37_events_by_mid: Dict[str, List[Dict[str, str]]] = {}
    for ev in c37_events:
        if ev.get("assembly") == "MSU7" and ev.get("chrom") and ev.get("pos_1based"):
            c37_events_by_mid.setdefault(ev["marker_id"], []).append(ev)

    c37_anchors_by_mid: Dict[str, List[Dict[str, str]]] = {}
    for anc in c37_anchors:
        if anc.get("assembly") == "MSU7" and anc.get("chrom") and anc.get("start_1based"):
            c37_anchors_by_mid.setdefault(anc["marker_id"], []).append(anc)

    grouped_prior: Dict[str, List[Dict[str, str]]] = {}
    for row in prior_rows:
        gid = clean_cell(row.get("Gene_ID")) or clean_cell(row.get("QTG"))
        grouped_prior.setdefault(gid, []).append(row)

    c37_by_msu: Dict[str, List[str]] = {}
    for note in c37_notes:
        mid = clean_cell(note["marker_id"])
        msu = c37_msu.get(mid, "")
        if msu:
            c37_by_msu.setdefault(msu, []).append(mid)

    out_rows: List[Dict[str, str]] = []
    emitted_core37: Set[str] = set()
    region_type_counts: Dict[str, int] = {}

    def record_row(row_dict: Dict[str, str]) -> None:
        rt = row_dict["Region_Type"]
        region_type_counts[rt] = region_type_counts.get(rt, 0) + 1
        out_rows.append(row_dict)

    # 1) Consolidated 1-row-per-gene for all 477 reviewed QTGs
    for gid, rows in grouped_prior.items():
        qtg = clean_cell(rows[0].get("QTG"))
        msu_id = clean_cell(rows[0].get("Gene_ID"))
        if has_cjk(qtg):
            qtg = re.sub(r"[\u4e00-\u9fff（）()]+", "", qtg).strip() or msu_id

        lt = "; ".join(clean_cell(r.get("Locus_trait")) for r in rows if r.get("Locus_trait"))
        gt = "; ".join(clean_cell(r.get("Gene_trait")) for r in rows if r.get("Gene_trait"))
        tc = "; ".join(clean_cell(r.get("Trait_class")) for r in rows if r.get("Trait_class"))
        trait_en = normalize_traits_en(lt, gt, tc)
        func_en = en_anns.get(msu_id, "") or f"Cloned rice QTG regulating {trait_en.lower()}"

        gm = gene_models.get(msu_id)
        strand = gm["strand"] if gm else "-"
        target_iv = f"{gm['target_start']}-{gm['target_end']}" if gm else "-"

        exact_row = next(
            (r for r in rows if clean_cell(r.get("Assembly")).upper() == "MSU7" and r.get("Chr") and r.get("Pos")),
            None,
        )
        rf_evs = rf_events_by_msu.get(msu_id, [])
        overlap_mids = c37_by_msu.get(msu_id, [])

        if exact_row:
            chrom = clean_cell(exact_row["Chr"])
            pos = clean_cell(exact_row["Pos"])
            ref = clean_cell(exact_row["Ref"])
            alt = clean_cell(exact_row["Alt"])
            vtype = clean_cell(exact_row.get("Type"))
            vtype_en = "InDel" if "indel" in vtype.lower() or "重复" in vtype else ("SNP" if len(ref) == len(alt) == 1 else "Variant")
            hap = f"ALT={alt} ({vtype_en}; Causal)"
            rtype = "causal_site"
            note = "Exact MSU7 causal site; check site DP/GQ and gene+2kb promoter coverage"
        elif rf_evs:
            first = rf_evs[0]
            chrom = clean_cell(first["chr"])
            pos = clean_cell(first["pos_in_source_order"])
            ref = clean_cell(first["reference"])
            same_sites = [e for e in rf_evs if clean_cell(e["pos_in_source_order"]) == pos]
            unique_states = list(dict.fromkeys(clean_cell(e["reported_state"]) for e in same_sites if e.get("reported_state")))
            shown = [f"Hap{i+1}:{st}" for i, st in enumerate(unique_states[:2])]
            extra = f" (+{len(unique_states)-2} haps)" if len(unique_states) > 2 else ""
            hap = "; ".join(shown) + extra + " (MSU7 haplotype)"
            rtype = "haplotype_sites"
            if "NA" in pos.split(","):
                note = "Multi-site haplotype with unlocated component (NA); drop NA before BED"
            else:
                note = "Verified MSU7 multi-site haplotype; split sites for per-base BAM DP/GQ"
        elif overlap_mids and c37_events_by_mid.get(overlap_mids[0]):
            ev0 = c37_events_by_mid[overlap_mids[0]][0]
            chrom = clean_cell(ev0["chrom"])
            pos = clean_cell(ev0["pos_1based"])
            ref = clean_cell(ev0.get("ref")) or "-"
            alt = clean_cell(ev0.get("alt"))
            hap = f"ALT={alt} (Prior site)" if alt else "Prior site"
            rtype = "prior_site"
            note = "Exact MSU7 prior site; check DP/GQ and structural indel/PAV support"
        elif gm:
            chrom = gm["chrom"]
            pos = f"{gm['gene_start']}-{gm['gene_end']}"
            ref = "-"
            n_nat = sum(1 for r in rows if clean_cell(r.get("Class")) == "自然位点")
            hap = f"Reviewed QTG ({n_nat} natural locus records; gene interval)" if n_nat else "Reviewed QTG (gene interval)"
            rtype = "gene_interval"
            note = "Gene body + upstream 2kb promoter target; use exon/window depth (not only mean)"
        else:
            chrom, pos, ref = "-", "-", "-"
            hap = "Reviewed QTG (MSU7 locus unmapped)"
            rtype = "unmapped"
            note = "No MSU7 model coordinate; resolve MSU7/RAP-DB ID before BAM BED merge"

        if overlap_mids:
            tag = ", ".join(overlap_mids)
            hap += f" [Core37:{tag}]"
            for mid in overlap_mids:
                if len(c37_by_msu[msu_id]) == 1:
                    emitted_core37.add(mid)

        record_row(
            {
                "QTG": qtg,
                "Trait": trait_en,
                "Function": func_en,
                "MSU_ID": msu_id or "-",
                "Chr": chrom,
                "Position": pos,
                "Ref": ref,
                "Hap": hap,
                "Strand": strand,
                "Target_Interval_MSU7": target_iv,
                "Region_Type": rtype,
                "BAM_Merge_Note": note,
            }
        )

    # 2) Append all remaining Core 37 markers (guaranteed 37/37 coverage)
    core37_added = 0
    for note_row in c37_notes:
        mid = clean_cell(note_row["marker_id"])
        if mid in emitted_core37:
            continue
        name_en, trait_en, func_en, is_cluster = CORE37_EN_META[mid]
        msu_id = c37_msu.get(mid, "-")
        itype = (clean_cell(note_row.get("input_type")) or "QTL/SSR").replace("（", "(").replace("）", ")")

        gm = gene_models.get(msu_id)
        strand = gm["strand"] if gm else c37_strand.get(mid, "-")
        if gm:
            target_iv = f"{gm['target_start']}-{gm['target_end']}"
        elif mid in c37_interval:
            target_iv = c37_interval[mid][2]
        else:
            target_iv = "-"

        evs = c37_events_by_mid.get(mid, [])
        ancs = c37_anchors_by_mid.get(mid, [])

        if evs:
            ev0 = evs[0]
            chrom = clean_cell(ev0["chrom"])
            pos = clean_cell(ev0["pos_1based"])
            ref = clean_cell(ev0.get("ref")) or "-"
            alt = clean_cell(ev0.get("alt"))
            extra = f"; +{len(evs)-1} sites" if len(evs) > 1 else ""
            hap = f"ALT={alt}{extra} [Core37:{mid}, {itype}]" if alt else f"Prior site [Core37:{mid}, {itype}]"
            rtype = "cluster_or_pav_interval" if is_cluster else "prior_site"
            bnote = (
                "NLR/PAV cluster proxy site: check MAPQ>=20 and donor-specific copy structure"
                if is_cluster
                else "Exact MSU7 Core37 site; check DP>=8, GQ>=20 (explicit 0/0 only for REF)"
            )
        elif ancs:
            anc0 = ancs[0]
            chrom = clean_cell(anc0["chrom"])
            s_min = min(int(a["start_1based"]) for a in ancs)
            e_max = max(int(a["end_1based"]) for a in ancs)
            pos = f"{s_min}-{e_max}"
            target_iv = pos
            ref = "-"
            assays = ", ".join(dict.fromkeys(clean_cell(a.get("assay_id")) for a in ancs if a.get("assay_id")))
            hap = f"Anchor:{assays} [Core37:{mid}, {itype}]"
            rtype = "qtl_anchor_interval"
            span = e_max - s_min + 1
            bnote = (
                f"Wide QTL anchor ({span:,} bp): check primer sites only, do not average whole-window depth"
                if span > 100000
                else "QTL/InDel anchor interval; inspect amplicon/indel coverage directly"
            )
        elif mid in c37_interval:
            chrom, pos, target_iv = c37_interval[mid]
            ref = "-"
            hap = f"Gene/cluster interval [Core37:{mid}, {itype}]"
            span = _interval_span(pos)
            if span > 100000:
                rtype = "qtl_anchor_interval"
                bnote = f"Wide interval ({span:,} bp): split into sub-windows, do not average depth"
            elif is_cluster:
                rtype = "cluster_or_pav_interval"
                bnote = "NLR/PAV cluster: compare MAPQ>=0 vs MAPQ>=20; donor PAV may be absent in MSU7"
            else:
                rtype = "gene_interval"
                bnote = "Gene body + upstream 2kb promoter target; check exon depth and soft-clips"
        else:
            chrom, pos, ref, target_iv = "-", "-", "-", "-"
            hap = f"Donor-specific locus [Core37:{mid}, {itype}]"
            rtype = "unmapped"
            bnote = "Donor-specific sequence absent from MSU7; requires donor reference or PCR/KASP"

        record_row(
            {
                "QTG": name_en,
                "Trait": trait_en,
                "Function": func_en,
                "MSU_ID": msu_id or "-",
                "Chr": chrom,
                "Position": pos,
                "Ref": ref,
                "Hap": hap,
                "Strand": strand,
                "Target_Interval_MSU7": target_iv,
                "Region_Type": rtype,
                "BAM_Merge_Note": bnote,
            }
        )
        emitted_core37.add(mid)
        core37_added += 1

    # Verify zero CJK characters anywhere
    cjk_hits = [
        (i + 1, col, row[col])
        for i, row in enumerate(out_rows)
        for col in OUTPUT_COLUMNS_EN
        if has_cjk(row[col])
    ]
    if cjk_hits:
        raise ValueError(f"Found unexpected CJK text in output: {cjk_hits[:5]}")

    out_txt.parent.mkdir(parents=True, exist_ok=True)
    with out_txt.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=OUTPUT_COLUMNS_EN, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    manifest = {
        "output_file": str(out_txt),
        "output_sha256": sha256_file(out_txt),
        "language": "Academic English (0 CJK characters verified)",
        "reference_genome": "IRGSP-1.0 / MSU7 (1-based inclusive)",
        "columns": OUTPUT_COLUMNS_EN,
        "counts": {
            "total_rows": len(out_rows),
            "prior_477_genes": len(grouped_prior),
            "core37_markers_covered": len(emitted_core37),
            "core37_distinct_rows_added": core37_added,
            "region_types": region_type_counts,
        },
    }
    out_txt.with_suffix(".manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    return manifest


if __name__ == "__main__":
    res = build_english_master_table()
    print(json.dumps(res, ensure_ascii=False, indent=2))
