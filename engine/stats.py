"""Descriptive statistics and an in-memory view of the synthetic panel only."""
from __future__ import annotations

import csv
import json
import math
from collections import Counter
from pathlib import Path
from statistics import fmean, stdev, variance
from typing import Any, Optional

from .schema import REFERENCE_GENOME, SUBPOPULATIONS, TIER_ORDER, TRAIT_METADATA, locus_id_system
from .typing_engine import classify_sample_gene

Record = dict[str, Any]


def summarize_values(values: list[float]) -> Record:
    ordered = sorted(values)
    n = len(ordered)
    if not n:
        return {"n": 0, **dict.fromkeys(("mean", "sd", "min", "q1", "median", "q3", "max"))}

    def quantile(p: float) -> float:
        index = (n - 1) * p
        lo, hi = ordered[int(index)], ordered[math.ceil(index)]
        return lo + (hi - lo) * (index - int(index))

    return {"n": n, "mean": fmean(ordered), "sd": stdev(ordered) if n > 1 else None,
            "min": ordered[0], "q1": quantile(.25), "median": quantile(.5),
            "q3": quantile(.75), "max": ordered[-1]}


def _beta_fraction(a: float, b: float, x: float) -> float:
    """Modified Lentz continued fraction for the incomplete beta function."""
    def nonzero(value: float) -> float:
        return value if abs(value) > 1e-300 else 1e-300

    c = 1.0
    d = 1 / nonzero(1 - (a + b) * x / (a + 1))
    result = d
    for m in range(1, 301):
        z = a + 2 * m
        even = m * (b - m) * x / ((z - 1) * z)
        odd = -(a + m) * (a + b + m) * x / (z * (z + 1))
        for term in (even, odd):
            d = 1 / nonzero(1 + term * d)
            c = nonzero(1 + term / c)
            result *= d * c
        if abs(d * c - 1) <= 2e-14:
            return result
    raise ArithmeticError("Incomplete beta did not converge")


def _student_two_sided(t: float, df: float) -> float:
    """Evaluate the smaller tail directly, including very small p values."""
    a, b = df / 2, .5
    x = df / (df + t * t)
    y = t * t / (df + t * t)
    if not t:
        return 1.0
    if x == 0:
        return 0.0
    log_scale = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
    scale = math.exp(log_scale + a * math.log(x) + b * math.log(y))
    if x < (a + 1) / (a + b + 2):
        return scale * _beta_fraction(a, b, x) / a
    return 1 - scale * _beta_fraction(b, a, y) / b


def welch_t_test(a_vals: list[float], b_vals: list[float]) -> Optional[dict[str, float]]:
    """Welch–Satterthwaite test, group A minus reference B. No rounding for inference."""
    n, m = len(a_vals), len(b_vals)
    if n < 2 or m < 2:
        return None
    a, b = variance(a_vals) / n, variance(b_vals) / m
    if a + b == 0:
        return None  # neither sample estimates any variance
    diff = fmean(a_vals) - fmean(b_vals)
    t = diff / math.sqrt(a + b)
    df = (a + b) ** 2 / (a * a / (n - 1) + b * b / (m - 1))
    return {"diff": diff, "t": t, "df": df, "p_value": _student_two_sided(t, df)}


def _counts(items, keys) -> dict[str, int]:
    counts = Counter(items)
    return {key: counts[key] for key in keys}


class DatasetStore:
    """Load once. A missing site is passed through to QC, never filled with REF."""

    def __init__(self, data_dir: Path) -> None:
        self.data_dir = data_dir

        def read(name: str) -> Any:
            return json.loads((data_dir / f"{name}.json").read_text(encoding="utf-8"))

        self.manifest: Record = read("dataset_manifest")
        if self.manifest.get("is_synthetic") is not True:
            raise ValueError("Expected a synthetic RiceNova panel")
        self.genes: list[Record] = read("genes")
        if self.manifest.get("reference_genome") != REFERENCE_GENOME:
            raise ValueError("Unsupported reference genome")
        for gene in self.genes:
            gene["id_system"] = locus_id_system(gene["msu_id"])
            if gene["id_system"] == "unmapped":
                raise ValueError(f"Missing model ID for {gene['gene_id']}")
            for allele in gene["alleles"]:
                for effect in allele["trait_effects"]:
                    if effect["trait_direction"] not in {"increase", "decrease", "neutral"}:
                        raise ValueError("Invalid trait_direction")
                    if effect["breeding_value"] not in {"favourable", "unfavourable", "context_dependent", "neutral"}:
                        raise ValueError("Invalid breeding_value")
        self.accessions: list[Record] = read("accessions")
        self.genotypes: dict[str, Record] = read("genotypes")
        self.gene_map = {g["gene_id"]: g for g in self.genes}
        self.accession_map = {a["sample_id"]: a for a in self.accessions}
        self.phenotypes: dict[str, dict[str, float]] = {}
        with (data_dir / "phenotypes.tsv").open(encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                self.phenotypes[row["sample_id"]] = {
                    t: float(row[t]) for t in TRAIT_METADATA if row.get(t) not in (None, "", "NA")
                }
        self.typing_matrix = {
            sid: {key: classify_sample_gene(g, self.genotypes.get(sid, {}))
                  for key, g in self.gene_map.items()}
            for sid in self.accession_map
        }

    def get_summary(self) -> Record:
        tiers = (r["evidence_tier"] for sample in self.typing_matrix.values() for r in sample.values())
        return {
            "is_synthetic": True, "manifest": self.manifest, "traits": TRAIT_METADATA,
            "tier_totals": _counts(tiers, TIER_ORDER),
            "subpopulation_counts": _counts((a["subpopulation"] for a in self.accessions), SUBPOPULATIONS),
        }

    def list_genes_overview(self) -> list[Record]:
        result = []
        for gid, gene in self.gene_map.items():
            calls = [row[gid] for row in self.typing_matrix.values()]
            tiers = gene["tiers"]
            sites = [tiers["causal_variant"], tiers["locus_site"], *tiers["haplotype"]["sites"]]
            result.append({
                **{k: gene[k] for k in ("gene_id", "symbol", "msu_id", "id_system", "chrom", "gene_start",
                                        "gene_end", "primary_trait", "linked_traits")},
                "causal_variant_class": tiers["causal_variant"]["variant_class"],
                "site_ids": [site["site_id"] for site in sites],
                "tier_counts": _counts((c["evidence_tier"] for c in calls), TIER_ORDER),
                "allele_counts": dict(Counter(c["allele_id"] for c in calls)),
                "total_accessions": len(calls),
            })
        return result

    def _distribution(self, tid: str, summaries: list[Record], buckets: dict[str, list[Record]]) -> Record:
        groups = []
        values = {}
        ref = next(a["allele_id"] for a in summaries if a["is_reference"])
        for allele in summaries:
            aid = allele["allele_id"]
            pts = []
            for sample in buckets[aid]:
                val = self.phenotypes.get(sample["sample_id"], {}).get(tid)
                if val is not None:
                    pts.append({**sample, "value": val})
            values[aid] = [p["value"] for p in pts]
            groups.append({
                **{k: allele[k] for k in ("allele_id", "short_label", "color", "is_reference")},
                "stats": summarize_values(values[aid]), "points": pts, "vs_ref_welch": None,
            })
        for group in groups:
            aid = group["allele_id"]
            if aid not in (ref, "unknown"):
                group["vs_ref_welch"] = welch_t_test(values[aid], values[ref])
        return {"trait": TRAIT_METADATA[tid], "reference_allele_id": ref, "groups": groups}

    def get_gene_detail(self, gene_id: str, subpop: str = "All") -> Optional[Record]:
        gene = self.gene_map.get(gene_id)
        if not gene:
            return None
        if subpop not in ("All", *SUBPOPULATIONS):
            raise ValueError("未知亚群")
        unknown = {"allele_id": "unknown", "label": "未定型", "short_label": "未定型",
                   "is_reference": False, "color": "#94a3b8", "trait_effects": [],
                   "functional_note": "缺测、质控未通过或单倍型无法确定。"}
        alleles = [*gene["alleles"], unknown]
        buckets: dict[str, list[Record]] = {a["allele_id"]: [] for a in alleles}
        tiers = dict.fromkeys(TIER_ORDER, 0)
        for sid, acc in self.accession_map.items():
            if subpop != "All" and acc["subpopulation"] != subpop:
                continue
            call = self.typing_matrix[sid][gene_id]
            tiers[call["evidence_tier"]] += 1
            buckets[call["allele_id"]].append({
                **{k: acc[k] for k in ("sample_id", "name", "subpopulation", "is_parent")},
                "evidence_tier": call["evidence_tier"],
            })
        total = sum(tiers.values())
        summaries = []
        for allele in alleles:
            rows = buckets[allele["allele_id"]]
            summaries.append({
                **allele, "count": len(rows), "frequency": len(rows) / total if total else 0,
                "tier_counts": _counts((r["evidence_tier"] for r in rows), TIER_ORDER),
                "subpop_counts": _counts((r["subpopulation"] for r in rows), SUBPOPULATIONS),
            })
        return {"is_synthetic": True, "gene": gene, "filter_subpop": subpop,
                "total_accessions": total, "tier_counts": tiers, "allele_summaries": summaries,
                "trait_distributions": {t: self._distribution(t, summaries, buckets)
                                        for t in gene["linked_traits"]}}

    def get_trait_percentile(self, sample_id: str, trait_id: str) -> Optional[float]:
        value = self.phenotypes.get(sample_id, {}).get(trait_id)
        if value is None:
            return None
        cohort = [row[trait_id] for row in self.phenotypes.values() if trait_id in row]
        return round(100 * sum(item <= value for item in cohort) / len(cohort), 1)
