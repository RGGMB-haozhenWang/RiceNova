"""Checksum-validated, read-only v21 evidence catalogue; no genotype inference.

Broad literature priors retain their original tiers. Only exact registered MSU/RAP
identities link to CuratedKB; those links never upgrade a literature evidence tier.
"""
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

from .curated_kb import CLASSES, get_kb

ROOT = Path(__file__).resolve().parents[1]
FILES = {name: "riceflux_v21_" + name + ".tsv" for name in
         ("gene_index", "qtn_prior_table", "haplotype_effects", "effect_sizes")}
FILES["manifest"] = "manifest.json"
COUNTS = {"gene_index": 1207, "qtn_prior_table": 4013,
          "haplotype_effects": 2137, "effect_sizes": 2137}
TIERS = {"T1": "DNA 定义与效应证据", "T2": "DNA 已定义，效应待核",
         "T3": "自然变异线索，定义不全", "T4": "功能扰动"}
_ID = re.compile(r"(?:LOC_Os\d{2}g\d{5}|Os\d{2}g\d{7})", re.ASCII)
Record = dict[str, Any]


def _table(data: bytes, columns: list[str]) -> list[dict[str, str]]:
    # newline='' is essential: quoted CR/LF must not split evidence records.
    reader = csv.DictReader(io.StringIO(data.decode("utf-8-sig"), newline=""), delimiter="\t", strict=True)
    if reader.fieldnames != columns:
        raise ValueError("v21 table columns disagree with manifest")
    rows = []
    for row in reader:
        if None in row or any(value is None for value in row.values()):
            raise ValueError("Malformed v21 table row")
        rows.append({key: re.sub(r"[\r\n]+", " ", value) for key, value in row.items()})
    return rows


class V21KB:
    """Preserve all source rows, index identities, and expose display-only joins."""

    def __init__(self, v21_dir: Optional[Path] = None, kb_dir: Optional[Path] = None) -> None:
        folder = Path(v21_dir) if v21_dir is not None else ROOT / "data" / "v21_kb"
        raw_manifest = (folder / FILES["manifest"]).read_bytes()
        self.manifest = json.loads(raw_manifest)
        if self.manifest.get("release") != "riceflux_v21":
            raise ValueError("Expected riceflux_v21 release")
        self.sha256 = hashlib.sha256(raw_manifest).hexdigest()
        self.files = {"manifest": raw_manifest}
        self.tables = {}
        for key, count in COUNTS.items():
            filename = FILES[key]
            meta = self.manifest["files"][filename]
            data = (folder / filename).read_bytes()
            if hashlib.sha256(data).hexdigest() != meta["sha256"] or len(data) != meta["bytes"]:
                raise ValueError("v21 release checksum mismatch: " + filename)
            rows = _table(data, meta["columns"])
            if len(rows) != count or len(rows) != meta["rows"]:
                raise ValueError("v21 row inventory mismatch: " + filename)
            tier_key = "Evidence_Tier" if key in ("gene_index", "qtn_prior_table") else "evidence_tier"
            tiers = Counter(r[tier_key] for r in rows) if key != "effect_sizes" else Counter()
            if dict(tiers) != meta["tier_counts"] or any(t not in TIERS for t in tiers):
                raise ValueError("v21 tier inventory mismatch: " + filename)
            self.files[key] = data
            self.tables[key] = rows

        kb = get_kb(kb_dir)
        self.genes: dict[str, Record] = {}
        identities = defaultdict(set)
        aliases = defaultdict(set)
        for row in self.tables["gene_index"]:
            key = row["source_gene_id"]
            if key in self.genes or not _ID.fullmatch(key):
                raise ValueError("Duplicate or invalid v21 gene identity: " + key)
            ids = {part.strip() for k in ("source_gene_id", "MSU_ID", "riceflux_gene_id")
                   for part in row[k].split(";") if part.strip()}
            if any(not _ID.fullmatch(identity) for identity in ids):
                raise ValueError("Unregistered v21 identity: " + key)
            for identity in ids:
                identities[identity.casefold()].add(key)
                aliases[identity.casefold()].add(key)
            # Semicolons belong to names such as OsHKT1;5; pipes separate aliases.
            for symbol in [row["QTG"], *re.split(r"[/|\s]+", row["QTG"])]:
                if symbol:
                    aliases[symbol.casefold()].add(key)
            self.genes[key] = {"gene_id": key, "qtg": row["QTG"], "msu_id": row["MSU_ID"],
                               "rap_id": row["riceflux_gene_id"], "evidence_tier": row["Evidence_Tier"],
                               "variation_origin": row["Variation_Origin"], "traits": row["Traits"],
                               "source_doi": row["Source_DOI"], "review_gap": row["Review_Gap"],
                               "gene_index": row, "priors": [], "haplotype_effects": [],
                               "effect_sizes": [], "curated_ids": [], "curated": None}
        ambiguous_ids = sorted(k for k, values in identities.items() if len(values) > 1)
        if ambiguous_ids:
            raise ValueError("Ambiguous registered v21 IDs: " + ", ".join(ambiguous_ids))
        for table, target in (("qtn_prior_table", "priors"), ("haplotype_effects", "haplotype_effects"),
                              ("effect_sizes", "effect_sizes")):
            for row in self.tables[table]:
                ids = [row.get("MSU_ID", ""), row.get("RAP_ID", "")] if target == "priors" else [row["gene_id"]]
                candidates = set().union(*(identities.get(part.strip().casefold(), set())
                                           for value in ids for part in value.split(";") if part.strip()))
                if len(candidates) != 1:
                    raise ValueError("Missing or ambiguous v21 row identity: " + repr(ids))
                self.genes[next(iter(candidates))][target].append(row)

        for curated_id, curated in kb.genes.items():
            candidates = identities.get(curated_id.casefold(), set())
            if len(candidates) == 1:
                gene = self.genes[next(iter(candidates))]
                if gene["curated"] is not None:
                    raise ValueError("Multiple curated loci link to one v21 gene")
                gene["curated_ids"].append(curated_id)
                gene["curated"] = curated
                for symbol in curated["aliases"]:
                    for alias in [symbol, *re.split(r"[/|\s]+", symbol)]:
                        if alias:
                            aliases[alias.casefold()].add(gene["gene_id"])

        self._aliases = {key: next(iter(values)) for key, values in aliases.items() if len(values) == 1}
        self._ambiguous = {k: ids for k, ids in aliases.items() if len(ids) > 1}

        self._cards = []
        for gene in self.genes.values():
            curated = gene["curated"]
            gene["site_count"] = len(curated["sites"]) if curated else 0
            gene["has_bam_bed"] = gene["site_count"] > 0
            gene["variant_classes"] = [kind for kind in CLASSES if curated and any(
                item["variant_class"] == kind for item in curated["sites"] + curated["haplotypes"])]
            for target, count_key in (("priors", "prior_count"), ("haplotype_effects", "haplotype_effect_count"),
                                      ("effect_sizes", "effect_size_count")):
                gene[count_key] = len(gene[target])
            if gene["prior_count"] != int(gene["gene_index"]["n_rows"]):
                raise ValueError("Gene prior inventory mismatch: " + gene["gene_id"])
            if (gene["haplotype_effect_count"] != int(gene["gene_index"]["Effect_Count"])
                    or gene["effect_size_count"] != gene["haplotype_effect_count"]):
                raise ValueError("Gene effect inventory mismatch: " + gene["gene_id"])
            self._cards.append({key: value for key, value in gene.items() if key not in
                                ("gene_index", "priors", "haplotype_effects", "effect_sizes", "curated")})
        self.summary = {
            "release": "riceflux_v21", "is_synthetic": False,
            "genes": len(self.genes), "priors": len(self.tables["qtn_prior_table"]),
            "haplotype_effects": len(self.tables["haplotype_effects"]),
            "effect_sizes": len(self.tables["effect_sizes"]),
            "by_evidence_tier": dict(Counter(g["evidence_tier"] for g in self.genes.values())),
            "curated_linked_genes": sum(g["curated"] is not None for g in self.genes.values()),
            "curated_unlinked_genes": sum(g["curated"] is None for g in self.genes.values()),
            "bed_genes": sum(g["has_bam_bed"] for g in self.genes.values()),
            "curated_genes_without_v21": sorted(set(kb.genes) - {c for g in self.genes.values() for c in g["curated_ids"]}),
            "ambiguous_identifiers": ambiguous_ids, "ambiguous_aliases": sorted(self._ambiguous),
            "tier_definitions": TIERS, "exact_sites": kb.summary["exact_sites"],
            "haplotypes": kb.summary["haplotypes"],
            "downloads": dict(FILES),
        }
        choices = "|".join(re.escape(k) for k in sorted(aliases, key=len, reverse=True))
        self._matcher = re.compile(r"(?<![a-z0-9_])(?:" + choices + r")(?![a-z0-9_])", re.I | re.ASCII)
        self._index = []
        for card in self._cards:
            gene = self.genes[card["gene_id"]]
            values = [str(value) for value in card.values()]
            for target in ("priors", "haplotype_effects", "effect_sizes"):
                values.extend(value for row in gene[target] for value in row.values())
            if gene["curated"]:
                values.extend(gene["curated"]["aliases"])
            self._index.append((card, " ".join(values).casefold()))

    def gene_detail(self, id_or_symbol: str) -> Optional[Record]:
        return self.genes.get(self._aliases.get(id_or_symbol.strip().casefold(), ""))

    def match_genes(self, query: str) -> list[str]:
        return list(dict.fromkeys(self._aliases[m[0].casefold()] for m in self._matcher.finditer(query)
                                  if m[0].casefold() in self._aliases))

    def search(self, q: str = "", evidence_tier: str = "All", has_bam_bed: str = "all",
               vclass: str = "All", limit: int = 40, offset: int = 0) -> Record:
        tier, bed, kind = evidence_tier.upper(), str(has_bam_bed).casefold(), vclass.casefold()
        if tier not in ("ALL", *TIERS):
            raise ValueError("Unknown v21 evidence tier")
        if bed not in ("all", "yes", "no", "true", "false", "1", "0", "exact_bed_only"):
            raise ValueError("has_bam_bed must be all or exact_bed_only")
        if kind not in {c.casefold() for c in ("All", *CLASSES)}:
            raise ValueError("Unknown curated variant class")
        if isinstance(limit, bool) or isinstance(offset, bool) or not isinstance(limit, int) or not isinstance(offset, int) or not 1 <= limit <= 1000 or offset < 0:
            raise ValueError("limit must be 1–1000; offset must be nonnegative")
        term = q.strip().casefold()
        candidates = self._ambiguous.get(term)
        if term in self._aliases:
            candidates = {self._aliases[term]}
        matches = [card for card, text in self._index
                   if (card["gene_id"] in candidates if candidates else term in text)
                   and (tier == "ALL" or card["evidence_tier"] == tier)
                   and (bed == "all" or card["has_bam_bed"] == (bed in ("yes", "true", "1", "exact_bed_only")))
                   and (kind == "all" or kind in [c.casefold() for c in card["variant_classes"]])]
        return {"is_synthetic": False, "total": len(matches), "offset": offset,
                "results": matches[offset:offset + limit]}


@lru_cache(maxsize=4)
def get_v21(v21_dir: Optional[Path] = None, kb_dir: Optional[Path] = None) -> V21KB:
    return V21KB(v21_dir=v21_dir, kb_dir=kb_dir)
