"""Data schema and evidence-tier constants for RiceNova.

Reference genome: IRGSP-1.0 / MSU7 (with explicit RAP-DB fallback ID where MSU7 lacks a model).
Genotype guardrails:
  - Only QC-passed explicit '0/0' (or '0|0') is REF.
  - Missing ('./.'), absent site, or failed QC (DP < min_dp or GQ < min_gq) is never imputed as '0/0'.
  - Unphased multi-site heterozygotes (>= 2 unphased het sites) remain 'unknown' at haplotype level.
  - Variant class: single-base substitution = SNP, 1-49 bp = Short InDel, >= 50 bp = PAV.
  - trait_direction (increase/decrease/neutral) is strictly separated from breeding_value.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

REFERENCE_GENOME = "IRGSP-1.0 / MSU7"

# Default QC thresholds
DEFAULT_MIN_DP = 8
DEFAULT_MIN_GQ = 20

# Evidence tier hierarchy (highest confidence -> lowest)
TIER_ORDER = ("E1", "E2", "E3", "E0")

TIER_DEFINITIONS: dict[str, dict[str, str]] = {
    "E1": {
        "code": "E1",
        "key": "causal_variant",
        "name": "Causal Variant",
        "label_zh": "一级证据 · 因果变异",
        "short_zh": "因果变异",
        "genotype_evidence": "G_direct",
        "description": "直接检出已验证的因果功能变异（功能SNP / 1-49 bp 短InDel / ≥50 bp 结构PAV），且满足深度与质量质控。",
    },
    "E2": {
        "code": "E2",
        "key": "locus_site",
        "name": "Locus / Tag Site",
        "label_zh": "二级证据 · 功能/标签位点",
        "short_zh": "位点分型",
        "genotype_evidence": "G_chip",
        "description": "因果变异未覆盖或未通过质控时，依据与因果变异高连锁（LD r²）的功能位点或标签SNP进行代理分型。",
    },
    "E3": {
        "code": "E3",
        "key": "haplotype",
        "name": "Haplotype Block",
        "label_zh": "三级证据 · 基因单倍型",
        "short_zh": "单倍型",
        "genotype_evidence": "G_projected",
        "description": "依据CDS及上游2 kb启动子区多位点组合单倍型推断功能等位状态；缺失或未定相多杂合位点保持unknown。",
    },
    "E0": {
        "code": "E0",
        "key": "unresolved",
        "name": "Unresolved / Unknown",
        "label_zh": "未定型 · 证据不足",
        "short_zh": "未定型",
        "genotype_evidence": "unknown",
        "description": "因果变异、标签位点与单倍型均未通过质控或存在未定相多杂合/未登记组合；严禁默认补齐为参考型0/0。",
    },
}

TRAIT_METADATA: dict[str, dict[str, str]] = {
    "GL": {"id": "GL", "name": "Grain Length", "name_zh": "粒长", "unit": "mm"},
    "GW": {"id": "GW", "name": "Grain Width", "name_zh": "粒宽", "unit": "mm"},
    "TGW": {"id": "TGW", "name": "1000-Grain Weight", "name_zh": "千粒重", "unit": "g"},
    "GNP": {"id": "GNP", "name": "Grain Number / Panicle", "name_zh": "每穗粒数", "unit": "grains"},
    "PH": {"id": "PH", "name": "Plant Height", "name_zh": "株高", "unit": "cm"},
    "HD": {"id": "HD", "name": "Heading Date", "name_zh": "抽穗期", "unit": "days"},
}

SUBPOPULATIONS: list[str] = ["Indica", "Japonica", "Aus"]


def locus_id_system(identifier: str) -> str:
    """Keep model provenance explicit, including unmapped Core37 annotations."""
    if re.fullmatch(r"LOC_Os\d{2}g\d{5}", identifier):
        return "MSU7"
    if re.fullmatch(r"Os\d{2}g\d{7}", identifier):
        return "RAP-DB"
    return "unmapped"


def classify_variant_size(ref: str, alt: str, declared_sv_len: int = 0) -> str:
    """Classify a biallelic SNP or length-changing event; reject invalid events.

    Symbolic PAV labels in the synthetic panel require an explicit event length.
    Equal-length multi-base substitutions are not SNPs.
    """
    if not isinstance(ref, str) or not isinstance(alt, str) or not ref or not alt:
        raise ValueError("ref and alt must be nonempty strings")
    if ref.upper() == alt.upper() or isinstance(declared_sv_len, bool) or not isinstance(declared_sv_len, int):
        raise ValueError("invalid variant event or declared length")
    delta = abs(declared_sv_len) if declared_sv_len else abs(len(alt) - len(ref))
    if delta == 0:
        if len(ref) == len(alt) == 1 and ref.upper() in "ACGT" and alt.upper() in "ACGT":
            return "SNP"
        raise ValueError("equal-length multi-base or symbolic events are not SNPs")
    return "Short InDel (1-49 bp)" if delta < 50 else "PAV (>=50 bp)"


_GT_PATTERN = re.compile(r"(0|[1-9][0-9]*)([/|])(0|[1-9][0-9]*)", re.ASCII)


def normalize_gt(gt: str) -> str:
    """Normalize explicit diploid GT only, preserving phase and missingness.

    Partial calls, mixed separators, malformed alleles and non-string payloads
    fail closed. Allele indices are sorted numerically for unphased calls.
    """
    if not isinstance(gt, str):
        return "./."
    match = _GT_PATTERN.fullmatch(gt.strip())
    if not match:
        return "./."
    a, sep, b = match.groups()
    if sep == "/":
        a, b = sorted((a, b), key=lambda allele: (len(allele), allele))
    return a + sep + b


def is_phased(gt: str) -> bool:
    return "|" in normalize_gt(gt)


def is_het(gt: str) -> bool:
    norm = normalize_gt(gt)
    if norm == "./.":
        return False
    a, b = norm.replace("|", "/").split("/")
    return a != b


def gt_to_unphased(gt: str) -> str:
    norm = normalize_gt(gt)
    if norm == "./.":
        return norm
    return "/".join(sorted(norm.replace("|", "/").split("/"), key=lambda allele: (len(allele), allele)))


@dataclass(frozen=True)
class CallQCResult:
    passed: bool
    gt_norm: str
    reason: str
