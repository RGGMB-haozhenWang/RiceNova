"""Deterministic virtual private dataset generator for RiceNova development.

Generates a self-contained synthetic private breeding panel (120 accessions, 6 classic
rice yield/architecture QTNs) under IRGSP-1.0 / MSU7 coordinates with explicit
3-tier genotyping evidence (Causal Variant / Locus Site / Haplotype) and realistic
phenotype distributions. The dataset manifest explicitly marks the entire panel
`is_synthetic: true`; none of these calls or effects is experimental evidence.
"""

from __future__ import annotations

import csv
import io
import json
import random
from pathlib import Path
from typing import Any

from .schema import REFERENCE_GENOME, TRAIT_METADATA, classify_variant_size

SEED = 20261208


def build_gene_definitions() -> list[dict[str, Any]]:
    """Return 6 classic rice QTNs with full 3-tier evidence specifications."""
    genes = [
        {
            "gene_id": "GS3",
            "symbol": "GS3",
            "msu_id": "Os03g0407400",
            "id_note": "RAP-DB fallback ID (MSU7 lacks official model; coordinates anchored to IRGSP-1.0/MSU7)",
            "chrom": "Chr3",
            "gene_start": 16729501,
            "gene_end": 16735109,
            "strand": "-",
            "primary_trait": "GL",
            "linked_traits": ["GL", "TGW"],
            "mechanism_summary": "编码跨膜G蛋白γ亚基，负调控籽粒长度；第2外显子C→A无义突变导致蛋白截短，解除对粒长的抑制，显著增加粒长与千粒重。",
            "alleles": [
                {
                    "allele_id": "GS3-C",
                    "label": "GS3-C (野生短粒型 / REF)",
                    "short_label": "GS3-C (WT)",
                    "is_reference": True,
                    "color": "#64748b",
                    "trait_effects": [
                        {
                            "trait_id": "GL",
                            "trait_direction": "decrease",
                            "breeding_value": "context_dependent",
                            "effect_note": "维持短圆粒表型（粳稻短粒选育可选，长粒优质稻一般为非有利型）",
                        },
                        {
                            "trait_id": "TGW",
                            "trait_direction": "decrease",
                            "breeding_value": "unfavourable",
                            "effect_note": "千粒重相对较低",
                        },
                    ],
                    "functional_note": "完整GS3蛋白保持对籽粒纵向细胞分裂的抑制。",
                },
                {
                    "allele_id": "GS3-A",
                    "label": "GS3-A (长粒无义突变型 / ALT)",
                    "short_label": "GS3-A (Long)",
                    "is_reference": False,
                    "color": "#0f766e",
                    "trait_effects": [
                        {
                            "trait_id": "GL",
                            "trait_direction": "increase",
                            "breeding_value": "favourable",
                            "effect_note": "显著增加粒长（约 +1.2 ~ +1.6 mm）",
                        },
                        {
                            "trait_id": "TGW",
                            "trait_direction": "increase",
                            "breeding_value": "favourable",
                            "effect_note": "伴随粒长增加提升千粒重（约 +2.5 ~ +3.5 g）",
                        },
                    ],
                    "functional_note": "Exon 2 C→A 提前终止密码子（p.Cys55*），功能缺失解除粒长抑制。",
                },
                {
                    "allele_id": "GS3-Het",
                    "label": "GS3-Het (杂合型)",
                    "short_label": "GS3-Het",
                    "is_reference": False,
                    "color": "#d97706",
                    "trait_effects": [
                        {
                            "trait_id": "GL",
                            "trait_direction": "increase",
                            "breeding_value": "context_dependent",
                            "effect_note": "表现为中粒/偏短粒（不完全隐性），后代继续分离",
                        },
                    ],
                    "functional_note": "杂合状态，育种利用需自交纯合固定。",
                },
            ],
            "tiers": {
                "causal_variant": {
                    "site_id": "GS3_CV_16733441",
                    "chrom": "Chr3",
                    "pos": 16733441,
                    "ref": "C",
                    "alt": "A",
                    "sv_len": 0,
                    "variant_class": classify_variant_size("C", "A", 0),
                    "region": "CDS (Exon 2)",
                    "consequence": "stop_gained (p.Cys55*)",
                    "min_dp": 8,
                    "min_gq": 20,
                    "gt_to_allele": {"0/0": "GS3-C", "1/1": "GS3-A", "0/1": "GS3-Het"},
                },
                "locus_site": {
                    "site_id": "GS3_TAG_16732910",
                    "chrom": "Chr3",
                    "pos": 16732910,
                    "ref": "G",
                    "alt": "T",
                    "sv_len": 0,
                    "variant_class": "SNP",
                    "region": "Intron 2 (Tag SNP)",
                    "ld_r2": 0.94,
                    "min_dp": 8,
                    "min_gq": 20,
                    "gt_to_allele": {"0/0": "GS3-C", "1/1": "GS3-A", "0/1": "GS3-Het"},
                },
                "haplotype": {
                    "block_id": "GS3_HAP_CDS_PRO2K",
                    "region": "CDS + Upstream 2 kb Promoter",
                    "min_dp": 8,
                    "min_gq": 20,
                    "het_allele_id": "GS3-Het",
                    "sites": [
                        {"site_id": "GS3_H1_16735900", "chrom": "Chr3", "pos": 16735900, "ref": "A", "alt": "G", "region": "Promoter -800 bp"},
                        {"site_id": "GS3_H2_16734210", "chrom": "Chr3", "pos": 16734210, "ref": "T", "alt": "C", "region": "Exon 1"},
                        {"site_id": "GS3_H3_16731120", "chrom": "Chr3", "pos": 16731120, "ref": "G", "alt": "A", "region": "Exon 5"},
                    ],
                    "haplotypes": [
                        {"hap_id": "Hap1", "signature": "ATG", "allele_id": "GS3-C", "note": "常见短粒单倍型"},
                        {"hap_id": "Hap2", "signature": "GCA", "allele_id": "GS3-A", "note": "长粒优势单倍型"},
                    ],
                },
            },
        },
        {
            "gene_id": "GW5",
            "symbol": "GW5 (qSW5)",
            "msu_id": "LOC_Os05g09520",
            "id_note": "MSU7 official locus",
            "chrom": "Chr5",
            "gene_start": 5360622,
            "gene_end": 5362490,
            "strand": "+",
            "primary_trait": "GW",
            "linked_traits": ["GW", "TGW"],
            "mechanism_summary": "编码钙调蛋白结合蛋白，通过抑制GSK2激酶调控油菜素内酯信号；上游1212-bp大片段缺失（PAV）降低表达量，导致粒宽增加、千粒重提高。",
            "alleles": [
                {
                    "allele_id": "GW5-Ref",
                    "label": "GW5-Ref (完整序列窄粒型 / REF)",
                    "short_label": "GW5-Ref (Slender)",
                    "is_reference": True,
                    "color": "#64748b",
                    "trait_effects": [
                        {
                            "trait_id": "GW",
                            "trait_direction": "decrease",
                            "breeding_value": "context_dependent",
                            "effect_note": "籽粒较细长（长粒低垩白优质籼稻常偏好此型）",
                        },
                        {
                            "trait_id": "TGW",
                            "trait_direction": "decrease",
                            "breeding_value": "context_dependent",
                            "effect_note": "千粒重略低，但有利于外观品质",
                        },
                    ],
                    "functional_note": "完整调控区维持GW5正常表达，限制颖壳横向扩展。",
                },
                {
                    "allele_id": "GW5-Del1212",
                    "label": "GW5-Del1212 (1212-bp缺失宽粒型 / PAV)",
                    "short_label": "GW5-Del (Wide)",
                    "is_reference": False,
                    "color": "#2563eb",
                    "trait_effects": [
                        {
                            "trait_id": "GW",
                            "trait_direction": "increase",
                            "breeding_value": "favourable",
                            "effect_note": "显著增加粒宽（约 +0.40 ~ +0.55 mm）",
                        },
                        {
                            "trait_id": "TGW",
                            "trait_direction": "increase",
                            "breeding_value": "favourable",
                            "effect_note": "提高千粒重（约 +2.0 ~ +3.0 g），需关注垩白代价",
                        },
                    ],
                    "functional_note": "上游1212-bp结构缺失（PAV ≥50 bp）削弱GW5表达，促进籽粒横向膨大。",
                },
                {
                    "allele_id": "GW5-Het",
                    "label": "GW5-Het (PAV杂合携带)",
                    "short_label": "GW5-Het",
                    "is_reference": False,
                    "color": "#d97706",
                    "trait_effects": [
                        {
                            "trait_id": "GW",
                            "trait_direction": "increase",
                            "breeding_value": "context_dependent",
                            "effect_note": "中等粒宽，PAV杂合状态需结合深度复核",
                        },
                    ],
                    "functional_note": "结构变异杂合携带，表型居中。",
                },
            ],
            "tiers": {
                "causal_variant": {
                    "site_id": "GW5_PAV_5360120",
                    "chrom": "Chr5",
                    "pos": 5360120,
                    "ref": "REF_1212BP",
                    "alt": "DEL_1212BP",
                    "sv_len": 1212,
                    "variant_class": classify_variant_size("REF_1212BP", "DEL_1212BP", 1212),
                    "region": "Upstream Promoter (-500 bp)",
                    "consequence": "structural_deletion (1212-bp PAV)",
                    "min_dp": 8,
                    "min_gq": 20,
                    "gt_to_allele": {"0/0": "GW5-Ref", "1/1": "GW5-Del1212", "0/1": "GW5-Het"},
                },
                "locus_site": {
                    "site_id": "GW5_TAG_5361880",
                    "chrom": "Chr5",
                    "pos": 5361880,
                    "ref": "C",
                    "alt": "T",
                    "sv_len": 0,
                    "variant_class": "SNP",
                    "region": "CDS (Tag SNP)",
                    "ld_r2": 0.91,
                    "min_dp": 8,
                    "min_gq": 20,
                    "gt_to_allele": {"0/0": "GW5-Ref", "1/1": "GW5-Del1212", "0/1": "GW5-Het"},
                },
                "haplotype": {
                    "block_id": "GW5_HAP_CDS_PRO2K",
                    "region": "CDS + Upstream 2 kb Promoter",
                    "min_dp": 8,
                    "min_gq": 20,
                    "het_allele_id": "GW5-Het",
                    "sites": [
                        {"site_id": "GW5_H1_5359400", "chrom": "Chr5", "pos": 5359400, "ref": "G", "alt": "A", "region": "Promoter -1.2 kb"},
                        {"site_id": "GW5_H2_5361100", "chrom": "Chr5", "pos": 5361100, "ref": "T", "alt": "C", "region": "CDS"},
                        {"site_id": "GW5_H3_5362210", "chrom": "Chr5", "pos": 5362210, "ref": "A", "alt": "G", "region": "3' UTR"},
                    ],
                    "haplotypes": [
                        {"hap_id": "Hap1", "signature": "GTA", "allele_id": "GW5-Ref", "note": "窄粒单倍型"},
                        {"hap_id": "Hap2", "signature": "ACG", "allele_id": "GW5-Del1212", "note": "宽粒缺失连锁单倍型"},
                    ],
                },
            },
        },
        {
            "gene_id": "Gn1a",
            "symbol": "Gn1a (OsCKX2)",
            "msu_id": "LOC_Os01g10110",
            "id_note": "MSU7 official locus",
            "chrom": "Chr1",
            "gene_start": 5270449,
            "gene_end": 5275452,
            "strand": "+",
            "primary_trait": "GNP",
            "linked_traits": ["GNP"],
            "mechanism_summary": "编码细胞分裂素氧化酶/脱氢酶（OsCKX2），降解幼穗分生组织中的细胞分裂素；第1外显子11-bp缺失降低酶活，促进细胞分裂素积累并增加每穗粒数。",
            "alleles": [
                {
                    "allele_id": "Gn1a-Ref",
                    "label": "Gn1a-Ref (常粒野生型 / REF)",
                    "short_label": "Gn1a-Ref",
                    "is_reference": True,
                    "color": "#64748b",
                    "trait_effects": [
                        {
                            "trait_id": "GNP",
                            "trait_direction": "decrease",
                            "breeding_value": "unfavourable",
                            "effect_note": "每穗粒数处于常规水平",
                        },
                    ],
                    "functional_note": "正常表达OsCKX2，维持常规颖花分化数。",
                },
                {
                    "allele_id": "Gn1a-Del11",
                    "label": "Gn1a-Del11 (11-bp缺失大穗型 / InDel)",
                    "short_label": "Gn1a-Del11 (High GNP)",
                    "is_reference": False,
                    "color": "#059669",
                    "trait_effects": [
                        {
                            "trait_id": "GNP",
                            "trait_direction": "increase",
                            "breeding_value": "favourable",
                            "effect_note": "显著增加每穗粒数（约 +25 ~ +38 粒/穗）",
                        },
                    ],
                    "functional_note": "Exon 1 11-bp 短InDel造成移码/表达下调，幼穗细胞分裂素升高。",
                },
                {
                    "allele_id": "Gn1a-Het",
                    "label": "Gn1a-Het (杂合型)",
                    "short_label": "Gn1a-Het",
                    "is_reference": False,
                    "color": "#d97706",
                    "trait_effects": [
                        {
                            "trait_id": "GNP",
                            "trait_direction": "increase",
                            "breeding_value": "context_dependent",
                            "effect_note": "每穗粒数中度提升，杂合分离",
                        },
                    ],
                    "functional_note": "杂合基因型，需纯合固定。",
                },
            ],
            "tiers": {
                "causal_variant": {
                    "site_id": "Gn1a_INDEL_5270823",
                    "chrom": "Chr1",
                    "pos": 5270823,
                    "ref": "CGCCGCCGCCGC",
                    "alt": "C",
                    "sv_len": 11,
                    "variant_class": classify_variant_size("CGCCGCCGCCGC", "C", 11),
                    "region": "CDS (Exon 1)",
                    "consequence": "frameshift_deletion (11-bp InDel)",
                    "min_dp": 8,
                    "min_gq": 20,
                    "gt_to_allele": {"0/0": "Gn1a-Ref", "1/1": "Gn1a-Del11", "0/1": "Gn1a-Het"},
                },
                "locus_site": {
                    "site_id": "Gn1a_TAG_5272190",
                    "chrom": "Chr1",
                    "pos": 5272190,
                    "ref": "A",
                    "alt": "G",
                    "sv_len": 0,
                    "variant_class": "SNP",
                    "region": "Intron 2 (Tag SNP)",
                    "ld_r2": 0.89,
                    "min_dp": 8,
                    "min_gq": 20,
                    "gt_to_allele": {"0/0": "Gn1a-Ref", "1/1": "Gn1a-Del11", "0/1": "Gn1a-Het"},
                },
                "haplotype": {
                    "block_id": "Gn1a_HAP_CDS_PRO2K",
                    "region": "CDS + Upstream 2 kb Promoter",
                    "min_dp": 8,
                    "min_gq": 20,
                    "het_allele_id": "Gn1a-Het",
                    "sites": [
                        {"site_id": "Gn1a_H1_5269100", "chrom": "Chr1", "pos": 5269100, "ref": "C", "alt": "T", "region": "Promoter -1.3 kb"},
                        {"site_id": "Gn1a_H2_5271500", "chrom": "Chr1", "pos": 5271500, "ref": "G", "alt": "A", "region": "Exon 2"},
                        {"site_id": "Gn1a_H3_5274800", "chrom": "Chr1", "pos": 5274800, "ref": "T", "alt": "C", "region": "Exon 4"},
                    ],
                    "haplotypes": [
                        {"hap_id": "Hap1", "signature": "CGT", "allele_id": "Gn1a-Ref", "note": "常规穗粒数单倍型"},
                        {"hap_id": "Hap2", "signature": "TAC", "allele_id": "Gn1a-Del11", "note": "高粒数Habataki型单倍型"},
                    ],
                },
            },
        },
        {
            "gene_id": "IPA1",
            "symbol": "IPA1 (OsSPL14)",
            "msu_id": "LOC_Os08g39890",
            "id_note": "MSU7 official locus",
            "chrom": "Chr8",
            "gene_start": 25274082,
            "gene_end": 25278690,
            "strand": "+",
            "primary_trait": "GNP",
            "linked_traits": ["GNP", "PH"],
            "mechanism_summary": "编码SBP-box转录因子OsSPL14；第3外显子OsmiR156靶位点C→A点突变解除转录后剪切抑制，形成少蘖、粗秆、大穗的理想株型。",
            "alleles": [
                {
                    "allele_id": "IPA1-Ref",
                    "label": "IPA1-Ref (野生型 / REF)",
                    "short_label": "IPA1-Ref",
                    "is_reference": True,
                    "color": "#64748b",
                    "trait_effects": [
                        {
                            "trait_id": "GNP",
                            "trait_direction": "decrease",
                            "breeding_value": "neutral",
                            "effect_note": "常规穗型与分蘖平衡",
                        },
                    ],
                    "functional_note": "受OsmiR156正常剪切调控。",
                },
                {
                    "allele_id": "IPA1-A",
                    "label": "IPA1-A (理想株型大穗突变 / ALT)",
                    "short_label": "IPA1-A (Ideal)",
                    "is_reference": False,
                    "color": "#7c3aed",
                    "trait_effects": [
                        {
                            "trait_id": "GNP",
                            "trait_direction": "increase",
                            "breeding_value": "favourable",
                            "effect_note": "显著增加每穗粒数（约 +30 ~ +45 粒/穗）与茎秆强度",
                        },
                        {
                            "trait_id": "PH",
                            "trait_direction": "increase",
                            "breeding_value": "context_dependent",
                            "effect_note": "株高轻度增加（约 +5 ~ +8 cm），高肥条件下需配合矮秆基因",
                        },
                    ],
                    "functional_note": "miR156靶位点突变导致OsSPL14过表达，枝梗分化增强。",
                },
                {
                    "allele_id": "IPA1-Het",
                    "label": "IPA1-Het (杂合型)",
                    "short_label": "IPA1-Het",
                    "is_reference": False,
                    "color": "#d97706",
                    "trait_effects": [
                        {
                            "trait_id": "GNP",
                            "trait_direction": "increase",
                            "breeding_value": "favourable",
                            "effect_note": "呈半显性增粒效应，杂交稻配组中常具利用价值",
                        },
                    ],
                    "functional_note": "半显性效应，F1杂种中即可表现大穗优势。",
                },
            ],
            "tiers": {
                "causal_variant": {
                    "site_id": "IPA1_CV_25274449",
                    "chrom": "Chr8",
                    "pos": 25274449,
                    "ref": "C",
                    "alt": "A",
                    "sv_len": 0,
                    "variant_class": "SNP",
                    "region": "CDS (Exon 3 miR156 target)",
                    "consequence": "miRNA_target_disruption (C>A)",
                    "min_dp": 8,
                    "min_gq": 20,
                    "gt_to_allele": {"0/0": "IPA1-Ref", "1/1": "IPA1-A", "0/1": "IPA1-Het"},
                },
                "locus_site": {
                    "site_id": "IPA1_TAG_25275310",
                    "chrom": "Chr8",
                    "pos": 25275310,
                    "ref": "T",
                    "alt": "G",
                    "sv_len": 0,
                    "variant_class": "SNP",
                    "region": "Intron 3 (Tag SNP)",
                    "ld_r2": 0.93,
                    "min_dp": 8,
                    "min_gq": 20,
                    "gt_to_allele": {"0/0": "IPA1-Ref", "1/1": "IPA1-A", "0/1": "IPA1-Het"},
                },
                "haplotype": {
                    "block_id": "IPA1_HAP_CDS_PRO2K",
                    "region": "CDS + Upstream 2 kb Promoter",
                    "min_dp": 8,
                    "min_gq": 20,
                    "het_allele_id": "IPA1-Het",
                    "sites": [
                        {"site_id": "IPA1_H1_25272500", "chrom": "Chr8", "pos": 25272500, "ref": "A", "alt": "T", "region": "Promoter -1.5 kb"},
                        {"site_id": "IPA1_H2_25276200", "chrom": "Chr8", "pos": 25276200, "ref": "C", "alt": "G", "region": "Exon 4"},
                        {"site_id": "IPA1_H3_25278100", "chrom": "Chr8", "pos": 25278100, "ref": "G", "alt": "A", "region": "3' UTR"},
                    ],
                    "haplotypes": [
                        {"hap_id": "Hap1", "signature": "ACG", "allele_id": "IPA1-Ref", "note": "野生株型单倍型"},
                        {"hap_id": "Hap2", "signature": "TGA", "allele_id": "IPA1-A", "note": "理想株型大穗单倍型"},
                    ],
                },
            },
        },
        {
            "gene_id": "Ghd7",
            "symbol": "Ghd7",
            "msu_id": "LOC_Os07g15770",
            "id_note": "MSU7 official locus",
            "chrom": "Chr7",
            "gene_start": 9152377,
            "gene_end": 9155052,
            "strand": "+",
            "primary_trait": "HD",
            "linked_traits": ["HD", "GNP", "PH"],
            "mechanism_summary": "编码含CCT结构域的核蛋白，在长日照下抑制抽穗并同步提高每穗粒数与株高；不同单倍型呈现强/中/弱功能梯度，决定生态区适应性与产量潜力。",
            "alleles": [
                {
                    "allele_id": "Ghd7-Strong",
                    "label": "Ghd7-Strong (强功能晚抽穗大穗型 / Hap1)",
                    "short_label": "Ghd7-Strong",
                    "is_reference": True,
                    "color": "#0284c7",
                    "trait_effects": [
                        {
                            "trait_id": "HD",
                            "trait_direction": "increase",
                            "breeding_value": "context_dependent",
                            "effect_note": "延迟抽穗（约 +12 ~ +18 天），适合华中/华南长生育期生态区",
                        },
                        {
                            "trait_id": "GNP",
                            "trait_direction": "increase",
                            "breeding_value": "favourable",
                            "effect_note": "显著增加每穗粒数（约 +25 ~ +40 粒/穗）",
                        },
                    ],
                    "functional_note": "完整CCT结构域，强力抑制Ehd1，延长营养生长期并扩大穗容量。",
                },
                {
                    "allele_id": "Ghd7-Weak",
                    "label": "Ghd7-Weak (弱功能早抽穗型 / Hap2)",
                    "short_label": "Ghd7-Weak",
                    "is_reference": False,
                    "color": "#e11d48",
                    "trait_effects": [
                        {
                            "trait_id": "HD",
                            "trait_direction": "decrease",
                            "breeding_value": "context_dependent",
                            "effect_note": "显著提早抽穗，适合北方高纬度/双季早稻区",
                        },
                        {
                            "trait_id": "GNP",
                            "trait_direction": "decrease",
                            "breeding_value": "unfavourable",
                            "effect_note": "穗粒数相对降低，需其他增粒位点补偿",
                        },
                    ],
                    "functional_note": "编码区提前终止/弱功能突变，削弱长日照开花抑制。",
                },
                {
                    "allele_id": "Ghd7-Het",
                    "label": "Ghd7-Het (杂合型)",
                    "short_label": "Ghd7-Het",
                    "is_reference": False,
                    "color": "#d97706",
                    "trait_effects": [
                        {
                            "trait_id": "HD",
                            "trait_direction": "increase",
                            "breeding_value": "context_dependent",
                            "effect_note": "抽穗期介于双亲之间，偏晚熟",
                        },
                    ],
                    "functional_note": "杂合状态。",
                },
            ],
            "tiers": {
                "causal_variant": {
                    "site_id": "Ghd7_CV_9153205",
                    "chrom": "Chr7",
                    "pos": 9153205,
                    "ref": "G",
                    "alt": "T",
                    "sv_len": 0,
                    "variant_class": "SNP",
                    "region": "CDS (Exon 1)",
                    "consequence": "stop_gained (p.Glu53*)",
                    "min_dp": 8,
                    "min_gq": 20,
                    "gt_to_allele": {"0/0": "Ghd7-Strong", "1/1": "Ghd7-Weak", "0/1": "Ghd7-Het"},
                },
                "locus_site": {
                    "site_id": "Ghd7_TAG_9154120",
                    "chrom": "Chr7",
                    "pos": 9154120,
                    "ref": "C",
                    "alt": "A",
                    "sv_len": 0,
                    "variant_class": "SNP",
                    "region": "Intron 1 (Tag SNP)",
                    "ld_r2": 0.90,
                    "min_dp": 8,
                    "min_gq": 20,
                    "gt_to_allele": {"0/0": "Ghd7-Strong", "1/1": "Ghd7-Weak", "0/1": "Ghd7-Het"},
                },
                "haplotype": {
                    "block_id": "Ghd7_HAP_CDS_PRO2K",
                    "region": "CDS + Upstream 2 kb Promoter",
                    "min_dp": 8,
                    "min_gq": 20,
                    "het_allele_id": "Ghd7-Het",
                    "sites": [
                        {"site_id": "Ghd7_H1_9151200", "chrom": "Chr7", "pos": 9151200, "ref": "T", "alt": "C", "region": "Promoter -1.1 kb"},
                        {"site_id": "Ghd7_H2_9153600", "chrom": "Chr7", "pos": 9153600, "ref": "A", "alt": "G", "region": "Exon 1"},
                        {"site_id": "Ghd7_H3_9154850", "chrom": "Chr7", "pos": 9154850, "ref": "G", "alt": "A", "region": "Exon 2"},
                    ],
                    "haplotypes": [
                        {"hap_id": "Hap1", "signature": "TAG", "allele_id": "Ghd7-Strong", "note": "强功能广适高产单倍型"},
                        {"hap_id": "Hap2", "signature": "CGA", "allele_id": "Ghd7-Weak", "note": "早熟弱功能单倍型"},
                    ],
                },
            },
        },
        {
            "gene_id": "SD1",
            "symbol": "SD1 (OsGA20ox2)",
            "msu_id": "LOC_Os01g66100",
            "id_note": "MSU7 official locus",
            "chrom": "Chr1",
            "gene_start": 38382382,
            "gene_end": 38385504,
            "strand": "+",
            "primary_trait": "PH",
            "linked_traits": ["PH"],
            "mechanism_summary": "编码赤霉素合成关键酶GA20-氧化酶2；383-bp大片段缺失（绿色革命等位基因）降低赤霉素水平，显著降低株高并提高抗倒伏能力与收获指数。",
            "alleles": [
                {
                    "allele_id": "SD1-WT",
                    "label": "SD1-WT (高秆野生型 / REF)",
                    "short_label": "SD1-WT (Tall)",
                    "is_reference": True,
                    "color": "#64748b",
                    "trait_effects": [
                        {
                            "trait_id": "PH",
                            "trait_direction": "increase",
                            "breeding_value": "unfavourable",
                            "effect_note": "株高偏高（约 120-135 cm），高氮肥下易倒伏",
                        },
                    ],
                    "functional_note": "正常GA20ox2活性，节间伸长充分。",
                },
                {
                    "allele_id": "SD1-Del383",
                    "label": "SD1-Del383 (383-bp半矮秆缺失型 / PAV)",
                    "short_label": "SD1-Del383 (Semi-dwarf)",
                    "is_reference": False,
                    "color": "#0d9488",
                    "trait_effects": [
                        {
                            "trait_id": "PH",
                            "trait_direction": "decrease",
                            "breeding_value": "favourable",
                            "effect_note": "株高显著降低（约 -22 ~ -30 cm），耐肥抗倒伏",
                        },
                    ],
                    "functional_note": "Exon 1-2 383-bp结构缺失（PAV ≥50 bp），赤霉素合成减弱。",
                },
                {
                    "allele_id": "SD1-Het",
                    "label": "SD1-Het (杂合型)",
                    "short_label": "SD1-Het",
                    "is_reference": False,
                    "color": "#d97706",
                    "trait_effects": [
                        {
                            "trait_id": "PH",
                            "trait_direction": "increase",
                            "breeding_value": "context_dependent",
                            "effect_note": "半矮秆多为隐性，杂合株高偏高",
                        },
                    ],
                    "functional_note": "杂合携带，F2分离矮秆株。",
                },
            ],
            "tiers": {
                "causal_variant": {
                    "site_id": "SD1_PAV_38383150",
                    "chrom": "Chr1",
                    "pos": 38383150,
                    "ref": "REF_383BP",
                    "alt": "DEL_383BP",
                    "sv_len": 383,
                    "variant_class": classify_variant_size("REF_383BP", "DEL_383BP", 383),
                    "region": "CDS (Exon 1-2)",
                    "consequence": "structural_deletion (383-bp PAV)",
                    "min_dp": 8,
                    "min_gq": 20,
                    "gt_to_allele": {"0/0": "SD1-WT", "1/1": "SD1-Del383", "0/1": "SD1-Het"},
                },
                "locus_site": {
                    "site_id": "SD1_TAG_38384610",
                    "chrom": "Chr1",
                    "pos": 38384610,
                    "ref": "G",
                    "alt": "C",
                    "sv_len": 0,
                    "variant_class": "SNP",
                    "region": "Exon 3 (Tag SNP)",
                    "ld_r2": 0.92,
                    "min_dp": 8,
                    "min_gq": 20,
                    "gt_to_allele": {"0/0": "SD1-WT", "1/1": "SD1-Del383", "0/1": "SD1-Het"},
                },
                "haplotype": {
                    "block_id": "SD1_HAP_CDS_PRO2K",
                    "region": "CDS + Upstream 2 kb Promoter",
                    "min_dp": 8,
                    "min_gq": 20,
                    "het_allele_id": "SD1-Het",
                    "sites": [
                        {"site_id": "SD1_H1_38381200", "chrom": "Chr1", "pos": 38381200, "ref": "C", "alt": "T", "region": "Promoter -1.1 kb"},
                        {"site_id": "SD1_H2_38384100", "chrom": "Chr1", "pos": 38384100, "ref": "A", "alt": "G", "region": "Intron 2"},
                        {"site_id": "SD1_H3_38385300", "chrom": "Chr1", "pos": 38385300, "ref": "T", "alt": "A", "region": "Exon 3"},
                    ],
                    "haplotypes": [
                        {"hap_id": "Hap1", "signature": "CAT", "allele_id": "SD1-WT", "note": "高秆野生单倍型"},
                        {"hap_id": "Hap2", "signature": "TGA", "allele_id": "SD1-Del383", "note": "绿色革命半矮秆单倍型"},
                    ],
                },
            },
        },
    ]
    return genes


def _encode_gene_calls(
    gene: dict[str, Any],
    true_gt: str,
    target_tier: str,
    rng: random.Random,
    e0_mode: str = "missing",
) -> dict[str, dict[str, Any]]:
    """Synthesize realistic multi-tier site calls for a single sample and gene.

    `true_gt` is '0/0', '1/1', or '0/1'.
    `target_tier` controls which tier wins: 'E1', 'E2', 'E3', or 'E0'.
    """
    calls: dict[str, dict[str, Any]] = {}
    tiers = gene["tiers"]
    cv = tiers["causal_variant"]
    tag = tiers["locus_site"]
    hap = tiers["haplotype"]

    def good_call(gt_val: str) -> dict[str, Any]:
        return {"gt": gt_val, "dp": rng.randint(18, 42), "gq": rng.randint(55, 99)}

    def fail_call(mode: str) -> dict[str, Any]:
        if mode == "low_dp":
            return {"gt": "0/0", "dp": rng.randint(2, 5), "gq": 15}
        return {"gt": "./.", "dp": 0, "gq": 0}

    # Tier 1: Causal Variant
    if target_tier == "E1":
        calls[cv["site_id"]] = good_call(true_gt)
    elif target_tier in ("E2", "E3"):
        calls[cv["site_id"]] = fail_call("low_dp" if rng.random() < 0.4 else "missing")
    else:
        calls[cv["site_id"]] = fail_call("low_dp" if e0_mode == "low_dp" else "missing")

    # Tier 2: Locus / Tag Site
    if target_tier in ("E1", "E2"):
        calls[tag["site_id"]] = good_call(true_gt)
    else:
        calls[tag["site_id"]] = fail_call("missing")

    # Tier 3: Haplotype sites
    hap_sites = hap["sites"]
    if target_tier == "E0" and e0_mode == "unphased_het":
        # Explicitly trigger the unphased multi-het guardrail!
        for idx, s in enumerate(hap_sites):
            calls[s["site_id"]] = good_call("0/1" if idx < 2 else "0/0")
    elif target_tier == "E0":
        # Missing at least one haplotype site
        for idx, s in enumerate(hap_sites):
            calls[s["site_id"]] = fail_call("missing") if idx == 1 else good_call("0/0")
    else:
        for idx, s in enumerate(hap_sites):
            if true_gt == "0/1":
                # Phased het so E3 can resolve cleanly if needed
                calls[s["site_id"]] = good_call("0|1")
            else:
                calls[s["site_id"]] = good_call(true_gt)

    return calls


def _simulate_phenotypes(
    subpop: str,
    true_gts: dict[str, str],
    rng: random.Random,
) -> dict[str, float]:
    """Generate realistic correlated rice phenotypes from true underlying genotypes."""
    # Subpopulation baselines
    base = {
        "Indica": {"GL": 8.4, "GW": 2.65, "TGW": 25.0, "GNP": 148.0, "PH": 116.0, "HD": 94.0},
        "Japonica": {"GL": 7.1, "GW": 3.10, "TGW": 24.2, "GNP": 122.0, "PH": 106.0, "HD": 84.0},
        "Aus": {"GL": 7.8, "GW": 2.75, "TGW": 23.0, "GNP": 132.0, "PH": 120.0, "HD": 88.0},
    }[subpop]

    gl = base["GL"]
    gw = base["GW"]
    tgw = base["TGW"]
    gnp = base["GNP"]
    ph = base["PH"]
    hd = base["HD"]

    # GS3: 1/1 = long grain (+1.45 mm GL, +3.1 g TGW), 0/1 = +0.35 mm GL
    if true_gts["GS3"] == "1/1":
        gl += 1.45
        tgw += 3.1
    elif true_gts["GS3"] == "0/1":
        gl += 0.35
        tgw += 0.7

    # GW5: 1/1 = wide grain (+0.48 mm GW, +2.4 g TGW), 0/1 = +0.20 mm GW
    if true_gts["GW5"] == "1/1":
        gw += 0.48
        tgw += 2.4
    elif true_gts["GW5"] == "0/1":
        gw += 0.20
        tgw += 0.9

    # Gn1a: 1/1 = high grain number (+32 GNP), 0/1 = +14 GNP
    if true_gts["Gn1a"] == "1/1":
        gnp += 32.0
    elif true_gts["Gn1a"] == "0/1":
        gnp += 14.0

    # IPA1: 1/1 = +38 GNP, +6.5 cm PH; 0/1 = +22 GNP, +3.0 cm PH
    if true_gts["IPA1"] == "1/1":
        gnp += 38.0
        ph += 6.5
    elif true_gts["IPA1"] == "0/1":
        gnp += 22.0
        ph += 3.0

    # Ghd7: 1/1 = Weak (early heading -15 d, -28 GNP, -7 cm PH); 0/0 = Strong
    if true_gts["Ghd7"] == "1/1":
        hd -= 15.0
        gnp -= 28.0
        ph -= 7.0
    elif true_gts["Ghd7"] == "0/1":
        hd -= 5.0
        gnp -= 9.0
        ph -= 2.5

    # SD1: 1/1 = Semi-dwarf (-25 cm PH), 0/1 = -4 cm PH
    if true_gts["SD1"] == "1/1":
        ph -= 25.0
    elif true_gts["SD1"] == "0/1":
        ph -= 4.0

    return {
        "GL": round(gl + rng.gauss(0, 0.32), 2),
        "GW": round(gw + rng.gauss(0, 0.12), 2),
        "TGW": round(tgw + rng.gauss(0, 1.35), 2),
        "GNP": round(max(65.0, gnp + rng.gauss(0, 11.5)), 1),
        "PH": round(max(68.0, ph + rng.gauss(0, 5.2)), 1),
        "HD": round(max(60.0, hd + rng.gauss(0, 3.8)), 1),
    }


def _build_mock_payload() -> tuple[dict[str, Any], dict[str, bytes]]:
    """Build seeded synthetic values in memory without filesystem side effects."""
    rng = random.Random(SEED)

    genes = build_gene_definitions()
    gene_ids = [g["gene_id"] for g in genes]

    # 8 named showcase breeding parents with curated multi-tier profiles
    named_parents: list[tuple[str, str, str, str, dict[str, tuple[str, str, str]]]] = [
        (
            "RN-P01",
            "明恢模拟1号 (MH-Sim1)",
            "Indica",
            "高产大穗恢复系亲本（虚拟）",
            {
                "GS3": ("1/1", "E1", "missing"),
                "GW5": ("0/0", "E1", "missing"),
                "Gn1a": ("1/1", "E2", "missing"),
                "IPA1": ("0/1", "E1", "missing"),
                "Ghd7": ("0/0", "E3", "missing"),
                "SD1": ("1/1", "E0", "unphased_het"),
            },
        ),
        (
            "RN-P02",
            "珍汕模拟97B (ZS-Sim97B)",
            "Indica",
            "经典早熟宽粒保持系亲本（虚拟）",
            {
                "GS3": ("0/0", "E1", "missing"),
                "GW5": ("1/1", "E1", "missing"),
                "Gn1a": ("0/0", "E1", "missing"),
                "IPA1": ("0/0", "E2", "missing"),
                "Ghd7": ("1/1", "E1", "missing"),
                "SD1": ("1/1", "E3", "missing"),
            },
        ),
        (
            "RN-P03",
            "日本晴模拟系 (Nip-Sim)",
            "Japonica",
            "参考背景短圆粒粳稻亲本（虚拟）",
            {
                "GS3": ("0/0", "E1", "missing"),
                "GW5": ("1/1", "E2", "missing"),
                "Gn1a": ("0/0", "E3", "missing"),
                "IPA1": ("0/0", "E1", "missing"),
                "Ghd7": ("1/1", "E1", "missing"),
                "SD1": ("0/0", "E1", "missing"),
            },
        ),
        (
            "RN-P04",
            "华占模拟系 (HZ-Sim)",
            "Indica",
            "广适优质长粒骨干亲本（虚拟）",
            {
                "GS3": ("1/1", "E1", "missing"),
                "GW5": ("0/0", "E1", "missing"),
                "Gn1a": ("1/1", "E1", "missing"),
                "IPA1": ("1/1", "E3", "missing"),
                "Ghd7": ("0/0", "E2", "missing"),
                "SD1": ("1/1", "E1", "missing"),
            },
        ),
        (
            "RN-P05",
            "9311模拟系 (9311-Sim)",
            "Indica",
            "两系法核心父本（虚拟）",
            {
                "GS3": ("1/1", "E1", "missing"),
                "GW5": ("0/0", "E2", "missing"),
                "Gn1a": ("0/0", "E1", "missing"),
                "IPA1": ("0/0", "E0", "low_dp"),
                "Ghd7": ("0/0", "E1", "missing"),
                "SD1": ("1/1", "E1", "missing"),
            },
        ),
        (
            "RN-P06",
            "特青模拟系 (TQ-Sim)",
            "Indica",
            "高产多穗供体亲本（虚拟）",
            {
                "GS3": ("0/0", "E2", "missing"),
                "GW5": ("1/1", "E1", "missing"),
                "Gn1a": ("1/1", "E1", "missing"),
                "IPA1": ("0/0", "E3", "missing"),
                "Ghd7": ("0/0", "E1", "missing"),
                "SD1": ("1/1", "E1", "missing"),
            },
        ),
        (
            "RN-P07",
            "武运粳模拟系 (WYJ-Sim)",
            "Japonica",
            "太湖流域优质粳稻亲本（虚拟）",
            {
                "GS3": ("0/0", "E1", "missing"),
                "GW5": ("1/1", "E1", "missing"),
                "Gn1a": ("0/0", "E2", "missing"),
                "IPA1": ("1/1", "E1", "missing"),
                "Ghd7": ("0/0", "E3", "missing"),
                "SD1": ("1/1", "E0", "missing"),
            },
        ),
        (
            "RN-P08",
            "广陆矮模拟系 (GLA-Sim)",
            "Aus",
            "早熟抗逆特色种质亲本（虚拟）",
            {
                "GS3": ("0/0", "E3", "missing"),
                "GW5": ("0/0", "E1", "missing"),
                "Gn1a": ("1/1", "E0", "low_dp"),
                "IPA1": ("0/0", "E1", "missing"),
                "Ghd7": ("1/1", "E2", "missing"),
                "SD1": ("1/1", "E1", "missing"),
            },
        ),
    ]

    accessions: list[dict[str, Any]] = []
    genotypes: dict[str, dict[str, dict[str, Any]]] = {}
    pheno_rows: list[dict[str, Any]] = []

    # 1) Add the 8 named parents
    for sid, name, subpop, role, profile in named_parents:
        accessions.append(
            {
                "sample_id": sid,
                "name": name,
                "subpopulation": subpop,
                "is_parent": True,
                "role_note": role,
            }
        )
        sample_calls: dict[str, dict[str, Any]] = {}
        true_gts: dict[str, str] = {}
        for g in genes:
            gid = g["gene_id"]
            gt_val, tier_code, e0_mode = profile[gid]
            true_gts[gid] = gt_val
            sample_calls.update(_encode_gene_calls(g, gt_val, tier_code, rng, e0_mode=e0_mode))
        genotypes[sid] = sample_calls
        pheno = _simulate_phenotypes(subpop, true_gts, rng)
        pheno_rows.append({"sample_id": sid, "subpopulation": subpop, **pheno})

    # 2) Add 112 virtual panel lines with realistic subpopulation allele frequencies
    subpop_counts = [("Indica", 58), ("Japonica", 38), ("Aus", 16)]
    alt_probs = {
        "Indica": {"GS3": 0.62, "GW5": 0.28, "Gn1a": 0.44, "IPA1": 0.16, "Ghd7": 0.25, "SD1": 0.72},
        "Japonica": {"GS3": 0.18, "GW5": 0.78, "Gn1a": 0.14, "IPA1": 0.24, "Ghd7": 0.55, "SD1": 0.35},
        "Aus": {"GS3": 0.35, "GW5": 0.45, "Gn1a": 0.38, "IPA1": 0.10, "Ghd7": 0.60, "SD1": 0.48},
    }

    line_idx = 1
    for subpop, count in subpop_counts:
        for _ in range(count):
            sid = f"RN-L{line_idx:03d}"
            line_idx += 1
            accessions.append(
                {
                    "sample_id": sid,
                    "name": f"私域品系 {sid}",
                    "subpopulation": subpop,
                    "is_parent": False,
                    "role_note": f"{subpop} 虚拟群体品系",
                }
            )
            sample_calls = {}
            true_gts = {}
            for g in genes:
                gid = g["gene_id"]
                p_alt = alt_probs[subpop][gid]
                r = rng.random()
                if r < p_alt * 0.88:
                    gt_val = "1/1"
                elif r < p_alt:
                    gt_val = "0/1"
                else:
                    gt_val = "0/0"
                true_gts[gid] = gt_val

                # Realistic tier distribution across panel: 58% E1, 20% E2, 15% E3, 7% E0
                tr = rng.random()
                if tr < 0.58:
                    tier_code = "E1"
                    e0_mode = "missing"
                elif tr < 0.78:
                    tier_code = "E2"
                    e0_mode = "missing"
                elif tr < 0.93:
                    tier_code = "E3"
                    e0_mode = "missing"
                else:
                    tier_code = "E0"
                    e0_mode = rng.choice(["missing", "low_dp", "unphased_het"])

                sample_calls.update(_encode_gene_calls(g, gt_val, tier_code, rng, e0_mode=e0_mode))

            genotypes[sid] = sample_calls
            pheno = _simulate_phenotypes(subpop, true_gts, rng)
            pheno_rows.append({"sample_id": sid, "subpopulation": subpop, **pheno})

    # Preserve the original JSON formatting and TSV line endings exactly.
    trait_cols = list(TRAIT_METADATA.keys())
    pheno_buffer = io.StringIO(newline="")
    writer = csv.DictWriter(
        pheno_buffer, fieldnames=["sample_id", "subpopulation"] + trait_cols,
        delimiter="\t",
    )
    writer.writeheader()
    writer.writerows(pheno_rows)
    payload = {
        "genes.json": json.dumps(genes, ensure_ascii=False, indent=2).encode("utf-8"),
        "accessions.json": json.dumps(accessions, ensure_ascii=False, indent=2).encode("utf-8"),
        "genotypes.json": json.dumps(genotypes, ensure_ascii=False).encode("utf-8"),
        "phenotypes.tsv": pheno_buffer.getvalue().encode("utf-8"),
    }

    manifest = {
        "dataset_id": "ricenova_mock_private_v1",
        "dataset_name": "RiceNova 虚拟私域育种群体 (开发演示版)",
        "is_synthetic": True,
        "reference_genome": REFERENCE_GENOME,
        "seed": SEED,
        "counts": {
            "genes": len(genes),
            "accessions": len(accessions),
            "named_parents": len(named_parents),
            "traits": len(trait_cols),
        },
        "gene_ids": gene_ids,
        "trait_ids": trait_cols,
        "disclaimer": "本数据集为开发重构专用的确定性模拟私域数据集，不代表真实实验室测序或田间表型记录。",
    }
    payload["dataset_manifest.json"] = json.dumps(
        manifest, ensure_ascii=False, indent=2
    ).encode("utf-8")
    return manifest, payload


def _strict_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError("duplicate JSON key: " + key)
        result[key] = value
    return result


def _semantic_content(name: str, raw: bytes) -> Any:
    """Allow serialization differences only; every underlying value must match."""
    text = raw.decode("utf-8")
    if name.endswith(".json"):
        parsed = json.loads(text, object_pairs_hook=_strict_object)
        return json.dumps(parsed, ensure_ascii=False, sort_keys=True, allow_nan=False)
    return list(csv.reader(io.StringIO(text, newline=""), delimiter="\t"))


def generate_mock_dataset(out_dir: Path) -> dict[str, Any]:
    """Create a fresh synthetic panel, or verify an existing one without writes.

    Existing complete files are compared against genuine seeded generation,
    first by bytes then semantically (JSON whitespace/key order or TSV newlines).
    An incomplete, malformed or changed dataset raises ValueError before any
    write. Existing files are never replaced, repaired or removed. A nonempty
    directory containing unrelated files is also refused as a fresh destination.
    """
    out_dir = Path(out_dir)
    manifest, payload = _build_mock_payload()
    if out_dir.is_symlink():
        raise ValueError("Refusing a symlink dataset directory: " + str(out_dir))
    if out_dir.exists():
        if not out_dir.is_dir():
            raise ValueError("Dataset destination is not a directory: " + str(out_dir))
        entries = list(out_dir.iterdir())
        if entries:
            problems = []
            for name, expected in payload.items():
                path = out_dir / name
                if path.is_symlink() or not path.is_file():
                    problems.append(name + ": missing or not a regular file")
                    continue
                actual = path.read_bytes()
                if actual != expected:
                    try:
                        equal = _semantic_content(name, actual) == _semantic_content(name, expected)
                    except (ValueError, UnicodeError, csv.Error):
                        equal = False
                    if not equal:
                        problems.append(name + ": differs from seeded synthetic dataset")
            if problems:
                raise ValueError("Existing dataset verification failed; no files changed: " + "; ".join(problems))
            return manifest
    out_dir.mkdir(parents=True, exist_ok=True)
    # Exclusive creation protects existing files even if another writer races
    # the preflight. The manifest is last, so a partial creation is not complete.
    for name, raw in payload.items():
        with (out_dir / name).open("xb") as handle:
            handle.write(raw)
    return manifest
