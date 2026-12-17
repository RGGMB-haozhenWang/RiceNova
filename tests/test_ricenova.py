"""Unit and HTTP API integration tests for RiceNova."""

from __future__ import annotations

import csv
import hashlib
import html as html_lib
import io
import json
import sys
import tempfile
import threading
from http.server import ThreadingHTTPServer
import re
import shutil
import subprocess
from unittest.mock import patch
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

APP_ROOT = Path(__file__).resolve().parent.parent
if str(APP_ROOT) not in sys.path:
    sys.path.insert(0, str(APP_ROOT))

from engine.curated_kb import FILES, get_kb
from engine.v21_kb import FILES as V21_FILES, get_v21, V21KB
from engine.schema import classify_variant_size
from engine.mock_data import build_gene_definitions, generate_mock_dataset
from engine.reporter import (
    build_custom_parent_report,
    build_parent_report,
    render_report_markdown,
    render_report_tsv,
)
from engine.stats import DatasetStore, welch_t_test
from engine.typing_engine import classify_sample_gene
from engine.bam_check import run_bam_check
from engine.bam_store import BamCheckStore
from server import DEFAULT_DATA_DIR, dispatch_request, create_wsgi_app, make_handler


def setUpModule():
    # Legacy API tests must never read or create a local operator's history.
    tmp = tempfile.TemporaryDirectory()
    unittest.addModuleCleanup(tmp.cleanup)
    state = patch("server.DEFAULT_STATE_DIR", Path(tmp.name))
    state.start()
    unittest.addModuleCleanup(state.stop)


class TestTypingEngineGuardrails(unittest.TestCase):
    def setUp(self) -> None:
        self.genes = {g["gene_id"]: g for g in build_gene_definitions()}

    def test_e1_causal_variant_priority(self) -> None:
        gs3 = self.genes["GS3"]
        calls = {
            "GS3_CV_16733441": {"gt": "1/1", "dp": 24, "gq": 90},
            "GS3_TAG_16732910": {"gt": "0/0", "dp": 20, "gq": 80},
        }
        res = classify_sample_gene(gs3, calls)
        self.assertEqual(res["evidence_tier"], "E1")
        self.assertEqual(res["genotype_evidence"], "G_direct")
        self.assertEqual(res["allele_id"], "GS3-A")

    def test_low_dp_never_imputes_ref_and_falls_back_to_e2(self) -> None:
        gs3 = self.genes["GS3"]
        calls = {
            "GS3_CV_16733441": {"gt": "0/0", "dp": 3, "gq": 15},  # fails QC
            "GS3_TAG_16732910": {"gt": "1/1", "dp": 22, "gq": 85},
        }
        res = classify_sample_gene(gs3, calls)
        self.assertEqual(res["evidence_tier"], "E2")
        self.assertEqual(res["genotype_evidence"], "G_chip")
        self.assertEqual(res["allele_id"], "GS3-A")
        self.assertIn("low_dp", res["tier_trace"]["E1"]["reason"])

    def test_e3_haplotype_fallback(self) -> None:
        ghd7 = self.genes["Ghd7"]
        calls = {
            "Ghd7_CV_9153205": {"gt": "./.", "dp": 0, "gq": 0},
            "Ghd7_TAG_9154120": {"gt": "./.", "dp": 0, "gq": 0},
            "Ghd7_H1_9151200": {"gt": "1/1", "dp": 20, "gq": 70},
            "Ghd7_H2_9153600": {"gt": "1/1", "dp": 20, "gq": 70},
            "Ghd7_H3_9154850": {"gt": "1/1", "dp": 20, "gq": 70},
        }
        res = classify_sample_gene(ghd7, calls)
        self.assertEqual(res["evidence_tier"], "E3")
        self.assertEqual(res["genotype_evidence"], "G_projected")
        self.assertEqual(res["allele_id"], "Ghd7-Weak")
        self.assertEqual(res["winning_detail"]["haplotype_id"], "Hap2")

    def test_unphased_multi_het_stays_e0_unknown(self) -> None:
        sd1 = self.genes["SD1"]
        calls = {
            "SD1_PAV_38383150": {"gt": "./.", "dp": 0, "gq": 0},
            "SD1_TAG_38384610": {"gt": "./.", "dp": 0, "gq": 0},
            "SD1_H1_38381200": {"gt": "0/1", "dp": 25, "gq": 80},
            "SD1_H2_38384100": {"gt": "0/1", "dp": 25, "gq": 80},
            "SD1_H3_38385300": {"gt": "0/0", "dp": 25, "gq": 80},
        }
        res = classify_sample_gene(sd1, calls)
        self.assertEqual(res["evidence_tier"], "E0")
        self.assertEqual(res["allele_id"], "unknown")
        self.assertEqual(res["tier_trace"]["E3"]["reason"], "unphased_multi_het")

    def test_absent_calls_never_become_ref(self) -> None:
        gw5 = self.genes["GW5"]
        res = classify_sample_gene(gw5, {})
        self.assertEqual(res["evidence_tier"], "E0")
        self.assertEqual(res["allele_id"], "unknown")


class TestStatsAndDataset(unittest.TestCase):
    def setUp(self) -> None:
        self.tmpdir = tempfile.TemporaryDirectory(dir=APP_ROOT)
        self.data_dir = Path(self.tmpdir.name)
        generate_mock_dataset(self.data_dir)
        self.store = DatasetStore(self.data_dir)

    def tearDown(self) -> None:
        self.tmpdir.cleanup()

    def test_mock_dataset_counts_and_parent_tiers(self) -> None:
        self.assertEqual(len(self.store.genes), 6)
        self.assertEqual(len(self.store.accessions), 120)
        # RN-P01 is curated to showcase E1, E2, E3, and E0 together
        report = build_parent_report(self.store, "RN-P01")
        self.assertIsNotNone(report)
        tc = report["summary"]["tier_counts"]
        self.assertGreaterEqual(tc["E1"], 1)
        self.assertGreaterEqual(tc["E2"], 1)
        self.assertGreaterEqual(tc["E3"], 1)
        self.assertGreaterEqual(tc["E0"], 1)

        md = render_report_markdown(report)
        self.assertIn("RN-P01", md)
        self.assertIn("GS3", md)

        tsv = render_report_tsv(report)
        self.assertEqual(len(tsv.strip().splitlines()), 7)  # header + 6 genes

    def test_welch_t_test_detects_gs3_effect(self) -> None:
        detail = self.store.get_gene_detail("GS3", subpop="All")
        self.assertIsNotNone(detail)
        gl_groups = {g["allele_id"]: g for g in detail["trait_distributions"]["GL"]["groups"]}
        gs3_a = gl_groups["GS3-A"]
        self.assertIsNotNone(gs3_a["vs_ref_welch"])
        self.assertGreater(gs3_a["vs_ref_welch"]["diff"], 0.8)
        self.assertLess(gs3_a["vs_ref_welch"]["p_value"], 1e-4)

    def test_welch_t_test_identical_groups(self) -> None:
        res = welch_t_test([10.0, 11.0, 12.0], [10.0, 11.0, 12.0])
        self.assertIsNotNone(res)
        self.assertAlmostEqual(res["p_value"], 1.0, places=6)

    def test_custom_parent_report(self) -> None:
        rep = build_custom_parent_report(
            self.store,
            sample_id="TEST-CUSTOM",
            name="测试自定义亲本",
            subpopulation="Indica",
            site_calls={"GS3_CV_16733441": {"gt": "1/1", "dp": 30, "gq": 95}},
        )
        qmap = {q["gene_id"]: q for q in rep["qtns"]}
        self.assertEqual(qmap["GS3"]["evidence_tier"], "E1")
        self.assertEqual(qmap["GS3"]["allele_id"], "GS3-A")
        self.assertEqual(qmap["GW5"]["evidence_tier"], "E0")


class TestHTTPServerAPI(unittest.TestCase):
    def setUp(self) -> None:
        self.tmpdir = tempfile.TemporaryDirectory(dir=APP_ROOT)
        self.data_dir = Path(self.tmpdir.name)
        generate_mock_dataset(self.data_dir)
        self.store = DatasetStore(self.data_dir)

    def tearDown(self) -> None:
        self.tmpdir.cleanup()

    def _get_json(self, path: str) -> dict:
        status, ctype, body, _ = dispatch_request(self.store, "GET", path)
        self.assertEqual(status, 200)
        self.assertIn("application/json", ctype)
        return json.loads(body.decode("utf-8"))

    def test_api_endpoints(self) -> None:
        health = self._get_json("/api/health")
        self.assertEqual(health["status"], "ok")

        summary = self._get_json("/api/summary")
        self.assertTrue(summary["manifest"]["is_synthetic"])

        genes = self._get_json("/api/genes")
        self.assertEqual(len(genes["genes"]), 6)

        gs3 = self._get_json("/api/genes/GS3?subpop=Indica")
        self.assertEqual(gs3["filter_subpop"], "Indica")
        self.assertIn("GL", gs3["trait_distributions"])

        rep = self._get_json("/api/report/RN-P01")
        self.assertEqual(rep["sample"]["sample_id"], "RN-P01")

        # Export Markdown & TSV endpoints
        status, ctype, body, headers = dispatch_request(self.store, "GET", "/api/export/RN-P01?format=md")
        self.assertEqual(status, 200)
        self.assertIn("text/markdown", ctype)
        self.assertIn("attachment", headers["Content-Disposition"])
        self.assertIn("# RiceNova 亲本 QTN 分级证据报告", body.decode("utf-8"))

        status, _, tsv_body, _ = dispatch_request(self.store, "GET", "/api/export/RN-P01?format=tsv")
        self.assertEqual(status, 200)
        self.assertEqual(len(tsv_body.decode("utf-8").strip().splitlines()), 7)

        # Static index.html serving
        status, ctype, html_body, _ = dispatch_request(self.store, "GET", "/")
        self.assertEqual(status, 200)
        self.assertIn("text/html", ctype)
        self.assertIn("RiceNova", html_body.decode("utf-8"))

        # POST custom parent report
        payload = json.dumps(
            {
                "sample_id": "API-CUSTOM",
                "name": "API自定义亲本",
                "subpopulation": "Japonica",
                "site_calls": {"SD1_PAV_38383150": {"gt": "1/1", "dp": 20, "gq": 88}},
            }
        ).encode("utf-8")
        status, _, body, _ = dispatch_request(
            self.store, "POST", "/api/report/custom", raw_body=payload
        )
        self.assertEqual(status, 200)
        custom_rep = json.loads(body.decode("utf-8"))
        qmap = {q["gene_id"]: q for q in custom_rep["qtns"]}
        self.assertEqual(qmap["SD1"]["evidence_tier"], "E1")
        self.assertEqual(qmap["SD1"]["allele_id"], "SD1-Del383")

    def test_panel_chat_intents(self) -> None:
        cases = [
            ("GS3 在籼稻中的粒长效应如何？", "query_gene_allele", "gene_chart"),
            ("分析亲本 明恢模拟1号 的 QTN 报告", "inspect_parent_qtn", "parent_report"),
            ("对比 明恢模拟1号 和 珍汕模拟97B 的互补位点", "compare_parents", "parent_compare"),
            ("筛选携带 GS3-A 且 E1/E2 证据的籼稻材料", "screen_accessions", "accession_screen"),
        ]
        for query, exp_intent, exp_card in cases:
            payload = json.dumps({"query": query, "mode": "local"}).encode("utf-8")
            status, _, body, _ = dispatch_request(self.store, "POST", "/api/chat", raw_body=payload)
            self.assertEqual(status, 200)
            resp = json.loads(body.decode("utf-8"))
            self.assertEqual(resp["intent"]["intent"], exp_intent)
            self.assertEqual(resp["card"]["type"], exp_card)
            self.assertTrue(len(resp["reply"]) > 10)


class TestEvidenceBoundaries(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.gene = build_gene_definitions()[0]
        cls.cv = cls.gene["tiers"]["causal_variant"]["site_id"]
        cls.tag = cls.gene["tiers"]["locus_site"]["site_id"]
        cls.sites = [s["site_id"] for s in cls.gene["tiers"]["haplotype"]["sites"]]

    def call(self, gt="1/1", dp=8, gq=20):
        return {"gt": gt, "dp": dp, "gq": gq}

    def test_qc_boundaries_and_trace_priority(self):
        calls = {self.cv: self.call("0/0"), self.tag: self.call(), **{s: self.call() for s in self.sites}}
        result = classify_sample_gene(self.gene, calls)
        self.assertEqual(result["allele_id"], "GS3-C")
        trace = result["tier_trace"]
        self.assertEqual(list(trace), ["E1", "E2", "E3"])
        self.assertEqual([t["usage"] for t in trace.values()], ["selected", "not_used", "not_used"])
        self.assertEqual(len(trace["E3"]["site_qc"]), 3)
        self.assertTrue(trace["E1"]["qc"]["passed"])
        self.assertTrue(all(q["passed"] for q in trace["E3"]["site_qc"].values()))
        for key, minimum in [("dp", 8), ("gq", 20)]:
            with self.subTest(key=key):
                calls[self.cv] = self.call("0/0", **{key: minimum-1})
                result = classify_sample_gene(self.gene, calls)
                self.assertEqual(result["evidence_tier"], "E2")
                self.assertIn("low_"+key, result["tier_trace"]["E1"]["reason"])
                self.assertEqual(result["allele_id"], "GS3-A")
                self.assertEqual(result["genotype_evidence"], "G_chip")

    def test_missing_bad_or_unmapped_call_stays_unknown(self):
        bad = [self.call(g) for g in ("./.", "0/.", ".|.", "1", "0/2", "", None, "NA", "0//0", "0/0/0")]
        bad += [None, {}, self.call("0/0", 7), self.call("0|0", gq=19), self.call("0/0", dp=None),
                self.call("0/0", dp="20"), self.call("0/0", gq=float("nan")), self.call("0/0", dp=True)]
        for call in bad:
            with self.subTest(call=call):
                r = classify_sample_gene(self.gene, {self.cv:call, self.tag:call})
                self.assertEqual((r["evidence_tier"], r["genotype_evidence"], r["allele_id"]),
                                 ("E0", "unknown", "unknown"))
                self.assertFalse(r["allele_info"]["is_reference"])

    def test_haplotype_requires_every_component_and_resolved_phase(self):
        calls = {s: self.call("0|1") for s in self.sites}
        phased = classify_sample_gene(self.gene, calls)
        self.assertEqual(phased["evidence_tier"], "E3")
        self.assertEqual(phased["allele_id"], "GS3-Het")
        for key in self.sites:
            with self.subTest(key=key):
                partial = {s: c for s, c in calls.items() if s != key}
                for value in (None, self.call("0|1", gq=19), self.call("0/1")):
                    partial[key] = value
                    self.assertEqual(classify_sample_gene(self.gene, partial)["evidence_tier"], "E0")
        calls = {s:self.call("0/0") for s in self.sites}
        self.assertEqual(classify_sample_gene(self.gene, calls)["evidence_tier"], "E3")
        calls[self.sites[0]] = self.call("1/1")
        self.assertEqual(classify_sample_gene(self.gene, calls)["evidence_tier"], "E0")

    def test_promoter_coordinates_are_strand_aware(self):
        for symbol in ("GS3", "Ghd7"):
            gene = next(g for g in build_gene_definitions() if g["gene_id"] == symbol)
            sites = gene["tiers"]["haplotype"]["sites"]
            calls = {site["site_id"]: self.call() for site in sites}
            promoter = next(s for s in sites if "Promoter" in s["region"])
            reverse = gene["strand"] == "-"
            for distance, tier in ((2000, "E3"), (2001, "E0"), (0, "E0")):
                promoter["pos"] = gene["gene_end"]+distance if reverse else gene["gene_start"]-distance
                self.assertEqual(classify_sample_gene(gene, calls)["evidence_tier"], tier)

    def test_size_boundaries(self):
        self.assertEqual(classify_variant_size("C", "A"), "SNP")
        for length in [1, 49, 50, 521]:
            for ref, alt in [("A", "A"+"T"*length), ("A"+"T"*length, "A")]:
                expected = "Short InDel" if length < 50 else "PAV"
                self.assertTrue(classify_variant_size(ref, alt).startswith(expected))


class TestStatisticsAndReports(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.store = DatasetStore(DEFAULT_DATA_DIR)

    def test_unequal_variances_against_independent_t_density_integral(self):
        result = welch_t_test([1,2,3,4,5], [2,4,6,8,10])
        self.assertAlmostEqual(result["diff"], -3)
        self.assertAlmostEqual(result["df"], 100/17, places=12)
        self.assertAlmostEqual(result["t"], -1.8973665961010275, places=12)
        # Two-sided tail from direct Simpson integration of the Student density.
        self.assertAlmostEqual(result["p_value"], .1075311949306278, places=12)
        self.assertAlmostEqual(welch_t_test([1,2,3], [4,5,6])["p_value"], .0213116411287567, places=12)
        self.assertIsNone(welch_t_test([2], [1,2]))
        self.assertIsNone(welch_t_test([1,1], [2,2]))

    def test_verify_only_generator_matches_every_frozen_file(self):
        with tempfile.TemporaryDirectory(dir=APP_ROOT) as temp:
            dest = Path(temp)
            generate_mock_dataset(dest)
            expected = {f.name:f.read_bytes() for f in DEFAULT_DATA_DIR.iterdir() if f.is_file()}
            self.assertEqual({f.name:f.read_bytes() for f in dest.iterdir()},expected)
            before = [p.stat().st_mtime_ns for p in sorted(dest.iterdir())]
            generate_mock_dataset(dest)
            self.assertEqual(before, [p.stat().st_mtime_ns for p in sorted(dest.iterdir())])
            (dest/"genes.json").write_text("[]")
            with self.assertRaises(ValueError):
                generate_mock_dataset(dest)
            self.assertEqual((dest/"genes.json").read_text(), "[]")

    def test_all_axes_and_unknown_bucket(self):
        for gene in self.store.genes:
            for pop in ("All", "Indica", "Japonica", "Aus"):
                d = self.store.get_gene_detail(gene["gene_id"], pop)
                n = d["total_accessions"]
                self.assertTrue(d["is_synthetic"])
                self.assertEqual(sum(d["tier_counts"].values()), n)
                self.assertAlmostEqual(sum(a["frequency"] for a in d["allele_summaries"]), 1)
                for dist in d["trait_distributions"].values():
                    self.assertEqual(sum(len(g["points"]) for g in dist["groups"]), n)
                    for group in dist["groups"]:
                        if group["allele_id"] == "unknown":
                            self.assertIsNone(group["vs_ref_welch"])
                            self.assertTrue(all(p["evidence_tier"]=="E0" for p in group["points"]))

    def test_direction_is_not_value(self):
        for g in self.store.genes:
            for a in g["alleles"]:
                for e in a["trait_effects"]:
                    self.assertIn(e["trait_direction"], {"increase","decrease","neutral"})
                    self.assertIn(e["breeding_value"], {"favourable","unfavourable","neutral","context_dependent"})
        r = build_custom_parent_report(self.store, "RN-P01", "同名", "Aus",
              {"SD1_PAV_38383150":{"gt":"1/1","dp":8,"gq":20}})
        sd1 = next(q for q in r["qtns"] if q["gene_id"] == "SD1")
        self.assertEqual((sd1["trait_direction"],sd1["breeding_value"]), ("decrease","favourable"))
        self.assertEqual(r["phenotypes"], {})
        self.assertTrue(r["is_custom_input"])
        self.assertTrue(r["is_synthetic"])

    def test_markdown_escapes_phased_call(self):
        r = build_custom_parent_report(self.store,"A","B | C","Aus",
             {"GS3_CV_16733441":{"gt":"0|1","dp":9,"gq":21}})
        md = render_report_markdown(r)
        self.assertIn(r"0\|1",md)
        lines = [line for line in md.splitlines() if line.startswith("|")]
        self.assertEqual(len(lines),8)
        self.assertEqual({len(re.findall(r"(?<!\\)\|",line)) for line in lines},{10})
        self.assertIn("0|1",render_report_tsv(r))


class TestCuratedRelease(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.kb = get_kb()

    def test_inventory_and_language(self):
        s = self.kb.summary
        self.assertFalse(s["is_synthetic"])
        self.assertEqual((s["genes"], s["exact_sites"], s["haplotypes"], s["total_rows"], s["core_rows"]),
                         (158,830,111,941,511))
        self.assertEqual(s["by_variant_class"], {"SNP":789,"InDel":32,"PAV":9,"Haplotype":111})
        self.assertEqual(s["fasta_verified_match"],830)
        for text in (self.kb.files["txt"].decode(),
                     (APP_ROOT/"data"/"ricenova_qtg_qtn_core37_msu7_en.txt").read_text(encoding="utf-8")):
            self.assertNotRegex(text,r"[\u3400-\u9fff\uf900-\ufaff]")

    def test_every_site_and_definition(self):
        sites = [s for g in self.kb.genes.values() for s in g["sites"]]
        self.assertEqual(len({s["variant_id"] for s in sites}),830)
        abbreviated = 0
        for site in sites:
            self.assertEqual(site["pos"]-1,site["bed_start"])
            ref = site["ref"]
            if "..." in ref:
                abbreviated += 1
                length = int(re.search(r"(\d+)bp",ref)[1])
            else:
                length = len(ref)
            self.assertEqual(site["bed_end"]-site["bed_start"],length)
            self.assertEqual(site["ref_len"],length)
        self.assertEqual(abbreviated,7)
        haps = [h for g in self.kb.genes.values() for h in g["haplotypes"]]
        self.assertEqual(len(haps),111)
        self.assertEqual(sum(h["completeness"].startswith("Partial") for h in haps),26)
        for h in haps:
            self.assertEqual(len(h["positions"]),h["site_count"])
            self.assertEqual(len(h["hap_state"].split(",")),h["site_count"])

    def test_exact_gene_lookup_and_fallback(self):
        g = self.kb.gene_detail("DNR1")
        self.assertEqual(g,self.kb.gene_detail("loc_os01g08270"))
        s = g["sites"][0]
        self.assertEqual((s["variant_class"],s["bed_start"],s["bed_end"],s["ref_len"],s["alt_len"]),
                         ("PAV",4058449,4058970,521,1))
        self.assertEqual(g["core_rows"][0]["region_type"],"gene_interval")
        self.assertIsNone(self.kb.gene_detail("DNR"))
        self.assertEqual(self.kb.gene_detail("DEP1"),self.kb.gene_detail("qPE9-1"))
        self.assertEqual(self.kb.gene_detail("DEP1")["sites"][0]["ref_len"],637)
        self.assertEqual(self.kb.gene_detail("GS3")["id_system"],"RAP-DB")
        self.assertEqual(self.kb.gene_detail("Os03g0407400")["qtg"],"GS3")
        self.assertEqual(self.kb.gene_detail("xa13"),self.kb.gene_detail("OsSWEET11"))
        self.assertEqual(len(self.kb.gene_detail("DTH7")["haplotypes"]),5)

    def test_text_filters_and_pagination(self):
        self.assertEqual(self.kb.search("LOC_Os01g08270","pav")["total"],1)
        self.assertEqual(self.kb.search("DTH7","haplotype")["total"],5)
        self.assertEqual(self.kb.search("DNR1","SNP")["total"],0)
        self.assertGreater(self.kb.search("Grain width","InDel")["total"],0)
        self.assertEqual(self.kb.search("","All",3,2)["results"],self.kb.entries[2:5])
        self.assertEqual(self.kb.search("","PAV")["total"],9)
        self.assertEqual(self.kb.search("OsHAM2")["total"],0)
        self.assertTrue(self.kb.search("OsHAM2")["core_rows"])


class TestRouterV2(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.store = DatasetStore(DEFAULT_DATA_DIR)

    def request(self, path, payload=None, status=200):
        raw = b"" if payload is None else json.dumps(payload).encode()
        code, mime, body, headers = dispatch_request(self.store, "GET" if payload is None else "POST", path, raw)
        self.assertEqual(code, status, body[:300])
        return mime, body, headers

    def data(self, path, payload=None, status=200):
        mime, body, _ = self.request(path,payload,status)
        self.assertIn("application/json",mime)
        return json.loads(body)

    def test_static_assets_and_accession_filter(self):
        for route in ("/", "/index.html", "/styles.css", "/app.js", "/charts.js"):
            mime, data, _ = self.request(route)
            self.assertEqual(data, (APP_ROOT/"web"/(route[1:] or "index.html")).read_bytes())
            self.assertIn("utf-8",mime)
        self.assertEqual(self.data("/api/accessions")["total"],120)
        self.assertEqual(self.data("/api/accessions?parents_only=true")["total"],8)
        self.assertEqual(self.data("/api/accessions?q=rn-p01")["total"],1)

    def test_editorial_svg_assets(self):
        assets = APP_ROOT / "web" / "assets"
        expected = {"logo.svg", "hero-rice-genome.svg", "evidence-architecture.svg", "empty-bam.svg"}
        self.assertEqual({p.name for p in assets.glob("*.svg")}, expected)
        for name in sorted(expected):
            with self.subTest(asset=name):
                path = assets / name
                root = ET.parse(path).getroot()
                self.assertEqual(root.tag, "{http://www.w3.org/2000/svg}svg")
                self.assertIn("viewBox", root.attrib)
                mime, data, _ = self.request("/assets/" + name)
                self.assertEqual(mime, "image/svg+xml; charset=utf-8")
                self.assertEqual(data, path.read_bytes())

    def test_asset_allowlist_and_symlinks(self):
        with tempfile.TemporaryDirectory() as tmp:
            web = Path(tmp) / "web"
            assets = web / "assets"
            assets.mkdir(parents=True)
            outside = Path(tmp) / "private.svg"
            outside.write_text("private")
            (assets / "extra.svg").write_text("unlisted")
            (assets / "logo.svg").symlink_to(outside)
            for path in ("/assets/extra.svg", "/assets/logo.svg", "/assets/logo.svg.exe",
                         "/assets/../styles.css", "/assets/%2e%2e%2f%2e%2e%2fprivate.svg",
                         "/assets/nested/logo.svg", "/assets/..%5Cprivate.svg", "/assets/"):
                with self.subTest(path=path):
                    self.assertEqual(dispatch_request(self.store, "GET", path, web_root=web)[0], 404)
            (assets / "empty-bam.svg").write_text("untrusted")
            link_root = Path(tmp) / "linked"
            link_root.mkdir()
            (link_root / "assets").symlink_to(assets, target_is_directory=True)
            self.assertEqual(dispatch_request(self.store, "GET", "/assets/empty-bam.svg",
                                              web_root=link_root)[0], 404)

    def test_kb_endpoints_and_byte_exact_downloads(self):
        self.assertEqual(self.data("/api/kb/summary"), get_kb().summary)
        result = self.data("/api/kb/search?q=DTH7&vclass=Haplotype&limit=2")
        self.assertEqual((result["total"],len(result["results"])),(5,2))
        g = self.data("/api/kb/gene/DNR1")
        self.assertFalse(g["is_synthetic"])
        self.assertEqual(g, self.data("/api/kb/gene/LOC_Os01g08270"))
        self.assertEqual(g["sites"][0]["bed_span"],521)
        self.assertEqual(self.data("/api/kb/gene/DEP1%2FqPE9-1")["qtg"],"DEP1/qPE9-1")
        for key, name in FILES.items():
            for item in (key,name):
                _, content, headers = self.request("/api/kb/download/"+item)
                self.assertIn(name,headers["Content-Disposition"])
                self.assertEqual(content,(APP_ROOT/"261209QTNs"/name).read_bytes())

    def test_chat_curated_single_and_multiple(self):
        for query, ids in [
            ("DNR1 的变异情况和 BED 坐标",["DNR1"]),
            ("查询 DEP1 的已知分型定义",["DEP1/qPE9-1"]),
            ("查询 DEP1 / GW2 / DTH7 的已知分型定义",["DEP1/qPE9-1","GW2","DTH7"]),
            ("LOC_Os01g08270",["DNR1"]),
            ("GS3 的已知 MSU7 变异",["GS3"]),
        ]:
            with self.subTest(query=query):
                r = self.data("/api/chat",{"query":query})
                self.assertEqual(r["intent"]["intent"],"query_curated_kb")
                self.assertEqual(r["card"]["type"],"curated_kb")
                self.assertFalse(r["is_synthetic"])
                self.assertEqual([g["qtg"] for g in r["card"]["data"]["genes"]],ids)
                self.assertIn(r["reply"].count("。"),(2,3))
                if ids==["DNR1"]:
                    for value in ("4058449","4058970","521","PAV"):
                        self.assertIn(value,r["reply"])
                if "DTH7" in ids:
                    self.assertEqual(len(r["fact_pack"]["genes"][-1]["haplotypes"]),5)

    def test_full_screen_is_and_filter(self):
        result = self.data("/api/chat",{"query":"筛选同时携带 GS3-A 和 GW5-Del1212 的籼稻材料，最低 E2"})
        expected = {a["sample_id"] for a in self.store.accessions if a["subpopulation"]=="Indica"
                    and all(self.store.typing_matrix[a["sample_id"]][g]["allele_id"]==allele
                            and self.store.typing_matrix[a["sample_id"]][g]["evidence_tier"] in ("E1","E2")
                            for g,allele in [("GS3","GS3-A"),("GW5","GW5-Del1212")])}
        matches = result["card"]["data"]["matches"]
        self.assertTrue(expected)
        self.assertEqual(expected,{m["sample_id"] for m in matches})
        self.assertEqual(len(expected),result["fact_pack"]["matched_total"])
        self.assertTrue(all(len(m["calls"])==2 for m in matches))

    def test_parent_chat_export_and_comparison(self):
        r = self.data("/api/chat",{"query":"RN-P01 的亲本报告"})
        self.assertTrue(r["is_synthetic"])
        self.assertEqual(len(r["card"]["data"]["qtns"]),6)
        mime, md, headers = self.request(r["card"]["export_url"])
        self.assertIn("RN-P01",md.decode())
        r = self.data("/api/chat",{"query":"比较 RN-P02 和 RN-P01 的互补位点"})
        data = r["card"]["data"]
        self.assertEqual(data["parent_a"]["sample_id"],"RN-P02")
        self.assertEqual(len(data["rows"]),6)
        self.assertIn("SD1", data["unresolved_genes"])
        self.assertNotIn("SD1", data["complementary_genes"])

    def test_all_export_formats_both_inputs(self):
        payload = {"sample_id":"CUSTOM-2", "site_calls":{"GS3_CV_16733441":{"gt":"1|1","dp":8,"gq":20}}}
        for route, data in (("/api/export/RN-P01",None),("/api/report/custom",payload)):
            for fmt in ("md","tsv","json"):
                mime, body, headers = self.request(f"{route}?format={fmt}",data)
                self.assertIn("attachment",headers["Content-Disposition"])
                self.assertIn("CUSTOM-2" if data else "RN-P01",body.decode())
                if fmt=="tsv":
                    self.assertEqual(len(body.splitlines()),7)
                if fmt=="json":
                    self.assertTrue(json.loads(body)["is_synthetic"])
                    for q in json.loads(body)["qtns"]:
                        self.assertEqual(set(q["tier_trace"]),{"E1","E2","E3"})

    @patch("engine.chat_engine._request_json")
    def test_offline_and_local_qwen_select_only_grounded_text(self, send):
        body={"query":"DNR1 变异与 BED 坐标"}
        local=self.data("/api/chat",body)
        send.assert_not_called()
        config={"base_url":"http://127.0.0.1:1234","model":"qwen-demo"}
        send.return_value={"choices":[{"message":{"content":'{"selected_index":1}'}}]}
        self.assertTrue(self.data("/api/llm/ping",config)["ok"])
        picked=self.data("/api/chat",{**body,**config,"mode":"qwen"})
        req=send.call_args[0][0]
        self.assertEqual(req.full_url,config["base_url"]+"/v1/chat/completions")
        self.assertEqual(json.loads(req.data)["model"],config["model"])
        self.assertNotEqual(picked["reply"],local["reply"])
        self.assertEqual(picked["engine_used"],"qwen:qwen-demo")
        self.assertEqual(picked["fact_pack"],local["fact_pack"])
        send.return_value={"choices":[{"message":{"content":"invented coordinate 10000"}}]}
        self.assertEqual(self.data("/api/chat",{**body,"mode":"qwen"})["reply"],local["reply"])
        send.side_effect=TimeoutError("unavailable")
        fallback=self.data("/api/chat",{**body,"mode":"qwen"})
        self.assertEqual(fallback["engine_used"],"local_deterministic")
        self.assertTrue(fallback["warning"])
        self.assertFalse(self.data("/api/llm/ping",config)["ok"])

    @patch("engine.chat_engine._request_json")
    def test_network_is_loopback_only(self,send):
        for url in ("https://example.org/v1","file:///etc","http://user@localhost","http://localhost:1/other"):
            self.assertFalse(self.data("/api/llm/ping",{"base_url":url})["ok"])
        send.assert_not_called()

    def test_invalid_inputs_and_unknowns(self):
        for path in ("/api/kb/download/bad","/api/kb/gene/none","/api/genes/ZZZ","/api/report/NO",
                     "/api/export/NO","/%2e%2e/server.py","/api/kb/download/../manifest.json","/server.py"):
            self.assertIn("error",self.data(path,status=404))
        for path in ("/api/kb/search?limit=x","/api/kb/search?limit=-1","/api/kb/search?vclass=bad",
                     "/api/genes/GS3?subpop=invalid","/api/export/RN-P01?format=exe"):
            self.assertIn("error",self.data(path,status=400))
        for payload in ({"site_calls":[]},{"site_calls":{"a":[]}},["x"]):
            self.data("/api/report/custom",payload,400)
        for query in ("","未知对象","RN-P55 报告","筛选 DNR1 携带材料","查询不存在的 ABCXYZ99"):
            self.data("/api/chat",{"query":query},400)
        self.assertEqual(dispatch_request(self.store,"POST","/api/chat",b"{")[0],400)
        self.assertEqual(dispatch_request(self.store,"POST","/api/chat",b" "*300000)[0],413)
        self.assertEqual(dispatch_request(self.store,"DELETE","/api/health")[0],405)

    def _chrome(self):
        chrome = (shutil.which("chromium") or shutil.which("google-chrome") or
                  "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome")
        if not Path(chrome).is_file():
            self.skipTest("Optional headless browser unavailable")
        return chrome

    def test_browser_app_scripts_and_interactions(self):
        """Exercise both scripts with the real CSP and routes, in an isolated profile."""
        chrome = self._chrome()
        probe = r"""
(async () => {
  const one = s => document.querySelector(s);
  const wait = async predicate => {
    for (let i = 0; i < 120; i++) {
      if (predicate()) return;
      await new Promise(resolve => setTimeout(resolve, 25));
    }
    throw Error(String(predicate) + ' ' + one('#error').textContent);
  };
  await wait(() => one('#plot .point') && one('#stackResult .stack-bars'));
  for (const n of [0, 1]) {
    if (n) one('#examples').click();
    one('[data-demo="' + n + '"]').click();
    await wait(() => document.querySelectorAll('.answer-card').length === n+1);
  }
  one('.answer-card .pin').dispatchEvent(new MouseEvent('click', {bubbles:true}));
  await wait(() => one('.answer-card tr.selected'));
  one('.answer-card .point').dispatchEvent(new MouseEvent('click', {bubbles:true}));
  await wait(() => location.hash === '#reports' && one('.calls-table .trace'));
  one('#custom summary').click();
  one('#sampleCalls').click();
  one('#generate').click();
  await wait(() => one('#report h2').textContent.includes('CUSTOM-01'));
  const tiers = Array.from(document.querySelectorAll('#report .metrics strong'), x => x.textContent);
  if (tiers.join() !== '3,1,1,1') throw Error('Unexpected custom call tiers ' + tiers);
  one('[data-filter=E0]').click();
  if (document.querySelectorAll('.calls-table tbody tr').length !== 1) throw Error('E0 filter');
  one('#newChat').click();
  if (one('.exchange') || !one('#error').hidden) throw Error('Conversation reset');
  document.body.textContent = 'RiceNova browser PASS';
})().catch(error => document.body.textContent = String(error));
"""
        with tempfile.TemporaryDirectory() as tmp:
            web = Path(tmp) / "web"
            shutil.copytree(APP_ROOT / "web", web)
            with (web / "app.js").open("a", encoding="utf-8") as script:
                script.write("\n" + probe)

            class QuietHandler(make_handler(self.store, web, state_dir=Path(tmp) / "state")):
                def log_message(self, *args):
                    pass

            with ThreadingHTTPServer(("127.0.0.1", 0), QuietHandler) as server:
                thread = threading.Thread(target=server.serve_forever, daemon=True)
                thread.start()
                try:
                    proc = subprocess.run([chrome, "--headless", "--disable-gpu", "--no-first-run",
                                           "--disable-background-networking", "--user-data-dir="+tmp+"/profile",
                                           "--window-size=1366,900", "--virtual-time-budget=12000", "--dump-dom",
                                           f"http://127.0.0.1:{server.server_port}/"],
                                          check=True, capture_output=True, timeout=45)
                finally:
                    server.shutdown()
                    thread.join()
            output = proc.stdout.decode()
            self.assertIn("<body>RiceNova browser PASS</body>", output, output[-600:])

    def test_svg_geometry_for_every_locus_and_panel_slice(self):
        chrome = self._chrome()
        plots = [dist for g in self.store.genes for pop in ("All","Indica","Japonica","Aus")
                 for dist in self.store.get_gene_detail(g["gene_id"],pop)["trait_distributions"].values()]
        genes = list(get_kb().genes.values())
        source = (APP_ROOT/"web"/"charts.js").read_text(encoding="utf-8") + """
const example = JSON.parse(document.getElementById("data").textContent);
const plots = example.plots.map(d => RiceCharts.boxplot(d));
if (plots[0] !== RiceCharts.boxplot(example.plots[0])) throw Error('non-deterministic scatter');
const tracks = example.genes.map(g => RiceCharts.locus(g));
const band = RiceCharts.boxplot(example.plots[0],false,{sample_id:'RN-P01',value:9.9},5);
const tier = RiceCharts.tierBar({T1:92,T2:192,T3:265,T4:658},'T');
const depth = {body_mean_dp:1, flank_mean_dp:25, depth_ratio:0.04, gt:'1/1'};
const pav = RiceCharts.depthRatio({...depth, evidence_tier:'E1'});
const low = RiceCharts.depthRatio({...depth, evidence_tier:'E0'});
const stack = RiceCharts.stackBars([{called:0,carrier_count:0,e0_count:4,frequency:null}]);
document.body.textContent=JSON.stringify({plots,tracks,band,tier,pav,low,stack});
"""
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"geometry.html"
            data = html_lib.escape(json.dumps({"plots":plots,"genes":genes}))
            path.write_text('<meta charset="utf-8"><body><div id="data">'+data+'</div><script>'+source+'</script>')
            proc = subprocess.run([chrome,"--headless","--disable-gpu","--no-first-run",
                                   "--disable-background-networking","--user-data-dir="+tmp+"/profile",
                                   "--dump-dom",path.as_uri()],check=True,capture_output=True,timeout=45)
            charts = json.loads(html_lib.unescape(proc.stdout.decode().split("<body>")[1].split("</body>")[0]))
        self.assertIn('class="check-band"',charts["band"])
        self.assertIn('RN-P01 · 9.9',charts["band"])
        self.assertIn('CK: RN-P01 · 9.9 ±5%',charts["band"])
        self.assertIn('0.04× · 缺失', charts["pav"])
        self.assertIn('0.04× · 待复核', charts["low"])
        self.assertIn('0.15', charts["pav"])
        self.assertIn('0.70', charts["pav"])
        self.assertIn('0 / 0', charts["stack"])
        self.assertIn('—', charts["stack"])
        self.assertEqual(len(charts["plots"]),len(plots))
        self.assertEqual(len(charts["tracks"]),158)

        def svg(html):
            self.assertNotRegex(html, r"NaN|undefined|Infinity|--\d")
            return ET.fromstring(re.search(r"<svg.*?</svg>",html,re.S)[0])

        for key in ("pav", "low", "stack", "band"):
            svg(charts[key])
        slices = svg(charts["tier"]).findall("rect")
        self.assertEqual(len(slices), 4)
        for rect, count in zip(slices, (92, 192, 265, 658)):
            self.assertAlmostEqual(float(rect.get("width").rstrip("%")), count/1207*100)

        for plot, html in zip(plots, charts["plots"]):
            tree = svg(html)
            self.assertIn("rotate(-90)", html)
            self.assertIn("stroke-dasharray", html)
            self.assertTrue(tree.findall(".//linearGradient"))
            points = tree.findall(".//circle[@data-sample]")
            expected = [p for g in plot["groups"] for p in g["points"]]
            self.assertCountEqual([pt.get("data-sample") for pt in points],
                                  [p["sample_id"] for p in expected])
            self.assertEqual(sum(pt.get("fill")=="#fff" for pt in points),
                             sum(p["is_parent"] for p in expected))
            self.assertEqual(html.count("Δ "),sum(g["vs_ref_welch"] is not None for g in plot["groups"]))
            self.assertEqual(len(tree.findall(".//path[@class='diamond']")),
                             sum(g["stats"]["n"] > 0 for g in plot["groups"]))
        for g, html in zip(genes, charts["tracks"]):
            markers = svg(html).findall(".//g[@data-site]")
            self.assertEqual(len(markers),len(g["sites"]))
            if any(r["region_type"] == "gene_interval" for r in g["core_rows"]):
                self.assertIn("Promoter 2 kb", html)
            scale = None
            for site, marker in zip(g["sites"],markers):
                self.assertIn(f"[{site['bed_start']}, {site['bed_end']})", marker.get("data-tip"))
                span = marker.find("rect[@class='span']")
                bp_scale = float(span.get("width")) / site["ref_len"]
                self.assertGreater(bp_scale, 0)
                if scale is not None:
                    self.assertAlmostEqual(bp_scale, scale)
                scale = bp_scale



class TestV3(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.store = DatasetStore(DEFAULT_DATA_DIR)
        cls.v = get_v21()

    def api(self, path, payload=None, status=200):
        code, _, body, _ = dispatch_request(self.store, "GET" if payload is None else "POST", path,
                                             json.dumps(payload).encode())
        self.assertEqual(code, status, body[:240])
        return json.loads(body)

    def test_frozen_inputs(self):
        expected = {
            "261209QTNs/defined_haplotypes_msu7.tsv": "2aec63f9e6bf0abcb45e1792de6bf306357863c53b26b1596a205c881a91781e",
            "261209QTNs/defined_qtns_msu7_en.txt": "254d1fdf0ee64e7d73dbec90531c0b9e8f4cd5191f5ee5266492e981b168e142",
            "261209QTNs/manifest.json": "89b9a66e0b22756b104f5640cd60047f555284305f6bd2a97bcf1b5ebf36ec7b",
            "261209QTNs/REPORT_180_vs_RiceNavi.md": "e22564bfa6127d72dab0101a5605385b1158d7f203ef4f5cb8cbf6daaa5ce1df",
            "261209QTNs/defined_qtns_msu7.bed": "c60f6988365fb034a6bcf234341feadbccf2a14d2e682c6a794e0a61896a699a",
            "data/mock_private/accessions.json": "ae85192d4445b60766e00966ce4a11af43457749a9212fdff6bebb529fc388c2",
            "data/mock_private/phenotypes.tsv": "eddfb7894177ba01013b9bdf3666f33ef8be0f2ecf10ce1e34aa0af2bb25f0ff",
            "data/mock_private/genes.json": "68bb891066af0f2a01b79b18e0bbdde5d31da749239f03721948bbe5e306a5d7",
            "data/mock_private/genotypes.json": "1010765bf903568982aa51614b4f9a6c399960a39551f61751ec99acc8181bf1",
            "data/mock_private/dataset_manifest.json": "f2d7a7e402d37a10b104f9edbfbf458ee6e96a007408640c053204ff908cba88",
        }
        actual = {str(p.relative_to(APP_ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
                  for folder in ("261209QTNs","data/mock_private")
                  for p in (APP_ROOT/folder).rglob("*") if p.is_file()}
        self.assertEqual(expected, actual)

    def test_snapshot_and_multiline_records(self):
        for key, count in zip(("gene_index","qtn_prior_table","haplotype_effects","effect_sizes"),
                               (1207,4013,2137,2137)):
            filename = V21_FILES[key]
            info = self.v.manifest["files"][filename]
            data = (APP_ROOT/"data/v21_kb"/filename).read_bytes()
            self.assertEqual(hashlib.sha256(data).hexdigest(), info["sha256"])
            self.assertEqual(len(self.v.tables[key]),count)
            for url in (key,filename,"v21_"+key):
                self.assertEqual(dispatch_request(self.store,"GET","/api/kb/download/"+url)[2],data)
        raw = csv.DictReader(io.StringIO(self.v.files["qtn_prior_table"].decode("utf-8-sig"),newline=""),delimiter="\t")
        self.assertEqual(len(raw.fieldnames),17)
        self.assertEqual(sum(bool(re.search(r"[\r\n]",r["Function"])) for r in raw),3)
        self.assertFalse(any(re.search(r"[\r\n]",r["Function"]) for r in self.v.tables["qtn_prior_table"]))
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for key, name in V21_FILES.items():
                (folder/name).write_bytes(self.v.files[key])
            (folder/V21_FILES["gene_index"]).write_bytes(b"corrupted")
            with self.assertRaisesRegex(ValueError,"checksum"):
                V21KB(folder)

    def test_coverage_filters_and_routes(self):
        h = self.api("/api/health")
        tiers = {"T1":92,"T2":192,"T3":265,"T4":658}
        self.assertEqual((h["storage"],h["v21_genes"],h["v21_tiers"]),("flat_files",1207,tiers))
        self.assertEqual(self.api("/api/v21/summary")["by_evidence_tier"], tiers)
        for t,n in tiers.items():
            self.assertEqual(self.api("/api/v21/search?evidence_tier="+t)["total"],n)
        genes = self.api("/api/v21/search?has_bam_bed=exact_bed_only&limit=200")["results"]
        self.assertEqual(len(genes),158)
        self.assertEqual(sum(g["site_count"] for g in genes),830)
        for g in genes:
            self.assertIn(g["curated_ids"][0],{g["gene_id"],g["msu_id"],*g["rap_id"].split(";")})
        for kind in ("SNP","InDel","PAV","Haplotype"):
            matches = self.api("/api/v21/search?vclass="+kind)["results"]
            self.assertTrue(matches)
            self.assertTrue(all(kind in g["variant_classes"] for g in matches))
        d = self.api("/api/v21/gene/DNR1")
        self.assertEqual(d,self.api("/api/v21/gene/Os01g0178000"))
        self.assertEqual(d["curated"]["sites"][0]["bed_span"],521)
        self.assertEqual(self.api("/api/v21/gene/OsNPF6.1")["evidence_tier"],"T1")
        for query in ("10.1038/s41467-019-13187-1","Nitrate%20transport%20activity","LOC_Os01g01360"):
            self.assertIn("OsNPF6.1",[x["qtg"] for x in self.api("/api/v21/search?q="+query)["results"]])
        self.api("/api/v21/gene/no_such_gene",status=404)
        self.api("/api/v21/search?evidence_tier=E1",status=400)
        chat = self.api("/api/chat",{"query":"查一下 OsNPF6.1 或 DNR1 的 V2.1 证据与 BED 坐标"})
        self.assertEqual([(g["evidence_tier"],g["site_count"]) for g in chat["fact_pack"]["genes"]],
                         [("T1",0),("T2",1)])

    def test_literature_summary_and_ambiguous_symbols(self):
        chat = self.api("/api/chat", {"query":"V2.1 收录多少个基因？"})
        self.assertEqual(chat["fact_pack"]["genes"],1207)
        self.assertEqual(chat["fact_pack"]["tiers"]["T4"],658)
        self.assertEqual(self.api("/api/v21/search?q=Pia")["total"],2)
        self.api("/api/v21/gene/Pia",status=404)
        obs = self.api("/api/breeder/parse-table", {
            "text":"编号,性状,基因,染色体,基因型,表型\n001,抗性,Pia,Chr11,0/0,NA"})
        row = obs["rows"][0]
        self.assertIsNone(row["literature"])
        self.assertIsNone(row["exact_bed"])
        self.assertEqual((row["genotype"],row["evidence_tier"]),("0/0","E0"))

    def test_check_variety_values_are_independent_of_subpopulation(self):
        parents = self.api("/api/accessions?parents_only=true")["accessions"]
        self.assertEqual(len(parents),8)
        for parent in parents:
            sid = parent["sample_id"]
            self.assertEqual(parent["phenotypes"],self.store.phenotypes[sid])
        self.assertEqual(next(p for p in parents if p["sample_id"]=="RN-P03")["phenotypes"]["GL"],7.25)

    def test_import(self):
        for sep,header in [("\t","表现型"),(",","表型")]:
            rows = [["编号","性状","基因","染色体","基因型",header,"位点","试验编号"],
                    ["001","产量","DNR1","Chr1","./.","NA","4058450","A"],
                    ["002","粒长","GS3","Chr3","NA","9.5","","B"]]
            body = {"text":"\n".join(sep.join(r) for r in rows)}
            result = self.api("/api/breeder/parse-table",body)
            self.assertEqual(result["summary"]["unknown_genotypes"],2)
            for r in result["rows"]:
                self.assertEqual((r["status"],r["evidence_tier"]),("unknown","E0"))
                self.assertTrue(r["literature"]["source_doi"])
                self.assertTrue(r["exact_bed"]["site_count"])
            self.assertEqual([r["genotype"] for r in result["rows"]],["./.","NA"])
            self.assertNotIn("0/0",result["standardized_tsv"])
            self.assertIn("001",result["standardized_tsv"])
            self.assertEqual(dispatch_request(self.store,"POST","/api/breeder/parse-table?format=tsv",
                             json.dumps(body).encode())[2].decode(),result["standardized_tsv"])
        self.api("/api/breeder/parse-table",{"text":"no tabs"},400)

    def test_joint_complete_denominator(self):
        path = "/api/breeder/stack"
        body = {"targets":[{"gene":"GS3","allele":"GS3-A"},{"gene":"GW5","allele":"GW5-Del1212"}]}
        all_rows = self.api(path,body)
        self.assertEqual((len(all_rows["carriers"]),len(all_rows["unresolved"])),(12,9))
        self.assertEqual([g["called"] for g in all_rows["per_gene"]],[115,116])
        chosen = [all_rows[k][0]["sample_id"] for k in ("carriers","unresolved")]
        for ids in (chosen,"\n".join(chosen+chosen+["unmatched"])):
            data = self.api(path,dict(body,sample_ids=ids))
            self.assertEqual(data["sample_count"],2)
            self.assertEqual([s["sample_id"] for s in data["carriers"]],chosen[:1])
            self.assertEqual(data["joint"]["frequency"],1)
            self.assertEqual(data["joint"]["e0_count"],1)
            self.assertEqual(sum(s["called"] for s in data["joint"]["subpopulations"]),1)
        self.assertEqual(data["unmatched_ids"],["unmatched"])
        self.assertIsNone(self.api(path,dict(body,sample_ids=[]))["joint"]["frequency"])
        self.api(path,{"targets":[]},400)


class TestBamChecks(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.store = BamCheckStore(self.root)
        self.panel = DatasetStore(DEFAULT_DATA_DIR)

    def check(self, *rows, sample_id="BAM-01", name="测试亲本"):
        path = self.root / "calls.tsv"
        cols = "chrom pos_1based gt dp gq body_dp flank_dp mapq20_body_dp softclip_frac ref alt".split()
        with path.open("w", encoding="utf-8", newline="") as f:
            out = csv.writer(f, delimiter="\t")
            out.writerow(cols)
            for row in rows:
                out.writerow([*row, *([""] * (len(cols) - len(row)))])
        return run_bam_check(from_calls_tsv=path, sample_id=sample_id, name=name)

    def test_short_boundaries_shared_coordinate_and_absence(self):
        for kind in ("SNP", "InDel"):
            site = next(r for r in get_kb().entries if r["variant_class"] == kind and
                        (kind == "SNP" or r["delta_bp"] != 0))
            for gt, dp, gq, expected in [("0/0", 7, 20, "low_dp"), ("0|0", 8, 19, "low_gq"),
                                         ("./.", 15, 99, "missing_gt"), ("1/1", 8, ".", "low_gq"),
                                         ("0|0", 8, 20, ""), ("0/1", 8, 20, ""), ("1/1", 8, 20, "")]:
                report = self.check((site["chrom"], site["pos"], gt, dp, gq))
                row = next(r for r in report["qtns"] if r["variant_id"] == site["variant_id"])
                self.assertEqual(row["reason"], expected)
                self.assertEqual(row["gt"], None if expected else gt)
                self.assertEqual(row["evidence_tier"], "E0" if expected else "E1")
                self.assertEqual(row["genotype_evidence"], "unknown" if expected else "G_direct")
        self.assertEqual(self.check()["qtns"][0]["reason"], "site_absent")
        for alt, count in [("", 0), ("A", 1), ("G", 0)]:
            report = self.check(("Chr1", 5778808, "1/1", 20, 40, "", "", "", "", "T", alt))
            self.assertEqual(report["summary"]["alt_count"], count)

    def test_pav_depth_boundaries_and_insertion_review(self):
        for body, flank, expected in [(0,20,"1/1"),(3,20,"1/1"),(6,20,"0/1"),(13,20,"0/1"),
                                      (14,20,"0/0"),(8,8,"0/0"),(6,8,None),(0,7,None),
                                      (4,20,None),(13.5,20,None),(None,20,None)]:
            report = self.check(("Chr1",4058450,"","","",body,flank,1))
            r = next(r for r in report["qtns"] if r["gene_id"]=="DNR1")
            self.assertEqual(r["gt"],expected)
            self.assertEqual(r["depth_ratio"],body/flank if body is not None else None)
            self.assertEqual(r["evidence_tier"],"E1" if expected else "E0")
            if flank < 8:
                self.assertEqual(r["reason"], "low_flank_dp")
        for gt, dp, reason in [("0/0",7,"low_dp"),("./.",30,"missing_gt"),("1/1",20,"discordant_pav")]:
            report = self.check(("Chr1",4058450,gt,dp,20,20,20,10))
            r = next(r for r in report["qtns"] if r["gene_id"]=="DNR1")
            self.assertEqual((r["gt"],r["reason"]),(None,reason))
        r = next(r for r in self.check(("Chr3",2809830,"1/1",20,50,"","","",.24))["qtns"]
                 if r["pos"]==2809830)
        self.assertEqual((r["gt"],r["anchor_dp"],r["softclip_frac"],r["reason"]),
                         (None,20,.24,"softclip_candidate"))

    def test_haplotypes_require_both_exact_strands(self):
        for a,b,expected in [("0/0","0/0","E3"),("1/1","0/1","E3"),("1|0","0|1","E3"),
                             ("0/1","1/0","E0"),("0/0","./.","E0"),("1/1",None,"E0")]:
            calls = [("Chr1",5779181,a,8,20)]
            if b:
                calls.append(("Chr1",5780335,b,8,20))
            report = self.check(*calls)
            h = next(r for r in report["qtns"] if r["variant_id"]=="HAP_GNP2/OsGSK1_1")
            self.assertEqual(h["evidence_tier"],expected)
            self.assertEqual(h["genotype_evidence"],"G_projected" if expected=="E3" else "unknown")
            self.assertEqual(sum(g["count"] for g in report["genes"]),856)
            self.assertEqual(sum(report["summary"]["tier_counts"].values()),856)
            self.assertEqual(report["summary"]["haplotype_definitions"],111)
        report = self.check(("Chr1",5779181,"0/0",7,20),("Chr1",5780335,"0/0",20,30))
        self.assertEqual(report["summary"]["tier_counts"]["E3"],0)

    def test_deletion_requires_simple_anchor_and_filtered_flanks(self):
        from engine.bam_reader import _pav
        from engine.bam_check import _is_depth_deletion
        site = get_kb().gene_detail("DNR1")["sites"][0]
        self.assertTrue(_is_depth_deletion(site))
        self.assertFalse(_is_depth_deletion(dict(site, alt="GA", alt_len=2)))
        with patch("engine.bam_reader._depth",return_value=20) as depth:
            _pav(self.root/"toy.bam",site,20,{"Chr1":(5000000,)},self.root)
            self.assertEqual([c.args[3]-c.args[2] for c in depth.call_args_list],[520,500,500])
            self.assertTrue(all(c.args[4]>=20 for c in depth.call_args_list))

    def test_invalid_input_and_bam_preflight(self):
        row = ("Chr1",769280,"0/0",20,30)
        for rows in [(row,row), (("1",769280,"0/0",20,30),), (("Chr1",769280,"0/0","NaN",30),)]:
            with self.assertRaises(ValueError):
                self.check(*rows)
        with self.assertRaisesRegex(ValueError, "samtools"):
            with patch("engine.bam_reader.shutil.which",return_value=None):
                run_bam_check(sample_id="a",bam=self.root/"a.bam",reference=self.root/"a.fa")
        with patch("engine.bam_reader.shutil.which",return_value="/bin/tool"):
            bam,ref = self.root/"a.bam",self.root/"a.fa"
            bam.touch()
            ref.touch()
            with self.assertRaisesRegex(ValueError, "index"):
                run_bam_check(sample_id="a",bam=bam,reference=ref)
            bam.with_suffix(".bai").touch()
            with self.assertRaisesRegex(ValueError, "faidx"):
                run_bam_check(sample_id="a",bam=bam,reference=ref)
            (self.root/"a.fa.fai").write_text("1\t20\t5\t20\t21\n")
            with patch("engine.bam_reader._run", return_value="@SQ\tSN:1\tLN:20"):
                with self.assertRaisesRegex(ValueError, "Chr1"):
                    run_bam_check(sample_id="a",bam=bam,reference=ref)

    @unittest.skipUnless(shutil.which("samtools") and shutil.which("bcftools"), "BAM tools unavailable")
    def test_indexed_bam_and_explicit_reference(self):
        from engine.bam_reader import read_bam
        import random
        rng = random.Random(45)
        seq = "".join(rng.choice("ACGT") for _ in range(2400))
        ref, bam = self.root/"ref.fa", self.root/"reads.bam"
        ref.write_text("".join(f">Chr{i}\n{seq}\n" for i in range(1,13)))
        lines = ["@HD\tVN:1.6\tSO:coordinate"]+[f"@SQ\tSN:Chr{i}\tLN:2400" for i in range(1,13)]
        alt = "A" if seq[99] != "A" else "T"
        for start,cigar,read in [(40,"120M",seq[39:99]+alt+seq[100:159]),
                                 (240,"61M3D59M",seq[239:300]+seq[303:362]),
                                 (450,"120M",seq[449:569]), (850,"120M",seq[849:969]),
                                 (1000,"100M20S",seq[999:1099]+"A"*20)]:
            for n in range(20):
                lines.append(f"r{start}_{n}\t0\tChr1\t{start}\t60\t{cigar}\t*\t0\t0\t{read}\t"+"I"*len(read))
        subprocess.run(["samtools","faidx",ref],check=True)
        subprocess.run(["samtools","view","-b","-o",bam,"-"],input="\n".join(lines)+"\n",text=True,check=True)
        subprocess.run(["samtools","index",bam],check=True)

        def site(pos, size, alt, kind):
            return dict(chrom="Chr1",pos=pos,ref=seq[pos-1:pos-1+size],alt=alt,ref_len=size,
                        alt_len=len(alt),bed_start=pos-1,bed_end=pos-1+size,variant_class=kind)
        targets = [site(100,1,alt,"SNP"),site(300,4,seq[299],"InDel"),site(500,1,".","SNP"),
                   site(500,4,seq[499],"InDel"),site(600,1,".","SNP"),site(900,61,seq[899],"PAV"),
                   site(1050,1,seq[1049]+"A"*55,"PAV")]
        calls = read_bam(bam,ref,targets,20)
        for pos in (100,300):
            self.assertEqual(calls["Chr1",pos]["gt"],"1/1")
        for t in targets[2:4]:
            r = calls["Chr1",500,t["ref"],t["alt"]]
            self.assertEqual(r["gt"],"0/0")
            self.assertGreaterEqual(r["gq"],20)
        self.assertNotIn(("Chr1",600),calls)
        self.assertEqual(calls["Chr1",900]["body_dp"],20)
        self.assertEqual(calls["Chr1",1050],dict(dp=20,softclip_frac=1))
        self.assertEqual(read_bam(bam,ref,[site(568,4,seq[567],"InDel")],20),{})

    def test_custom_kb_checksum_and_size_class(self):
        folder = self.root/"release"
        shutil.copytree(APP_ROOT/"261209QTNs",folder)
        self.assertEqual(self.api("/api/health",kb_dir=folder)["kb_sha256"],get_kb().sha256)
        corrupt = self.root/"bad"
        shutil.copytree(folder,corrupt)
        (corrupt/FILES["bed"]).write_text("invalid")
        self.assertIn("checksum",self.api("/api/health",kb_dir=corrupt,status=400)["error"])
        report = self.check()
        self.assertEqual(report["summary"]["by_variant_class"],dict(SNP=789, InDel=32, PAV=9, Haplotype=26))
        for row in report["qtns"]:
            if "delta_bp" in row:
                n = abs(row["delta_bp"])
                self.assertEqual(row["size_class"], "SNP" if not n else "InDel" if n<50 else "PAV")

    def test_store_immutable_history(self):
        self.assertEqual(self.store.list_checks(),[])
        first, second = self.check(), self.check()
        for r in (first, second):
            key = self.store.save_check(r)
            self.assertEqual(BamCheckStore(self.root).get_check(key),r)
        self.assertEqual(self.store.get_check("测试亲本"),second)
        self.assertEqual(self.store.get_check("BAM-01"),second)
        self.assertEqual(len(self.store.list_checks()),2)
        folder = self.root / "bam_checks"
        self.assertEqual({f.name for f in folder.iterdir()},
                         {r["check_id"] + ext for r in (first,second) for ext in (".md",".json")})
        self.assertEqual((folder/(key+".md")).read_text(), render_report_markdown(second))
        self.assertEqual(json.loads((folder/(key+".json")).read_bytes()), second)
        self.assertEqual(self.store.list_checks()[0]["check_id"], key)
        self.assertEqual(self.api("/api/bam-checks/BAM-01"), second)
        with self.assertRaises(ValueError):
            self.store.save_check(second)
        with patch("engine.bam_store.os.link", side_effect=[None,OSError("publish")]):
            with self.assertRaises(OSError):
                self.store.save_check(self.check())
        self.assertEqual(len(list(folder.iterdir())),4)
        self.assertTrue(self.store.delete_check(second["check_id"]))
        self.assertEqual(self.store.get_check("BAM-01"),first)
        self.assertIsNone(self.store.get_check(second["check_id"]))

    def api(self,path,payload=None,status=200,**kwargs):
        raw = json.dumps(payload).encode() if payload else b""
        code,_,body,_ = dispatch_request(self.panel,"POST" if payload else "GET",path,raw,
                                         state_dir=self.root,**kwargs)
        self.assertEqual(code,status,body[:300])
        return json.loads(body)

    def test_checked_id_is_not_a_substring_of_panel_id(self):
        self.store.save_check(self.check(sample_id="P01", name="亲本甲"))
        comparison = self.api("/api/chat",{"query":"比较 RN-P01 和 P01"})["fact_pack"]
        self.assertEqual([p["is_synthetic"] for p in comparison["parents"]],[True,False])

    def test_routes_exports_and_chat(self):
        root = "/api/bam-checks"
        self.assertEqual(self.api(root),[])
        self.api(root+"/invalid",status=404)
        report = self.check(("Chr1",4058450,"1/1",15,40,1,20,1))
        key = self.store.save_check(report)
        path = root+"/"+key
        self.assertEqual(self.api(root)[0]["sample_id"],"BAM-01")
        self.assertEqual(self.api(path),report)
        health = self.api("/api/health")
        self.assertEqual([health[k] for k in ("bam_checks_count","kb_genes","kb_sites")],[1,158,830])
        for k in ("samtools_available","bcftools_available"):
            self.assertIsInstance(health[k],bool)
        for fmt in ("md","tsv","json"):
            status,_,body,h = dispatch_request(self.panel,"GET",path+"/export?format="+fmt,state_dir=self.root)
            self.assertEqual(status,200)
            self.assertIn("attachment",h["Content-Disposition"])
            self.assertIn("depth_ratio",body.decode())
            self.assertIn("测试亲本",body.decode())
            if fmt=="json":
                self.assertEqual(json.loads(body), report)
        self.api(path+"/export?format=exe",status=400)
        for label in ("测试亲本", "BAM-01",key):
            result = self.api("/api/chat",{"query":f"查看 {label} 的 DNR1 报告"})
            self.assertFalse(result["is_synthetic"])
            self.assertEqual(result["card"]["data"]["check_id"],key)
            self.assertIn("TSV 预调用",result["reply"])
        mixed = self.api("/api/chat",{"query":"比较 BAM-01 和 RN-P01"})["fact_pack"]
        self.assertEqual([p["is_synthetic"] for p in mixed["parents"]],[False,True])
        self.assertIsNone(mixed["comparable"])
        other = self.check(("Chr1",4058450,"0/0",30,40,20,20,20),sample_id="RN-P01",name="第二亲本")
        self.store.save_check(other)
        comparison = self.api("/api/chat",{"query":"比较 BAM-01 和 RN-P01"})["fact_pack"]
        self.assertEqual((comparison["comparable"],comparison["different"]),(1,1))

    @patch("engine.chat_engine._request_json")
    def test_lan_origin_and_ssrf(self, send):
        url = "http://192.168.1.25:11434/v1"
        send.return_value={"choices":[{"message":{"content":"OK"}}]}
        self.assertTrue(self.api("/api/llm/ping",{"model":"qwen"},llm_url=url)["ok"])
        self.assertEqual(send.call_args[0][0].full_url,url+"/chat/completions")
        send.reset_mock()
        for bad in (url.replace("25","26"),url.replace("11434","3000"),url.replace("http:","https:"),
                    url+"/other",url.replace("25","25.example.org"),"http://127.0.0.1@evil.org",
                    "http://169.254.169.254", "file:///etc", "http://localhost%2fevil.org"):
            self.assertFalse(self.api("/api/llm/ping",{"base_url":bad},llm_url=url)["ok"])
        send.assert_not_called()

    def test_wsgi_and_launcher(self):
        app = create_wsgi_app(state_dir=self.root)
        headers = []
        body = b'{"query":"RN-P01"}'
        result = app(dict(PATH_INFO="/api/chat",REQUEST_METHOD="POST",CONTENT_LENGTH=str(len(body)),
                          **{"wsgi.input":io.BytesIO(body)}),lambda status,h:headers.append((status,dict(h))))
        self.assertTrue(json.loads(b"".join(result))["is_synthetic"])
        self.assertEqual(headers[0][0],"200 OK")
        self.assertIn("Content-Security-Policy",headers[0][1])
        subprocess.run(["bash","-n",str(APP_ROOT/"deploy/start_local.sh")],check=True)


if __name__ == "__main__":
    unittest.main()
