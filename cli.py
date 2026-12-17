#!/usr/bin/env python3
"""Run RiceNova locally, verify the panel or query either source."""
from __future__ import annotations

import argparse
import json
import sys
import os
from engine.v21_kb import get_v21
from engine.breeder_tools import parse_table, stack
from engine.bam_store import BamCheckStore, DEFAULT_STATE_DIR
from engine.bam_check import run_bam_check
from pathlib import Path
from typing import Optional

from engine.curated_kb import CLASSES, get_kb
from engine.mock_data import generate_mock_dataset
from engine.reporter import build_parent_report, render_report
from server import DEFAULT_DATA_DIR, REPORT_TYPES, load_or_create_store, run_server


def kb_text(gene: dict) -> str:
    count = len(gene["sites"])
    unit = "site" if count == 1 else "sites"
    lines = [f"{gene['qtg']} · {gene['id_system']} {gene['msu_id']} · {gene['reference_genome']}",
             gene["trait"], f"{count} exact {unit} · {len(gene['haplotypes'])} haplotypes"]
    for s in gene["sites"]:
        lines += [
            f"{s['variant_class']}  {s['chrom']}:{s['pos']} (1-based)  "
            f"BED [{s['bed_start']}, {s['bed_end']}) (0-based, {s['ref_len']} bp)",
            f"  REF {s['ref']} → ALT {s['alt']}  Δ {s['delta_bp']:+d} bp",
            f"  {s['source']}  {s['doi']}",
        ]
    for h in gene["haplotypes"]:
        lines.append(f"{h['block_id']}  {h['label']}  {h['position']}  {h['hap_state']}  {h['completeness']}")
    return "\n".join(lines)


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(prog="ricenova", description="RiceNova v3 · local rice QTN explorer")
    commands = parser.add_subparsers(dest="cmd", required=True)
    gen = commands.add_parser("generate-mock", help="Verify a frozen panel or create a new one")
    gen.add_argument("--out-dir", type=Path, default=DEFAULT_DATA_DIR)
    parent = commands.add_parser("parent-report", help="Inspect a synthetic sample")
    parent.add_argument("--sample", required=True)
    parent.add_argument("--format", choices=REPORT_TYPES, default="md")
    parent.add_argument("--out", type=Path)
    kb = commands.add_parser("kb-query", help="Inspect a curated MSU7 locus or filter definitions")
    action = kb.add_mutually_exclusive_group()
    action.add_argument("--gene", help="Exact QTG, alias, MSU7 or RAP-DB ID")
    action.add_argument("--q", default="", help="Search names, IDs or traits")
    kb.add_argument("--vclass", choices=["All", *CLASSES], default="All")
    kb.add_argument("--limit", type=int, default=20)
    kb.add_argument("--json", action="store_true")
    parse = commands.add_parser("parse-table", help="Validate a UTF-8 colleague observation table")
    parse.add_argument("file", type=Path)
    parse.add_argument("--format", choices=("json", "tsv"), default="json")
    screen = commands.add_parser("stack", help="Select joint carriers in the synthetic panel")
    screen.add_argument("--target", action="append", required=True, metavar="GENE=ALLELE")
    screen.add_argument("--sample-ids", type=Path, help="File of sample IDs")
    check = commands.add_parser("bam-check", help="Check an indexed MSU7 BAM or pre-called TSV")
    source = check.add_mutually_exclusive_group(required=True)
    source.add_argument("--bam", type=Path)
    source.add_argument("--from-calls-tsv", type=Path)
    check.add_argument("--reference", type=Path)
    check.add_argument("--sample-id", required=True)
    check.add_argument("--name", default="")
    check.add_argument("--subpop", choices=["Indica", "Japonica", "Aus", "Unknown"], default="Unknown")
    check.add_argument("--min-dp", type=int, default=8)
    check.add_argument("--min-gq", type=int, default=20)
    check.add_argument("--mapq", type=int, default=20)
    check.add_argument("--out-md", type=Path)
    check.add_argument("--out-json", type=Path)
    serve = commands.add_parser("serve", help="Start the web application")
    serve.add_argument("--host", default="127.0.0.1")
    serve.add_argument("--port", type=int, default=8650)
    serve.add_argument("--llm-url", default=os.getenv("RICENOVA_LLM_URL"))
    serve.add_argument("--production", action="store_true")
    for command in (serve, kb, parse):
        command.add_argument("--v21-dir", type=Path, default=os.getenv("RICENOVA_V21_DIR") or None)
    for command in (serve, check):
        command.add_argument("--state-dir", type=Path, default=os.getenv("RICENOVA_STATE_DIR") or DEFAULT_STATE_DIR)
    for command in (serve, check, kb, parse):
        command.add_argument("--kb-dir", type=Path, default=os.getenv("RICENOVA_KB_DIR") or None)
    for command in (serve, parent, screen):
        command.add_argument("--data-dir", type=Path, default=DEFAULT_DATA_DIR)
    args = parser.parse_args(argv)

    try:
        if args.cmd == "serve":
            run_server(args.host, args.port, args.data_dir, args.state_dir, args.kb_dir,
                       args.llm_url, args.production, args.v21_dir)
        elif args.cmd == "parse-table":
            result = parse_table(args.file.read_text(encoding="utf-8-sig"),
                                 get_v21(args.v21_dir, args.kb_dir), get_kb(args.kb_dir))
            if args.format == "tsv":
                sys.stdout.write(result["standardized_tsv"])
            else:
                print(json.dumps(result, ensure_ascii=False))
        elif args.cmd == "stack":
            targets = [{"gene": t.partition("=")[0], "allele": t.partition("=")[2]} for t in args.target]
            ids = args.sample_ids.read_text(encoding="utf-8-sig") if args.sample_ids else None
            if ids is not None and not ids.strip():
                raise ValueError("Sample ID file is empty")
            print(json.dumps(stack(load_or_create_store(args.data_dir), targets, ids), ensure_ascii=False))
        elif args.cmd == "bam-check":
            outputs = [(args.out_md, "md"), (args.out_json, "json")]
            paths = [p.resolve() for p, _ in outputs if p]
            if len(set(paths)) != len(paths) or any(p.exists() for p in paths):
                raise ValueError("Use distinct new report paths. Existing outputs are never overwritten.")
            report = run_bam_check(sample_id=args.sample_id, name=args.name, subpop=args.subpop,
                                   bam=args.bam, reference=args.reference, from_calls_tsv=args.from_calls_tsv,
                                   kb_dir=args.kb_dir, min_dp=args.min_dp, min_gq=args.min_gq, mapq=args.mapq)
            for path, fmt in outputs:
                if path:
                    with path.open("x", encoding="utf-8") as f:
                        f.write(render_report(report, fmt))
            check_id = BamCheckStore(args.state_dir).save_check(report)
            print(json.dumps(dict(check_id=check_id, summary=report["summary"]), ensure_ascii=False))
        elif args.cmd == "generate-mock":
            existing = (args.out_dir / "dataset_manifest.json").is_file()
            manifest = generate_mock_dataset(args.out_dir)
            print("Verified (unchanged)" if existing else "Generated", args.out_dir)
            print(json.dumps(manifest, ensure_ascii=False, indent=2))
        elif args.cmd == "parent-report":
            report = build_parent_report(load_or_create_store(args.data_dir), args.sample)
            if not report:
                raise ValueError(f"Unknown sample {args.sample}")
            text = render_report(report, args.format)
            if args.out:
                with args.out.open("x", encoding="utf-8") as fh:
                    fh.write(text)
            else:
                sys.stdout.write(text)
        elif args.gene:
            detail = get_v21(args.v21_dir, args.kb_dir).gene_detail(args.gene)
            if detail is None:
                raise ValueError(f"Unknown V2.1 locus {args.gene}")
            if args.json:
                print(json.dumps(detail, ensure_ascii=False, indent=2))
            else:
                print(detail["qtg"], detail["msu_id"], detail["rap_id"], "V2.1", detail["evidence_tier"])
                print(detail["traits"], detail["source_doi"], detail["review_gap"], sep="\n")
                print(kb_text(detail["curated"]) if detail["curated"] else "No verified 261209QTNs BED site.")
        else:
            result = get_v21(args.v21_dir, args.kb_dir).search(q=args.q, vclass=args.vclass, limit=args.limit)
            if args.json:
                print(json.dumps(result, ensure_ascii=False, indent=2))
            else:
                print(f"{result['total']} genes · V2.1")
                for row in result["results"]:
                    print(row["qtg"], row["msu_id"], row["evidence_tier"], row["traits"], sep="\t")
    except (ValueError, OSError) as error:
        print(f"RiceNova · {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
