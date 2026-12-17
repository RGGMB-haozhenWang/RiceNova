"""Offline-first chat: explicit intent -> deterministic facts -> grounded text/card.

Only the optional composer contacts a local OpenAI-compatible server. The router
and every scientific value remain deterministic; a model cannot change entities,
filters, genotype evidence, or numbers.
"""
from __future__ import annotations

import ipaddress
import json
import re
from http.client import HTTPException
from typing import Any, Optional
from urllib.parse import quote, urlsplit, urlunsplit
from urllib.request import HTTPRedirectHandler, ProxyHandler, Request, build_opener

from .curated_kb import get_kb
from .v21_kb import get_v21
from .reporter import build_parent_report
from .schema import TRAIT_METADATA
from .stats import DatasetStore

TIER_RANK = {"E1": 1, "E2": 2, "E3": 3, "E0": 4}

TRAIT_SYNONYMS: dict[str, list[str]] = {
    "GL": ["gl", "粒长", "长粒", "短粒"],
    "GW": ["gw", "粒宽", "宽粒", "窄粒"],
    "TGW": ["tgw", "千粒重", "粒重"],
    "GNP": ["gnp", "每穗粒数", "穗粒数", "大穗", "粒数"],
    "PH": ["ph", "株高", "矮秆", "高秆", "抗倒"],
    "HD": ["hd", "抽穗期", "抽穗", "早熟", "晚熟"],
}

SUBPOP_SYNONYMS: dict[str, list[str]] = {
    "Indica": ["indica", "籼稻", "籼"],
    "Japonica": ["japonica", "粳稻", "粳"],
    "Aus": ["aus"],
}

PARENT_ALIASES: dict[str, list[str]] = {
    "RN-P01": ["rn-p01", "明恢模拟1号", "明恢", "mh-sim1"],
    "RN-P02": ["rn-p02", "珍汕模拟97b", "珍汕", "zs-sim97b"],
    "RN-P03": ["rn-p03", "日本晴模拟系", "日本晴", "nip-sim"],
    "RN-P04": ["rn-p04", "华占模拟系", "华占", "hz-sim"],
    "RN-P05": ["rn-p05", "9311模拟系", "9311", "9311-sim"],
    "RN-P06": ["rn-p06", "特青模拟系", "特青", "tq-sim"],
    "RN-P07": ["rn-p07", "武运粳模拟系", "武运粳", "wyj-sim"],
    "RN-P08": ["rn-p08", "广陆矮模拟系", "广陆矮", "gla-sim"],
}


class _NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        # Even a local service must not redirect a private fact pack elsewhere.
        return None


def _local_endpoint(base_url: str, endpoint: str, llm_url=None) -> str:
    parsed = urlsplit(base_url.strip())
    host = parsed.hostname or ""
    try:
        local = host.lower() == "localhost" or ipaddress.ip_address(host).is_loopback
    except ValueError:
        local = host.lower() == "localhost"
    if llm_url and not local:
        allowed = urlsplit(llm_url)
        local = (parsed.scheme, parsed.netloc.lower()) == (allowed.scheme, allowed.netloc.lower())
    if (any(c.isspace() or ord(c) < 32 or c in "%\\" for c in base_url)
            or parsed.scheme not in ("http", "https") or not local or not host
            or parsed.username is not None or parsed.password is not None
            or parsed.query or parsed.fragment or parsed.path not in ("", "/", "/v1", "/v1/")):
        raise ValueError("Qwen 地址必须是本机或服务端指定的 HTTP(S) 地址，可带 /v1")
    # Accessing port also rejects malformed/out-of-range ports before networking.
    parsed.port
    return urlunsplit((parsed.scheme, parsed.netloc, "/v1/" + endpoint, "", ""))


def _request_json(req: Request, timeout: float) -> Any:
    opener = build_opener(ProxyHandler({}), _NoRedirect())
    with opener.open(req, timeout=max(0.1, min(float(timeout), 3.0))) as response:
        raw = response.read(262145)
        if len(raw) > 262144:
            raise ValueError("本地模型响应过大")
        return json.loads(raw.decode("utf-8"))


def call_local_qwen(
    messages: list[dict[str, str]], base_url: str, model: str,
    temperature: float = 0.0, timeout: float = 2.0, llm_url=None,
) -> tuple[Optional[str], Optional[str]]:
    """Call only authorized /v1/chat/completions, with no proxy or redirects."""
    try:
        if not isinstance(model, str) or not model.strip():
            raise ValueError("未指定本地模型")
        payload = json.dumps({"model": model, "messages": messages,
                              "temperature": temperature, "max_tokens": 768}).encode("utf-8")
        req = Request(_local_endpoint(base_url, "chat/completions", llm_url), data=payload,
                      headers={"Content-Type": "application/json"}, method="POST")
        data = _request_json(req, timeout)
        content = data["choices"][0]["message"]["content"]
        if not isinstance(content, str) or not content.strip():
            raise ValueError("本地模型未返回文本")
        return content.strip(), None
    except (OSError, HTTPException, ValueError, TypeError, KeyError, IndexError, AttributeError) as exc:
        return None, str(exc)


def ping_local_qwen(
    base_url: str, model: str = "qwen2.5:7b", timeout: float = 2.0, llm_url=None,
) -> dict[str, Any]:
    """Verify that the requested model accepts a completion, without project data."""
    content, error = call_local_qwen(
        [{"role": "user", "content": "Reply only OK."}],
        base_url, model, timeout=timeout, llm_url=llm_url,
    )
    ok = content is not None and error is None
    message = "本地模型可用" if ok else "本地模型不可用：" + (error or "响应无效")
    # Preserve the old health keys for existing clients.
    return {"ok": ok, "message": message, "reachable": ok,
            "models": [model] if ok else [], "error": error}


def _matches(query: str, value: str) -> Optional[int]:
    match = re.search(r"(?<![A-Za-z0-9_])" + re.escape(value) + r"(?![A-Za-z0-9_])",
                      query, re.IGNORECASE)
    return match.start() if match else None


def _ordered_matches(query: str, candidates: list[tuple[str, str]]) -> list[str]:
    found: dict[str, int] = {}
    for label, canonical in candidates:
        pos = _matches(query, label)
        if pos is not None:
            found[canonical] = min(pos, found.get(canonical, pos))
    return sorted(found, key=lambda item: found[item])


def _extract_entities_rule(query: str, store: DatasetStore, kb=None, checks=None, v21=None) -> dict[str, Any]:
    if not isinstance(query, str) or not query.strip():
        raise ValueError("请输入基因、已知分型定义、亲本或材料筛选问题")
    checked = {}
    if checks:
        # Prefer newest snapshots and mask checked names before resolving panel aliases.
        labels = {}
        items = checks.list_checks()
        for key in ("check_id", "sample_id", "name"):
            for item in items:
                labels.setdefault(item[key].casefold(), item["check_id"])
        for label in sorted(labels, key=len, reverse=True):
            if label not in query.casefold():
                continue
            if label.isascii():
                # A checked P01 must never mask the distinct mock accession RN-P01.
                match = re.search(r"(?<![A-Za-z0-9_-])" + re.escape(label) + r"(?![A-Za-z0-9_-])",
                                  query, re.IGNORECASE)
                if not match:
                    continue
                pos = match.start()
            else:
                pos = query.casefold().find(label)
            if pos >= 0:
                checked.setdefault(labels[label], pos)
                query = query[:pos] + " " * len(label) + query[pos+len(label):]
    q_low = query.lower()
    # Resolve literature questions before parsing hyphenated panel alleles.
    v21 = v21 or get_v21()
    explicit = re.search(r"(?<![a-z0-9])v2\.1|文献证据|证据层级|(?<![a-z0-9])t[1-4](?![0-9])|review_gap", q_low, re.I)
    if explicit and not checked and not re.search(r"rn-[pl]\d+|亲本报告", q_low):
        ids = v21.match_genes(query)
        if not ids and re.search(r"多少|总数|概览|统计|分布|规模|summary|how many", q_low):
            return {"intent": "v21_summary", "parser": "rule"}
        if not ids:
            raise ValueError("请提供 V2.1 中的基因名或 MSU / RAP 编号")
        return {"intent": "query_v21", "genes": ids, "parser": "rule"}
    genes = _ordered_matches(query, [(g[k], g["gene_id"]) for g in store.genes
                                    for k in ("gene_id", "msu_id", "symbol") if g.get(k)])
    allele_pairs = [(a["allele_id"], g["gene_id"]) for g in store.genes for a in g["alleles"]]
    alleles = _ordered_matches(query, [(aid, aid) for aid, _ in allele_pairs])
    for aid in alleles:
        gid = next(gid for candidate, gid in allele_pairs if candidate == aid)
        if gid not in genes:
            genes.append(gid)
    # Reject mistyped allele suffixes rather than silently screening a different allele.
    for token in re.findall(r"[A-Za-z][A-Za-z0-9]*-[A-Za-z0-9]+", query):
        prefix = token.split("-", 1)[0]
        if any(prefix.lower() == g["gene_id"].lower() for g in store.genes):
            if token.lower() not in {aid.lower() for aid, _ in allele_pairs}:
                raise ValueError("未收录的等位型：" + token)

    sample_positions = checked.copy()
    for sid, aliases in PARENT_ALIASES.items():
        if sid not in store.accession_map:
            continue
        for alias in aliases:
            pos = _matches(query, alias) if alias.isascii() else q_low.find(alias)
            if pos is not None and pos >= 0:
                sample_positions[sid] = min(pos, sample_positions.get(sid, pos))
    for match in re.finditer(r"(?<![A-Za-z0-9_])RN-[PL]\d+(?![A-Za-z0-9_])", query, re.IGNORECASE):
        sid = match.group().upper()
        if sid not in store.accession_map:
            raise ValueError("未找到材料：" + sid)
        sample_positions[sid] = min(match.start(), sample_positions.get(sid, match.start()))
    samples = sorted(sample_positions, key=lambda sid: sample_positions[sid])
    if len(samples) > 2:
        raise ValueError("当前亲本对比支持两份材料，请明确指定两个亲本")

    subpops = [sp for sp, synonyms in SUBPOP_SYNONYMS.items()
               if any((_matches(query, kw) is not None if kw.isascii() else kw in q_low)
                      for kw in synonyms)]
    if len(subpops) > 1:
        raise ValueError("当前筛选仅支持一个亚群，请分别查询或使用全部亚群")
    subpop = subpops[0] if subpops else "All"
    trait_matches = [(len(kw), tid) for tid, synonyms in TRAIT_SYNONYMS.items() for kw in synonyms
                     if (_matches(query, kw) is not None if kw.isascii() else kw in q_low)]
    trait = max(trait_matches)[1] if trait_matches else None
    tiers = re.findall(r"(?<![A-Za-z0-9])E[0-3](?![A-Za-z0-9])", query, re.IGNORECASE)
    min_tier = max((tier.upper() for tier in tiers), key=lambda tier: TIER_RANK[tier]) if tiers else None
    if "仅因果" in query:
        min_tier = "E1"
    is_screen = any(kw in q_low for kw in ("筛选", "找出", "查找", "哪些材料", "携带", "选出", "screen", "filter"))
    is_compare = any(kw in q_low for kw in ("对比", "比较", "互补", "配组", "差异", "compare", "vs"))
    kb = kb or get_kb()
    kb_genes = kb.match_genes(query)
    if not (samples or is_screen or kb_genes or genes):
        ids = v21.match_genes(query)
        if ids:
            return {"intent": "query_v21", "genes": ids, "parser": "rule"}
    for identifier in re.findall(r"(?<![A-Za-z0-9_])(?:LOC_Os\d{2}g\d{5}|Os\d{2}g\d{7})(?![A-Za-z0-9_])", query, re.IGNORECASE):
        if kb.gene_detail(identifier) is None and not any(identifier.casefold() == g.get("msu_id", "").casefold() for g in store.genes):
            raise ValueError("未收录的基因编号：" + identifier)
    # Curated canonical symbols can be slash aliases (GW5/GSE5, IPA1/OsSPL14).
    # A shared symbol/identity links definitions, never calls or phenotypes.
    kb_panel: dict[str, Optional[str]] = {}
    for symbol in kb_genes:
        detail = kb.gene_detail(symbol)
        aliases = {part.casefold() for label in [symbol] + (detail.get("aliases", []) if detail else [])
                   for part in re.split(r"[/ ]", label)}
        panel_gid = next((g["gene_id"] for g in store.genes
                          if g["gene_id"].casefold() in aliases
                          or (detail and g.get("msu_id") == detail.get("msu_id"))), None)
        kb_panel[symbol] = panel_gid
        if panel_gid and panel_gid not in genes:
            genes.append(panel_gid)
    kb_requested = (any(kw in q_low for kw in
                        ("已知", "定义", "变异", "知识库", "坐标", "文献", "来源", "msu7", "rap-db"))
                    or any(_matches(query, kw) is not None for kw in ("bed", "msu", "rap"))
                    or (not alleles and any(_matches(query, kw) is not None for kw in ("ref", "alt"))))
    if samples:
        if not checked and any(g is None for g in kb_panel.values()):
            raise ValueError("知识库只收录分型定义，无法据此判断虚拟亲本的携带状态。")
        if is_compare and len(samples) < 2:
            raise ValueError("亲本对比需要两份明确的材料名称或编号")
        intent = "compare_parents" if len(samples) == 2 else "inspect_parent_qtn"
    elif is_screen and not (kb_genes and kb_requested and not alleles):
        if kb_genes and any(kb_panel[gid] is None for gid in kb_genes):
            raise ValueError("整理知识库仅提供分型定义，不能据此推定虚拟面板的材料携带状态")
        if not (genes or alleles or subpop != "All" or min_tier):
            raise ValueError("请指定筛选基因、等位型、亚群或最低证据等级")
        intent = "screen_accessions"
    elif kb_requested and not kb_genes:
        raise ValueError("该基因没有已审查的 MSU7 分型定义。可在知识库中查阅补充注释。")
    elif kb_genes and (kb_requested or len(kb_genes) > 1 or any(kb_panel[gid] is None for gid in kb_genes)):
        genes = kb_genes
        intent = "query_curated_kb"
    elif genes:
        if len(genes) != 1:
            raise ValueError("虚拟面板性状分布每次查询一个基因；已知分型定义可同时查询多个基因")
        intent = "query_gene_allele"
    else:
        raise ValueError("无法识别查询对象，请指定已收录基因、MSU/RAP 编号、亲本名称或材料筛选条件")
    return {"intent": intent, "genes": genes, "alleles": alleles, "samples": samples,
            "subpop": subpop, "trait": trait, "min_tier": min_tier,
            "favourable_only": any(kw in q_low for kw in ("有利", "favourable", "favorable")),
            "parser": "rule"}


def parse_intent(
    query: str, store: DatasetStore, mode: str = "local", base_url: str = "", model: str = "", kb=None, checks=None, v21=None,
) -> tuple[dict[str, Any], Optional[str]]:
    """Route deterministically in both modes: a model may never replace constraints."""
    if mode not in ("local", "offline", "qwen"):
        raise ValueError("mode 仅支持 local 或 qwen")
    return _extract_entities_rule(query, store, kb, checks, v21), None


def _run_compare_parents(store: DatasetStore, sid_a: str, sid_b: str) -> tuple[dict[str, Any], dict[str, Any]]:
    rep_a, rep_b = build_parent_report(store, sid_a), build_parent_report(store, sid_b)
    if rep_a is None or rep_b is None:
        raise ValueError("未找到指定亲本")
    rows, complementary, unresolved = [], [], []
    b_by_gene = {q["gene_id"]: q for q in rep_b["qtns"]}
    for qa in rep_a["qtns"]:
        qb = b_by_gene[qa["gene_id"]]
        gid = qa["gene_id"]
        if "E0" in (qa["evidence_tier"], qb["evidence_tier"]):
            relation = "需补测核验"
            unresolved.append(gid)
        elif qa["allele_id"] == qb["allele_id"]:
            relation = "相同等位型"
        else:
            relation = "双亲分化"
            if qa["breeding_value"] == "favourable" and qb["breeding_value"] != "favourable":
                relation = sid_a + " 标注有利型"
            elif qb["breeding_value"] == "favourable" and qa["breeding_value"] != "favourable":
                relation = sid_b + " 标注有利型"
            complementary.append(gid)
        rows.append({"gene_id": gid, "symbol": qa["symbol"], "primary_trait_zh": qa["primary_trait_zh"],
                     "a_allele": qa["allele_short_label"], "a_tier": qa["evidence_tier"],
                     "a_bv": qa["breeding_value"], "a_trait_direction": qa["trait_direction"],
                     "b_allele": qb["allele_short_label"], "b_tier": qb["evidence_tier"],
                     "b_bv": qb["breeding_value"], "b_trait_direction": qb["trait_direction"],
                     "relation": relation})
    facts = {"intent": "compare_parents", "is_synthetic": True,
             "parent_a": {"sample_id": sid_a, "name": rep_a["sample"]["name"], "subpop": rep_a["sample"]["subpopulation"]},
             "parent_b": {"sample_id": sid_b, "name": rep_b["sample"]["name"], "subpop": rep_b["sample"]["subpopulation"]},
             "complementary_genes": complementary, "unresolved_genes": unresolved, "rows": rows}
    return facts, {"type": "parent_compare", "data": facts}


def _run_screen_accessions(
    store: DatasetStore, genes: list[str], alleles: list[str], subpop: str,
    min_tier: Optional[str], favourable_only: bool = False,
) -> tuple[dict[str, Any], dict[str, Any]]:
    targets: dict[str, str] = {}
    for aid in alleles:
        gid = next((g["gene_id"] for g in store.genes
                    if any(a["allele_id"] == aid for a in g["alleles"])), None)
        if gid is None:
            raise ValueError("未收录的等位型：" + aid)
        if gid in targets and targets[gid] != aid:
            raise ValueError("同一基因的多个等位型不能同时作为精确携带条件：" + gid)
        targets[gid] = aid
    for gid in genes:
        if gid not in store.gene_map:
            raise ValueError("虚拟面板未收录基因：" + gid)
        if favourable_only and gid not in targets:
            choices = [a["allele_id"] for a in store.gene_map[gid]["alleles"]
                       if any(e["breeding_value"] == "favourable" and e["trait_id"] == store.gene_map[gid]["primary_trait"]
                              for e in a.get("trait_effects", []))]
            if len(choices) != 1:
                raise ValueError(gid + " 没有唯一的有利等位型，请明确指定 allele_id")
            targets[gid] = choices[0]
    checked_genes = list(dict.fromkeys(genes + list(targets)))
    primary_tid = store.gene_map[checked_genes[0]]["primary_trait"] if checked_genes else None
    if not checked_genes and min_tier:
        checked_genes = [g["gene_id"] for g in store.genes]
    max_rank = TIER_RANK[min_tier or "E3"]
    primary_trait = TRAIT_METADATA[primary_tid] if primary_tid else {"id": "", "name_zh": "未指定性状", "unit": ""}
    matched = []
    for accession in store.accessions:
        if subpop != "All" and accession["subpopulation"] != subpop:
            continue
        sid = accession["sample_id"]
        calls = []
        for gid in checked_genes:
            call = store.typing_matrix[sid][gid]
            if TIER_RANK[call["evidence_tier"]] > max_rank or (gid in targets and call["allele_id"] != targets[gid]):
                break
            effects = call.get("allele_info", {}).get("trait_effects", [])
            effect = next((e for e in effects if e["trait_id"] == store.gene_map[gid]["primary_trait"]), {})
            calls.append({"gene_id": gid, "allele_id": call["allele_id"], "tier": call["evidence_tier"],
                          "source": call["genotype_evidence"],
                          "trait_direction": effect.get("trait_direction", "unknown"),
                          "breeding_value": effect.get("breeding_value", "unknown")})
        else:
            matched.append({"sample_id": sid, "name": accession["name"],
                            "subpopulation": accession["subpopulation"], "is_parent": accession["is_parent"],
                            "calls": calls, "trait_id": primary_tid,
                            "trait_value": store.phenotypes.get(sid, {}).get(primary_tid)})
    matched.sort(key=lambda row: (not row["is_parent"], -(row["trait_value"] or 0.0), row["sample_id"]))
    facts = {"intent": "screen_accessions", "is_synthetic": True,
             "criteria": {"targets": targets, "genes": checked_genes, "subpop": subpop,
                          "min_tier": min_tier or "E3", "favourable_only": favourable_only},
             "primary_trait": primary_trait, "matched_total": len(matched),
             "matches": matched, "top_matches": matched[:12]}
    return facts, {"type": "accession_screen", "data": facts}


def _checked_facts(intent, reports):
    if len(reports) == 1:
        report = reports[0]
        facts = {k: report[k] for k in ("sample", "check_id", "source_mode", "summary", "is_synthetic")}
        facts["intent"] = intent
        url = f"/api/bam-checks/{report['check_id']}/export?format=md"
        return facts, {"type": "parent_report", "data": report, "export_url": url}

    parents = [{**r["sample"], "summary": r["summary"], "source_mode": r.get("source_mode", "mock"),
                "check_id": r.get("check_id"), "is_synthetic": r["is_synthetic"]} for r in reports]
    mixed = any(p["is_synthetic"] for p in parents)
    data = dict(intent=intent, parents=parents, is_synthetic=mixed, comparable=None,
                different=0, differences=[])
    if not mixed and reports[0]["kb_sha256"] == reports[1]["kb_sha256"]:
        data["comparable"] = 0
        right = {q["variant_id"]: q for q in reports[1]["qtns"]}
        for a in reports[0]["qtns"]:
            b = right.get(a["variant_id"])
            if not b or not a["gt"] or not b["gt"]:
                continue
            data["comparable"] += 1
            if sorted(a["gt"][::2]) != sorted(b["gt"][::2]):
                data["differences"].append(dict(gene_id=a["gene_id"], variant_id=a["variant_id"],
                                                a_gt=a["gt"], b_gt=b["gt"]))
        data["different"] = len(data["differences"])
    return data, {"type": "checked_comparison", "data": data}


def execute_fact_pack(intent_obj: dict[str, Any], store: DatasetStore, kb=None, checks=None, v21=None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Build one card and one authoritative fact pack, without model involvement."""
    intent = intent_obj["intent"]
    if intent == "v21_summary":
        summary = (v21 or get_v21()).summary
        facts = {"intent": intent, "is_synthetic": False, "genes": summary["genes"],
                 "tiers": summary["by_evidence_tier"], "bed_genes": summary["bed_genes"],
                 "exact_sites": summary["exact_sites"]}
        return facts, {"type": "v21_summary", "data": facts}
    if intent == "query_v21":
        if len(intent_obj["genes"]) > 6:
            raise ValueError("每次最多比较 6 个文献基因")
        library = v21 or get_v21()
        cards = [library.gene_detail(g) for g in intent_obj["genes"]]
        fields = ("gene_id", "qtg", "msu_id", "rap_id", "evidence_tier", "source_doi",
                  "traits", "review_gap", "site_count")
        facts = {"intent": intent, "is_synthetic": False, "library_genes": library.summary["genes"],
                 "genes": [{k: g[k] for k in fields} for g in cards],
                 "genotype_scope": "literature_and_definitions_only"}
        return facts, {"type": "v21_gene", "data": {"genes": cards}}
    if checks and intent in ("inspect_parent_qtn", "compare_parents"):
        ids = intent_obj["samples"]
        reports = [checks.get_check(sid) for sid in ids]
        if any(reports):
            reports = [r or build_parent_report(store, sid) for r, sid in zip(reports, ids)]
            if not all(reports):
                raise ValueError("未找到指定亲本")
            return _checked_facts(intent, reports)
    if intent == "query_curated_kb":
        details = []
        for symbol in intent_obj["genes"]:
            detail = (kb or get_kb()).gene_detail(symbol)
            if detail is None:
                raise ValueError("整理知识库未收录基因：" + symbol)
            details.append(detail)
        if not details:
            raise ValueError("请指定知识库基因或 MSU/RAP 编号")
        facts = {"intent": intent, "is_synthetic": False, "genes": details,
                 "coordinate_system": "BED 0-based [start,end); pos is 1-based",
                 "genotype_scope": "curated_definitions_only"}
        return facts, {"type": "curated_kb", "data": {"genes": details, "is_synthetic": False}}
    if intent == "inspect_parent_qtn":
        if len(intent_obj["samples"]) != 1:
            raise ValueError("亲本报告需要一份明确材料")
        sid = intent_obj["samples"][0]
        report = build_parent_report(store, sid)
        if report is None:
            raise ValueError("未找到亲本：" + sid)
        facts = {"intent": intent, "is_synthetic": True, "sample": report["sample"],
                 "summary": report["summary"],
                 "qtns": [{"gene_id": q["gene_id"], "allele": q["allele_short_label"],
                           "tier": q["evidence_tier"], "source": q["genotype_evidence"],
                           "id_system": q["id_system"], "msu_id": q["msu_id"],
                           "trait_direction": q["trait_direction"], "breeding_value": q["breeding_value"],
                           "call": q["call_summary"]} for q in report["qtns"]]}
        url = "/api/export/" + quote(sid, safe="") + "?format=md"
        return facts, {"type": "parent_report", "data": report, "export_url": url}
    if intent == "compare_parents":
        if len(intent_obj["samples"]) != 2:
            raise ValueError("亲本对比需要两份明确材料")
        return _run_compare_parents(store, *intent_obj["samples"])
    if intent == "screen_accessions":
        return _run_screen_accessions(store, intent_obj["genes"], intent_obj["alleles"],
                                      intent_obj["subpop"], intent_obj["min_tier"],
                                      intent_obj.get("favourable_only", False))
    if intent != "query_gene_allele" or len(intent_obj["genes"]) != 1:
        raise ValueError("不支持的查询意图或缺少唯一基因")
    gid, subpop = intent_obj["genes"][0], intent_obj["subpop"]
    detail = store.get_gene_detail(gid, subpop=subpop)
    if detail is None:
        raise ValueError("虚拟面板未收录基因：" + gid)
    gene = detail["gene"]
    requested_trait = intent_obj.get("trait")
    if requested_trait and requested_trait not in gene["linked_traits"]:
        raise ValueError(gid + " 没有该性状的虚拟面板分布：" + requested_trait)
    tid = requested_trait or gene["primary_trait"]
    distribution = detail["trait_distributions"][tid]
    allele_map = {a["allele_id"]: a for a in gene["alleles"]}
    groups = []
    for group in distribution["groups"]:
        if not group["stats"]["n"]:
            continue
        effect = next((e for e in allele_map.get(group["allele_id"], {}).get("trait_effects", [])
                       if e["trait_id"] == tid), {})
        welch = group["vs_ref_welch"]
        groups.append({"allele": group["short_label"], "allele_id": group["allele_id"],
                       "n": group["stats"]["n"], "mean": group["stats"]["mean"], "sd": group["stats"]["sd"],
                       "vs_ref_diff": welch["diff"] if welch else None,
                       "vs_ref_p": welch["p_value"] if welch else None,
                       "trait_direction": effect.get("trait_direction", "unknown"),
                       "breeding_value": effect.get("breeding_value", "unknown")})
    facts = {"intent": intent, "is_synthetic": True, "gene_id": gid,
             "symbol": gene["symbol"], "msu_id": gene["msu_id"], "id_system": gene["id_system"], "subpop": subpop,
             "trait": distribution["trait"], "tier_counts": detail["tier_counts"],
             "groups": groups, "mechanism": gene["mechanism_summary"]}
    card = {"type": "gene_chart", "data": {"gene_id": gid, "symbol": gene["symbol"],
            "msu_id": gene["msu_id"], "id_system": gene["id_system"], "subpop": subpop, "trait_id": tid,
            "tier_counts": detail["tier_counts"], "distribution": distribution, "is_synthetic": True}}
    return facts, card


_POP_NAMES = {"All": "全部亚群", "Indica": "籼稻", "Japonica": "粳稻", "Aus": "Aus"}


def _compose_deterministic_reply(facts: dict[str, Any]) -> str:
    """Describe the requested comparison, leaving supporting details to the card."""
    intent = facts["intent"]
    sources = {"bam": "BAM 实测", "calls_tsv": "TSV 预调用", "mock": "模拟演示"}
    if facts.get("check_id"):
        summary = facts["summary"]
        tc = summary["tier_counts"]
        return (f"{sources[facts['source_mode']]}亲本 {facts['sample']['name']}，覆盖 {summary['covered_genes']} 个 QTG。"
                f"E1 检出 {tc['E1']} 项，E3 单倍型 {tc['E3']} 项，E0 未定型 {tc['E0']} 项。")
    if "parents" in facts:
        names = " 与 ".join(f"{p['name']}（{sources[p['source_mode']]}）" for p in facts["parents"])
        if facts["comparable"] is None:
            return names + " 的面板或知识库版本不同，仅并列展示，不推断互补性。"
        return names + f" 共有 {facts['comparable']} 个可比位点，其中 {facts['different']} 个分型不同。"
    if intent == "v21_summary":
        counts = "、".join(f"{t} {n}" for t, n in facts["tiers"].items())
        return (f"V2.1 收录 {facts['genes']:,} 个基因，文献层级为 {counts}。"
                f"其中 {facts['bed_genes']} 个基因关联 {facts['exact_sites']} 个已核验 BED 位点。")
    if intent == "query_v21":
        labels = "、".join(f"{g['qtg']}（{g['evidence_tier']}，{g['site_count']} 个 BED 位点）"
                          for g in facts["genes"])
        return (f"V2.1 文献库共 {facts['library_genes']:,} 个基因，查到 {labels}。"
                "T 级描述文献证据，材料是否携带需另查分型。")
    if intent == "query_curated_kb":
        genes = facts["genes"]
        if len(genes) == 1 and len(genes[0]["sites"]) == 1:
            g = genes[0]
            site = g["sites"][0]
            return (f"已审查的 {g['qtg']}（{g['msu_id']}）有 1 个 {site['variant_class']} 位点，"
                    f"位于 {g['chrom']}:{site['pos']}。"
                    f"BED 区间为 [{site['bed_start']}, {site['bed_end']})，"
                    f"跨度 {site['ref_len']} bp，等于完整 REF 长度。")
        names = "、".join(g["qtg"].split("/")[0] for g in genes)
        n = sum(len(g["sites"]) for g in genes)
        h = sum(len(g["haplotypes"]) for g in genes)
        return (f"已审查的 {names} 共收录 {n} 个变异位点、{h} 个单倍型定义。"
                "下方列出 MSU7 坐标和来源，材料携带状态需另行分型。")
    if intent == "query_gene_allele":
        trait = facts["trait"]
        sp = _POP_NAMES[facts["subpop"]]
        n = sum(facts["tier_counts"].values())
        lead = f"虚拟面板中，{sp}的 {n} 份材料按 {facts['gene_id']} 分组展示{trait['name_zh']}。"
        comparisons = [g for g in facts["groups"] if g["vs_ref_diff"] is not None]
        if not comparisons:
            return lead + "当前分组不足以进行 Welch 检验。"
        group = max(comparisons, key=lambda g: abs(g["vs_ref_diff"]))
        diff = group["vs_ref_diff"]
        return (lead + f"{group['allele_id']} 组（n = {group['n']}）与参考组的均值差为 "
                f"{diff:+.2f} {trait['unit']}。")
    if intent == "inspect_parent_qtn":
        sample, summary = facts["sample"], facts["summary"]
        name = sample["name"].split(" (")[0]
        tc = summary["tier_counts"]
        lead = (f"虚拟亲本 {name} 的 {summary['total_qtns']} 个 QTN 中，"
                f"{tc['E1']} 个为直接分型，{tc['E2'] + tc['E3']} 个由标签或单倍型推断。")
        missing = "、".join(q["gene_id"] for q in facts["qtns"] if q["tier"] == "E0")
        return lead + (f"{missing} 为 E0 未定型，不能判为参考型。" if missing else "本次没有未定型位点。")
    if intent == "compare_parents":
        a, b = facts["parent_a"], facts["parent_b"]
        genes = "、".join(facts["complementary_genes"])
        unknown = "、".join(facts["unresolved_genes"])
        lead = f"虚拟亲本 {a['sample_id']} 与 {b['sample_id']}"
        lead += f" 在 {genes} 上的等位型不同。" if genes else " 目前没有可确认的等位型差异。"
        return lead + (f"{unknown} 存在 E0 未定型，暂不判断互补性。" if unknown else "等位型差异不能直接预测配组增益。")
    c = facts["criteria"]
    targets = "、".join(c["targets"].get(g, g) for g in c["genes"])
    lead = f"虚拟面板中，{_POP_NAMES[c['subpop']]}有 {facts['matched_total']} 份材料符合条件。"
    if not targets:
        return lead + "本次仅按亚群筛选。"
    return lead + f"{targets} 的最低证据等级为 {c['min_tier']}，命名亲本优先显示。"


def _compose_reply_options(facts: dict[str, Any]) -> list[str]:
    """Verified wording templates; model selection cannot introduce a new claim."""
    approved = _compose_deterministic_reply(facts)
    alternate = approved.replace("虚拟面板中，", "在模拟群体中，", 1)
    alternate = alternate.replace("虚拟亲本 ", "模拟亲本 ", 1)
    alternate = alternate.replace("已审查的 ", "MSU7 知识库中的 ", 1)
    # The same grounded sentences can lead with the finding.
    sentences = [sentence + "。" for sentence in alternate.split("。") if sentence]
    evidence_first = sentences[-1] + "".join(sentences[:-1])
    return list(dict.fromkeys((approved, alternate, evidence_first)))


def handle_chat_query(
    store: DatasetStore, query: str, mode: str = "local",
    base_url: str = "http://127.0.0.1:11434/v1", model: str = "qwen2.5:7b",
    *, kb=None, checks=None, llm_url=None, v21=None,
) -> dict[str, Any]:
    intent_obj, warning = parse_intent(query, store, mode, base_url, model, kb, checks, v21)
    facts, card = execute_fact_pack(intent_obj, store, kb, checks, v21)
    reply_options = _compose_reply_options(facts)
    reply = reply_options[0]
    engine_used = "local_deterministic"
    if mode == "qwen":
        candidate, error = call_local_qwen(
            [{"role": "system", "content": "根据用户问题选择最合适的已核验回答措辞与语序。只能选择 options 中的完整回答，返回 JSON 对象 {\"selected_index\":0}，索引从 0 开始，不得输出其他键、文字或 Markdown。"},
             {"role": "user", "content": json.dumps({"query": query, "fact_pack": facts,
                                                       "options": reply_options}, ensure_ascii=False)}],
            base_url, model, llm_url=llm_url,
        )
        selected = None
        if error is None and candidate:
            try:
                selection = json.loads(candidate)
                if isinstance(selection, dict) and set(selection) == {"selected_index"}:
                    index = selection["selected_index"]
                    if type(index) is int and 0 <= index < len(reply_options):
                        selected = index
            except (ValueError, TypeError):
                pass
        if selected is not None:
            reply = reply_options[selected]
            engine_used = "qwen:" + model
        else:
            warning = "本地 Qwen 不可用或输出未通过事实校验，已回退离线确定性回答" + ("：" + error if error else "")
    return {"query": query, "engine_used": engine_used, "warning": warning,
            "is_synthetic": facts["is_synthetic"],
            "intent": intent_obj, "reply": reply, "card": card, "fact_pack": facts}
