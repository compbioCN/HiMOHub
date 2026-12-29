"""Shared statistics for the current, already computed public comparison."""

import re
from urllib.parse import urlencode
from scoped71 import probability as number


def probability(v):
    return f"{v:.10g}" if v is not None and 0.9995 <= v < 1 else number(v)


import engine74


def feature_tokens(q, requested, plan):
    # A probe may not exist in the preview. Numeric input is only an index if prefixed by #.
    keys = re.findall(
        r"(?<![A-Za-z0-9_])(?:#[1-9][0-9]{0,7}|ILMN_\d+|(?:[a-z]*\d+)(?:_[asx])?_at|cg\d{6,9})(?![A-Za-z0-9_])",
        q,
        re.I,
    )
    return list(
        dict.fromkeys(str(w).upper() for w in [*keys, *requested, *plan.get("probes", [])])
    )[:4]


def full_counts(reg, m, metric, cut, up, down):
    if m["total"] == m["size"]:
        return up, down
    if not m.get("tally"):
        return None
    tally = m["tally"]
    if cut != 0.05 and tally.get("token"):
        tally = reg.threshold.query(dict(token=tally["token"], cutoff=cut))
    if tally.get("total") != m["total"] or metric + "_up" not in tally:
        return None
    return int(tally[metric + "_up"]), int(tally[metric + "_down"])


def features(m, requested, metric, cutoff, origin, t, record, entries, matched):
    token = m["tally"].get("token")
    if not token:
        return None
    collection = []
    for q in requested:
        if not 0 < len(q) <= 110:
            return None
        result = engine74.lookup({"token": token, "q": q, "offset": "0", "limit": "25"})
        if result.get("expired") or result.get("unavailable"):
            return None
        collection.append((q, result))
    out = []
    tip = ""
    seen = set()
    for q, result in collection:
        preview_n = len(matched.get(q, []))
        matches = result["rows"]
        size = result["total"]
        url = origin + "&" + urlencode({"find74": q})
        if not matches:
            location = (
                t("所选行", "the selected rows")
                if m.get("subset")
                else t("完整检验表", "the full test table")
            )
            out.append(
                t(
                    f"{location}中未找到 {q}，无法据此判断表达量为零。",
                    f"{q} has no match in {location}. This does not establish zero expression.",
                )
            )
            record(
                q,
                location + " · 0",
                query=q,
                matched=0,
                scope="selection" if m.get("subset") else "full",
            )
            entries[-1]["url"] = url
            continue
        if (
            len(collection) == 1
            and preview_n < size
            and not q.startswith("#")
            and not m.get("subset")
        ):
            tip = t(
                f"默认预览中仅有 {preview_n}/{size} 条名称匹配。打开比较可定位全部结果。",
                f"The preview matches {preview_n} of {size} by name. Open the comparison to locate all matches.",
            )
        display = "Raw P" if metric == "p" else "BH q"
        threshold = f"{display} < {cutoff}"
        cutoff_q = 0.05
        if size > 1:
            probes = m["feature"] == "probe"
            noun = t("个探针", "probes") if probes else t("行", "rows")
            chosen = matches if len(matches) == size else []
            text = t(f"{q} 对应 {size:,} {noun}。", f"{q} matches {size:,} {noun}.")
            if chosen:
                pos = sum(r[metric] < cutoff for r in chosen)
                adj = sum(r["q"] < cutoff_q for r in chosen)
                text += t(f"{pos} 个达到 {threshold}。", f" {pos} passed {threshold}.")
                if metric == "p" or cutoff != cutoff_q:
                    text += t(
                        f"按 BH q < 0.05，有 {adj} 个通过校正。",
                        f" Across these {size} tests, {adj} passed BH q < 0.05.",
                    )
                if min(r["effect"] for r in chosen) < 0 < max(r["effect"] for r in chosen):
                    text += t("效应方向不一致。", " Effects have different signs.")
            else:
                tip = t(
                    "证据表仅列前 25 行，可在比较页翻页查看。",
                    "The evidence table contains the first 25 matches. Open the comparison to page through all matches.",
                )
            out.append(text)
        else:
            r = matches[0]
            eff = r["effect"]
            desc = (
                t("估计值较高", "higher")
                if eff > 0
                else t("估计值较低", "lower")
                if eff < 0
                else t("估计值相同", "equal")
            )
            ident = q
            if r.get("gene") and r["gene"].upper() != q.upper():
                ident += " (" + r["gene"] + ")"
            elif m["feature"] == "probe" and str(r["feature"]).upper() != q.upper():
                ident += " (" + r["feature"] + ")"
            passed = t("达到", "passed") if r[metric] < cutoff else t("未达到", "did not pass")
            vals = f"Δ {eff:+.4g}, P {probability(r['p'])}, BH q {probability(r['q'])}"
            text = t(
                f"{ident} 在 {m['group1']} 中相对 {m['group2']} 的{desc}（{vals}），{passed} {threshold}。",
                f"{ident} was {desc} in {m['group1']} relative to {m['group2']} ({vals}) and {passed} {threshold}.",
            )
            if metric == "p" and r["p"] < cutoff and r["q"] >= cutoff_q:
                text += t("按 BH q < 0.05 未通过校正。", " It did not pass BH q < 0.05.")
            out.append(text)
        for r in matches:
            source = r["row"]
            if source in seen:
                continue
            seen.add(source)
            name = str(
                r.get("feature") if m["feature"] == "probe" else r.get("gene") or r["feature"]
            )
            summary = f"{m['scale']} {r['effect']:+.4g} (95% CI {r['lo']:.3g}, {r['hi']:.3g}) · P {probability(r['p'])} · BH q {probability(r['q'])}"
            record(
                name,
                summary,
                name=name,
                feature=r["feature"],
                mapped_gene=r.get("gene", ""),
                source_row=source,
                query=q,
                matched=size,
                preview_name_matches=preview_n,
                scope="selection" if m.get("subset") else "full",
                effect=r["effect"],
                mean1=r["a"],
                mean2=r["b"],
                ci_lower=r["lo"],
                ci_upper=r["hi"],
                p=r["p"],
                bh_q=r["q"],
                cutoff=cutoff,
                color=metric,
            )
            entries[-1]["url"] = url
    lead = t("", " ").join(out)
    if m.get("subset"):
        lead = (
            t(f"仅查所选 {m['size']:,} 行。", f"Search covers the {m['size']:,} selected rows. ")
            + lead
        )
    return lead, tip, entries[0]["url"]
