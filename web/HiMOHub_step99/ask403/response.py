"""Use the verified section/subject summaries unchanged. No pooling across projects."""

from urllib.parse import urlencode
import re
from .scope import NAMES
import spacepair394
from spacepair394.schema import registry, SourceError
from spotmap397 import points


def fmt(n, signed=False):
    if n is None:
        return "—"
    if n == 0:
        return "0"
    if abs(n) < 0.001:
        return f"{n:+.2g}" if signed else f"{n:.2g}"
    return (f"{n:+.3f}" if signed else f"{n:.3f}").rstrip("0").rstrip(".")


def delta(n):
    return fmt(n, True)


def site(t, name):
    return {
        "Skin": t("皮肤", "skin"),
        "Brain cortex": t("脑皮质", "cortex"),
        "Brain white matter": t("脑白质", "white matter"),
        "Duodenum": t("十二指肠", "duodenum"),
    }[name]


def label(p):
    return p.split("/")[-1] if p.startswith("GEO/") else "HCA"


def links(d, sid, row=None):
    x, y = d["x"], d["y"]
    args = urlencode(dict(id=sid, x=x, y=y))
    files = {
        k: "/api/spacepair394/" + k + ".tsv?" + args for k in ("summary", "sections", "donors")
    }
    if d["has_blocks"]:
        files.update(blocks="/api/spacepair394/blocks.tsv?" + args)
    files.update(spots="/api/spotmap397/spots.tsv?" + args)
    if d["unmeasured"]:
        return files["sections"], files
    path = "/spatial?" + urlencode(dict(id=sid, view="expression", gene=x, other394=y))
    return path + ("#spot397=" + str(row) if row else ""), files


def summary(t, s, d, name):
    g = next(
        a
        for a in d["groups"]
        if a["name"] == name and (a["weighting"] == "blocks") == s.mode.startswith("blocks")
    )
    j, base, ex = [g["metrics"][key] for key in ("joint_pct", "marginal_product_pct", "excess_pp")]
    anchor = next(
        a
        for a in d["sections"]
        if a["comparison"] == name
        and a["arm"] == "case"
        and a["status"] in ("included", "not_measured")
    )
    title = label(d["project"]) + " · " + t(NAMES[name][1], name) + " · " + site(t, d["site"])
    url, files = links(d, anchor["id"])
    stats = {
        k: d[k] for k in ("project", "site", "source_url", "x", "y", "unmeasured", "record_type")
    }
    stats.update({k: v for k, v in g.items() if k != "donors"}, anchor=anchor["id"], tables=files)

    def result(short, detail):
        r = dict(kind="Spatial co-detection", url=url, title=title, finding=detail, stats=stats)
        return title + " " + short, r

    if d["unmeasured"]:
        msg = t("面板未测量 ", "Panel missing ") + ", ".join(d["unmeasured"])
        return result(msg, msg + t("，无共同分母。", ". No jointly measured spots."))
    if g["design"] == "paired":
        n = j["n_pairs"]
        nstr = t(f"{n} 对", f"{n} pairs")
        direction = t("皮损减同一供者非皮损", "lesional minus nonlesional, matched by donor")
        counts = t(
            f"{j['up']}/{n} 人升高，{j['down']} 人降低，{j['tied']} 人持平",
            f"{j['up']}/{n} up, {j['down']} down, {j['tied']} unchanged",
        )
    else:
        nstr = t(
            f"病例 {j['n_case']} 人，对照 {j['n_ref']} 人", f"{j['n_case']} vs {j['n_ref']} donors"
        )
        direction = t("病例减独立对照", "cases minus independent controls")
        counts = t("按供者取组间中位数差", "difference between group medians of donor summaries")
    if g["weighting"] == "blocks":
        nstr += t("，按组织块", " by tissue block")
    short = delta(j["delta_pp"]) + t("，扣背景后 ", ", excess ") + delta(ex["delta_pp"])
    if s.mode.endswith("background"):
        short = (
            delta(j["delta_pp"])
            + t("，背景差 ", ", background Δ ")
            + delta(base["delta_pp"])
            + t("，超额差 ", ", excess Δ ")
            + delta(ex["delta_pp"])
        )
    detail = direction + " · " + nstr + " · " + counts
    detail += (
        t("。两侧中位数 ", ". Arm medians ")
        + fmt(j["case_median"])
        + "% / "
        + fmt(j["ref_median"])
        + "%"
    )
    detail += (
        t("。同点检出差 ", ". Same-spot difference ")
        + delta(j["delta_pp"])
        + t("，边际乘积差 ", ", marginal product Δ ")
        + delta(base["delta_pp"])
        + t("，超额差 ", ", excess Δ ")
        + delta(ex["delta_pp"])
        + t(" 个百分点", " pp")
    )
    if s.mode.endswith("leave"):

        def span(k):
            return delta(k["leave_one_low_pp"]) + t(" 至 ", " to ") + delta(k["leave_one_high_pp"])

        short = span(j) + t("，扣背景后 ", ", excess ") + span(ex)
        detail += t("。逐人剔除后 ", ". Leave-one-donor-out ") + short + t(" 个百分点", " pp")
    spots = sum(side["joint_included_spots"] for side in g["counts"].values())
    retained = sum(side["joint_included_records"] for side in g["counts"].values())
    detail += t(
        f"。纳入 {retained} 条记录，共 {spots:,} 个共同测量位点。",
        f". Includes {retained} records and {spots:,} jointly measured spots.",
    )
    return result("(" + nstr + ") " + short, detail)


def record(t, s, d, sp):
    sid = s.sid
    section = next(a for a in d["sections"] if a["id"] == sid)
    url, files = links(d, sid, s.row)
    position = None
    title = label(d["project"]) + " · " + sid + " · " + section["condition"]
    status = {
        "unpaired": t("供者未配对", "unpaired donor"),
        "outside_contrast": t("未纳入供者比较", "outside the donor contrast"),
    }.get(section["status"])
    detail = t("供者 ", "Donor ") + section["donor"] + " · " + section["source"]
    if status:
        detail += " · " + status
    if d["unmeasured"]:
        short = (
            t("面板未测量 ", "Panel missing ")
            + ", ".join(d["unmeasured"])
            + t("，无共同分母。", ". No joint denominator.")
        )
    else:
        n = section["n_spots"]
        short = (
            t("同点检出 ", "Co-detected at ") + f"{section['both']}/{n}" + t(" 个位点", " spots")
        )
        short += (
            f" ({fmt(section['joint_pct'])}%)"
            + t("，边际乘积 ", ", marginal product ")
            + fmt(section["marginal_product_pct"])
            + "%"
        )
        short += (
            t("，减去背景后 ", ", excess ") + delta(section["excess_pp"]) + t(" 个百分点。", " pp.")
        )
        detail += (
            t("。仅 ", ". Only ")
            + f"{d['x']} {section['x_only']}"
            + t("，仅 ", ", only ")
            + f"{d['y']} {section['y_only']}"
            + t("，均未检出 ", ", neither ")
            + str(section["neither"])
        )
        if s.row is not None:
            m = points.record(sp, sid, *s.genes)
            if not (m["n_spots"] == n and m["bins"]["both"] == section["both"]):
                raise SourceError
            u, v, x, y = m["positions"][s.row - 1]
            state = points.STATES[int(x > 0) + 2 * int(y > 0)]
            position = dict(
                spot_row=s.row,
                x_coord=u,
                y_coord=v,
                x_count=x,
                y_count=y,
                detection=state,
                coordinate_system=m["coordinate_system"],
            )
            value = (
                t("均未检出", "neither")
                if state == "neither"
                else t("两者均检出", "both detected")
                if state == "both"
                else t("仅检出 ", "only ") + (d["x"] if state == "x_only" else d["y"])
            )
            short = (
                t(f"第 {s.row} 个位点", f"Spot {s.row}")
                + f" ({u:.4g}, {v:.4g}) · {d['x']} {x} · {d['y']} {y} · "
                + value
                + t("。整条记录中", ". Across the record, ")
                + short
            )
    if status:
        short += " " + status
    stats = {
        k: d[k] for k in ("project", "site", "source_url", "x", "y", "unmeasured", "record_type")
    }
    stats.update(anchor=sid, section=section, point=position, tables=files)
    return title + " · " + short, dict(
        kind="Spatial record", title=title, url=url, stats=stats, finding=short + " " + detail
    )


def answer(a, q, h, s, online, emit):
    import spatial_service30 as sp, molecule292

    zh = bool(re.search("[\u4e00-\u9fff]", q))
    t = lambda cn, en: cn if zh else en
    studies, _, _ = registry()
    projects = list(dict.fromkeys(p for p, n in s.targets))
    dx = list(dict.fromkeys(NAMES[n][0] for p, n in s.targets if n))
    ctx = dict(
        genes=list(s.genes),
        diseases=dx,
        accessions=[label(p) for p in projects],
        sites=list(dict.fromkeys(studies[p]["site"] for p in projects)),
        zh=zh,
        origin=s.origin,
    )
    x, y = s.genes
    info = dict(x=x, y=y, mode=s.mode, unit="Spatial spot", projects=projects)

    def finish(msg, records=(), follow=""):
        out = molecule292.answer(
            a,
            q,
            h,
            ctx,
            "spatial same-spot detection",
            403,
            False,
            emit,
            msg,
            list(records),
            follow=follow,
            extra={"spot403": info},
        )
        if len(records) > 4:
            out["result"]["evidence"] = [
                dict(id=r["id"], label=r["title"], url=r["url"], text=r["finding"]) for r in records
            ]
        if online and records:
            from research68 import search

            names = " ".join(dict.fromkeys(n for p, n in s.targets if n))
            out["literature"] = search(f"{names} spatial transcriptomics {x} {y}", 5)
            for j, r in enumerate(out["literature"]["items"], 1):
                r["id"] = "W" + str(j)
        return out

    if s.issue:
        info.update(issue=s.issue)
        return finish(
            {
                "scope": t(
                    "这组研究和疾病没有对应的同点比较。请指定疾病全称或一条空间记录。",
                    "No matching study and disease contrast. Specify a disease name or spatial record.",
                ),
                "control": t(
                    "皮肤队列比较同一供者的皮损与非皮损，健康皮肤未纳入配对。",
                    "Skin studies compare lesional and nonlesional tissue from the same donor. Healthy skin was excluded.",
                ),
                "record": t(
                    "位点编号只在单条记录内有效，请指定记录编号。",
                    "Spot rows are local to a record. Specify the record ID.",
                ),
                "block": t(
                    "仅 GSE174647 脑皮质有可核实的组织块分组。",
                    "Only GSE174647 cortex has verified tissue blocks.",
                ),
                "ad": t("请用 AtD 指定特应性皮炎。", "Use AtD for atopic dermatitis."),
            }[s.issue]
        )
    if s.sid and s.row is not None:
        n = studies[projects[0]]["records"][s.sid]["n"]
        if not 1 <= s.row <= n:
            info.update(issue="range")
            return finish(
                t(f"{s.sid} 的位点编号为 1–{n}。", f"Spot rows in {s.sid} run from 1 to {n}.")
            )
    results = []
    try:
        for p in projects:
            d = spacepair394.query(sp, s.sid or min(studies[p]["records"]), x, y)
            info.update(method=d["method"], rules=d["rules"])
            if s.sid:
                results.append(record(t, s, d, sp))
            else:
                results.extend(summary(t, s, d, n) for z, n in s.targets if z == p)
    except (SourceError, OSError, EOFError):
        info.update(issue="source")
        return finish(
            t(
                "当前无法核实空间计数或供者对应记录。",
                "Spatial counts or donor links could not be verified.",
            )
        )
    parts, records = zip(*results)
    title = x + " + " + y + " · "
    paired = any(studies[p]["paired"] for p in projects)
    independent = any(not studies[p]["paired"] for p in projects)
    if s.sid:
        msg = title + parts[0]
        follow = (
            t("回到供者比较呢？", "Back to the donor comparison?")
            if records[0]["stats"]["section"]["comparison"]
            else ""
        )
    else:
        desc = t("同点检出率差异", "Same-spot detection differences")
        if s.mode.endswith("leave"):
            desc = t("逐人剔除后的范围", "Leave-one-donor-out range")
        if s.mode.endswith("test"):
            desc = t(
                "仅描述同点检出率差异，未作显著性检验",
                "Descriptive same-spot differences, no significance test",
            )
        if s.mode.endswith("pool"):
            desc = t(
                "按研究分别报告同点检出率差异", "Same-spot differences by study, without pooling"
            )
        contrasts = []
        if paired:
            contrasts.append(t("皮损减同人非皮损", "lesional minus matched nonlesional"))
        if independent:
            contrasts.append(t("病例减独立对照", "cases minus independent controls"))
        msg = (
            title
            + desc
            + t("（", " (")
            + " / ".join(contrasts)
            + t("，百分点）。", ", pp). ")
            + t("。", ". ").join(parts)
            + t("。", ".")
        )
        if s.mode.endswith("leave"):
            follow = t("回到主分析呢？", "Back to the primary comparison?")
        else:
            follow = t("逐一剔除供者后呢？", "Leave one donor out?")
    if (
        len(records) == 2
        and not s.sid
        and s.mode in ("compare", "background")
        and records[0]["stats"]["name"] == records[1]["stats"]["name"]
    ):
        joint = [r["stats"]["metrics"]["joint_pct"]["delta_pp"] for r in records]
        extra = [r["stats"]["metrics"]["excess_pp"]["delta_pp"] for r in records]
        if all(v is not None for v in joint + extra):
            if joint[0] * joint[1] < 0:
                msg = (
                    t(
                        "两项研究的同点检出率差异方向相反。",
                        "Same-spot detection changed in opposite directions in the two studies. ",
                    )
                    + msg
                )
            elif min(joint) > 0 and extra[0] * extra[1] < 0:
                msg = (
                    t(
                        "两项研究的同点检出率均升高，但扣除边际背景后的变化方向不一致。",
                        "Same-spot detection rose in both studies, but excess over the marginal baseline changed in opposite directions. ",
                    )
                    + msg
                )
    if any(not r["stats"]["unmeasured"] for r in records):
        if not s.sid:
            msg += t(
                "每条记录先减去两个边际检出率的乘积，再按供者汇总。",
                " Excess subtracts the product of detection rates per record before donor summaries.",
            )
        msg += t(
            "同一空间位点可含多个细胞，不能据此判定同一细胞共表达。",
            " A spatial spot may contain several cells, so joint detection cannot establish same-cell expression.",
        )
    else:
        follow = ""
    return finish(msg, records, follow)
