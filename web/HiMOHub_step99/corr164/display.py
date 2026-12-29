"""Keep precision at the limits of the displayed correlation scale."""

from functools import wraps
import agent70, labels124


def display(value):
    return str(value) if 0.995 <= abs(value) < 1 or 0 < abs(value) < 0.005 else f"{value:.2f}"


def install(focused):
    original = focused.specific
    if getattr(original, "precision164", False):
        return

    @wraps(original)
    def specific(q, p, kinds, reply, fact, local, t, join, loc):
        rows = kinds.get("Coexpression", ())
        if rows and focused.is_pair(q, p) and not p["spatial"]:
            statements = []
            for row in rows:
                x = row["r"]
                if x is None:
                    continue
                unit = (
                    t("个项目的平均表达量", "project means")
                    if row["unit"] == "projects"
                    else t("条表达谱", "profiles")
                )
                first, second = p["genes"]
                value = display(x)
                if row["unit"] == "projects":
                    title = row["title"]
                    statements.append(
                        t(
                            f"{title}。按 {row['n']} 个项目的平均表达量计算，{first} 与 {second} 的 Pearson 相关系数为 {value}。",
                            f"{title} · Pearson r for {first} and {second} was {value} across {row['n']} project means.",
                        )
                    )
                    continue
                statements.append(
                    t(
                        f"{local(row['title'])}中，按 {row['n']:,} {unit}计算，{first} 与 {second} 的 Pearson 相关系数为 {value}。",
                        f"In {row['title']}, Pearson r for {first} and {second} was {value} across {row['n']:,} {unit}.",
                    )
                )
            if statements:
                return reply(
                    " ".join(statements),
                    map(fact, rows),
                    t(
                        "按细胞类型分层复核，排除细胞比例变化的影响。",
                        "Check the correlation within lineages to assess the influence of cellular composition.",
                    ),
                )
        return original(q, p, kinds, reply, fact, local, t, join, loc)

    specific.precision164 = True
    focused.specific = specific
    yield_rows = focused.extra

    @wraps(yield_rows)
    def extra(a, q, p):
        for row in yield_rows(a, q, p):
            if row["kind"] == "Coexpression" and row.get("r") is not None:
                if row.get("unit") == "projects" and (
                    p.get("diseases") or getattr(p, "tissues", None)
                ):
                    if p["zh"]:
                        names = {
                            **agent70.ZH_SITE,
                            **labels124.ZH,
                            "All profiles": "全部细胞和细胞核",
                            "Colon": "结肠",
                            "Ileum": "回肠",
                        }
                        row["title"] = "按项目标签筛选 · " + " · ".join(
                            names.get(part, part) for part in row["title"].split(" · ")
                        )
                    else:
                        row["title"] = "Projects tagged for " + row["title"]
                value = row["r"]
                if 0.995 <= abs(value) < 1 or 0 < abs(value) < 0.005:
                    row["finding"] = (
                        row["finding"].split("Pearson r = ")[0] + "Pearson r = " + display(value)
                    )
            yield row

    focused.extra = extra
