"""Fixed public models and exact screening rules, with no new hypothesis test."""

MODELS = ("atlas", "s362", "geo", "v2")
CHECKS = ("geo", "v2")
CUTOFF = 0.05
SCOPES = ("all", "primary_q")
CRITERIA = (
    "all",
    "both",
    "same",
    "opposite",
    "zero",
    "p",
    "q",
    "p_only",
    "both_p",
    "both_q",
    "missing",
    "atlas_only",
    "s362_only",
    "neither",
    "primary_q",
    "opposite_p",
    "opposite_q",
)
DIRECTIONS = ("all", "up", "down")
SUPPORT = (
    "all",
    "both",
    "same",
    "p",
    "q",
    "opposite",
    "missing",
    "geo_missing",
    "v2_missing",
    "geo_same",
    "geo_p",
    "geo_q",
    "v2_same",
    "v2_p",
    "v2_q",
)
ORDERS = ("atlas", "s362", "gene", "max_p", "max_q", "effect")
STAT = ("effect", "lo", "hi", "p", "q")
PAIRS = ("pairs_higher", "pairs_lower", "pairs_equal")
FLAGS = ("primary_q", "both_p", "both_q", "passes_p", "passes_q", "p_only")
BASIC = (
    "gene",
    "symbol",
    "tested_studies",
    "coverage",
    "direction",
    *FLAGS,
    "geo_support",
    "v2_support",
    "support",
)
FIELDS = ("status", "reason", "direction", *STAT, *PAIRS)
HEADER = (
    *BASIC,
    *(k + "_" + field for k in MODELS for field in FIELDS),
    "effect_unit",
    "ci",
    "p_method",
    "q_method",
    "design",
    "atlas_source",
    "s362_source",
    "atlas_site",
    "s362_site",
    "atlas_contrast",
    "s362_contrast",
    "atlas_url",
    "s362_url",
    "atlas_geo_url",
    "s362_geo_url",
    *(k + "_" + x for k in MODELS for x in ("model", "model_pairs", "bh_tests")),
    "sensitivity",
)
SOURCE_FIELDS = (
    "key",
    "source",
    "project",
    "id",
    "model_url",
    "source_url",
    "scope",
    "case",
    "ref",
    "site",
    "disease",
    "design",
    "unit",
    "donors",
    "profiles",
    "profiles_1",
    "profiles_2",
    "bh_tests",
    "scale",
    "ci_level",
    "tier",
    "method",
    "correction",
    "adjustment",
    "population",
)


def relation(a, b):
    if a["status"] != "tested" or b["status"] != "tested":
        return "untested"
    x, y = a["effect"], b["effect"]
    if x == 0 or y == 0:
        return "zero"
    if (x > 0) != (y > 0):
        return "opposite"
    return "up" if x > 0 else "down"


def support(atlas, checks):
    """Do all selected sensitivity fits agree in sign with the primary coefficient?"""
    if atlas["status"] != "tested":
        return "primary_untested"
    labels = [relation(atlas, x) for x in checks]
    if "untested" in labels:
        return "untested"
    if "opposite" in labels:
        return "opposite"
    if "zero" in labels:
        return "zero"
    if all(x["q"] < CUTOFF for x in checks):
        return "same_q"
    if all(x["p"] < CUTOFF for x in checks):
        return "same_p"
    return "same"


def classify(data):
    a, b = data["atlas"], data["s362"]
    hits = (a["status"] == "tested", b["status"] == "tested")
    seen = ("neither", "s362_only", "atlas_only", "both")[2 * hits[0] + hits[1]]
    direction = relation(a, b)
    nominal = all(hits) and max(a["p"], b["p"]) < CUTOFF
    corrected = all(hits) and max(a["q"], b["q"]) < CUTOFF
    same = direction in ("up", "down")
    primary = hits[0] and a["q"] < CUTOFF
    return dict(
        gene=a["gene"],
        symbol=a["symbol"],
        tested_studies=sum(hits),
        coverage=seen,
        direction=direction,
        primary_q=primary if hits[0] else None,
        both_p=nominal if all(hits) else None,
        both_q=corrected if all(hits) else None,
        passes_p=same and nominal if all(hits) else None,
        passes_q=same and corrected if all(hits) else None,
        p_only=same and nominal and not corrected if all(hits) else None,
        geo_support=support(a, [data["geo"]]),
        v2_support=support(a, [data["v2"]]),
        support=support(a, [data[k] for k in CHECKS]),
    )


def tags(info, data):
    """Independent selectors used for bitwise intersection of public gene sets."""
    yield "all"
    yield info["coverage"]
    if info["coverage"] != "both":
        yield "missing"
    if info["direction"] in ("up", "down"):
        yield "same"
        yield "same_" + info["direction"]
    elif info["direction"] in ("opposite", "zero"):
        yield info["direction"]
    for field in FLAGS:
        if info[field]:
            yield field.removeprefix("passes_")
    a = data["atlas"]
    if a["status"] == "tested" and a["effect"] != 0:
        yield "atlas_up" if a["effect"] > 0 else "atlas_down"
    for k in MODELS:
        row = data[k]
        if row["status"] == "tested":
            yield k + "_tested"
            if row["p"] < CUTOFF:
                yield k + "_p"
            if row["q"] < CUTOFF:
                yield k + "_q"
        else:
            yield k + "_" + row["reason"]
    if a["status"] == "tested":
        for key, variants in (("sens", CHECKS), ("sens_geo", ("geo",)), ("sens_v2", ("v2",))):
            state = info["support" if key == "sens" else variants[0] + "_support"]
            if state == "untested":
                yield key + "_missing"
            else:
                yield key + "_both"
            if state.startswith("same"):
                yield key + "_same"
                if state in ("same_q", "same_p"):
                    yield key + "_p"
                if state == "same_q":
                    yield key + "_q"
            if state in ("opposite", "zero"):
                yield key + "_" + state
