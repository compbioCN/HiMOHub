"""Read-only tool server. Deterministic dispatch only. This module does not call a language model."""

from pathlib import Path
import re, sqlite3, json, sys, statistics
from scipy.stats import t

DB = Path(__file__).resolve().parent / "release/evidence.sqlite"


class Hub:
    def __init__(self, db=DB):
        self.c = sqlite3.connect(db.as_uri() + "?mode=ro", uri=True)
        self.c.row_factory = sqlite3.Row
        self.c.execute("PRAGMA query_only=ON")
        self.ver = self.c.execute("SELECT digest FROM version").fetchone()[0]
        self.tables = {d["name"]: dict(d) for d in self.c.execute("SELECT * FROM provenance")}

    def close(self):
        self.c.close()

    def call(self, route, args):
        args = list(args)
        answer = dict(
            route=route,
            arguments=args,
            status="ok",
            value=None,
            sources=[],
            evidence=[],
            release=self.ver,
            inputs=[],
        )

        def query(stmt, params, *names):
            for name in names:
                if self.tables[name] not in answer["inputs"]:
                    answer["inputs"].append(self.tables[name])
            return [dict(r) for r in self.c.execute(stmt, params)]

        def send(val=None, rows=(), st="ok", sources=None):
            answer.update(
                value=val,
                evidence=list(rows),
                status=st,
                sources=sorted(
                    set(
                        sources
                        if sources is not None
                        else (r["project"] for r in rows if "project" in r)
                    )
                ),
            )
            return answer

        if route == "source":
            rows = query(
                'select * from effects where module=? collate nocase and split="discovery"',
                args,
                "effects",
            )
            if rows:
                return send(rows[0]["project"], rows)
        elif route == "pairs":
            rows = query("select * from pairs where model=? collate nocase", args, "pairs")
            if rows:
                r = rows[0]
                if len(rows) > 1 or r["unit"] != "patient_pair" or r["n"] != r["n0"]:
                    return send(None, rows, "unconfirmed")
                return send([r["n"], r["visit"], r["drug"]], rows)
        elif route == "effect":
            m, a = args
            rows = query(
                "select e.*,c.contrast,c.group1,c.group0,c.covariates from effects e join contexts c using(idx) where module=? collate nocase and e.project=?",
                (m, "GEO/" + a.upper()),
                "effects",
                "contexts",
            )
            if len(rows) == 1:
                r = rows[0]
                return send([r["effect"], r["lo"], r["hi"]], rows)
            if len(rows) > 1:
                return send(None, rows, "ambiguous")
            rows = query(
                "select * from coverage where module=? collate nocase and project=?",
                (m, "GEO/" + a.upper()),
                "coverage",
            )
            if rows:
                return send(
                    None, rows, "undercovered" if rows[0]["coverage"] < 0.8 else "unconfirmed"
                )
        elif route in ["opposite", "omit", "mean", "transfer"]:
            rows = query(
                "select * from effects where module=? collate nocase order by project",
                args[:1],
                "effects",
            )
            train = [r for r in rows if r["split"] == "discovery"]
            hold = [r for r in rows if r["split"] != "discovery"]
            if len(train) != 1:
                return send(st="absent")
            if route == "transfer":
                return send(len(rows), rows)
            if not hold:
                return send(st="no_test")
            if route == "opposite":
                return send(
                    [r["project"] for r in hold if r["effect"] * train[0]["effect"] < 0], rows
                )
            if route == "omit":
                left = [r for r in hold if r["project"] != "GEO/" + args[1].upper()]
                if len(left) != len(hold) - 1:
                    return send(st="invalid_omission")
                hold = left
            if len(hold) < 2:
                return send(st="insufficient_sources")
            est = [r["effect"] for r in hold]
            k = len(est)
            mid = statistics.fmean(est)
            half = float(t.ppf(0.975, k - 1)) * statistics.stdev(est) / k**0.5
            return send([k, mid, mid - half, mid + half], hold)
        elif route == "lineage":
            rows = query(
                "select * from clusters where lineage=? collate nocase order by n desc",
                args,
                "clusters",
            )
            if rows:
                return send(sum(r["n"] for r in rows), rows, sources=["ReferenceAtlas/analysis_clusters"])
        elif route == "disease":
            rows = query(
                "select * from registry where disease_id=? order by project", args, "registry"
            )
            if rows:
                return send(len(set(r["project"] for r in rows)), rows)
        elif route == "project":
            rows = query("select * from registry where project=? collate nocase", args, "registry")
            if rows:
                return send(len(rows), rows)
        elif route == "marker":
            rows = query(
                "select w.*,t.project,t.q_two from weights w join tests t using(module) where gene=? collate nocase order by module",
                args,
                "weights",
                "tests",
            )
            if rows:
                return send(len(rows), rows)
        elif route == "spatial":
            rows = query("select * from spatial where gene=? collate nocase", args, "spatial")
            if rows:
                return send(
                    len(rows), rows, sources=[rows[0]["project_Xenium"], rows[0]["project_DSP"]]
                )
        elif route == "protein":
            rows = query(
                "select * from protein where assay=? collate nocase order by endpoint",
                args,
                "protein",
            )
            if rows:
                return send(len(rows), rows, sources=["cohort_design/ibdome_serum.tsv"])
        elif route == "qpcr":
            rows = query("select * from qpcr where gene=? collate nocase", args, "qpcr")
            if rows:
                return send(len(rows), rows, sources=["GEO/GSE193174"])
        elif route == "catalog":
            return send(len(self.tables), list(self.tables.values()))
        else:
            return send(st="unsupported")
        return send(st="absent")

    def ask(self, text, profile="full"):
        route, params = parse(text, literal=profile == "literal")
        if (profile in ["lookup", "search"] and route == "omit") or (
            profile == "lookup" and route == "opposite"
        ):
            route = "unsupported"
        return self.call(route, params)


def parse(text, literal=False):
    q = " ".join(text.strip().rstrip("?.").split())
    n = r"(\d{4}_[A-Za-z][A-Za-z_]*_\d+)"
    g = r"(GSE\d+)"
    b = r"([AB]\d+)"
    direct = [
        ("source", r"source for " + n),
        ("pairs", r"pairs in " + b),
        ("effect", r"effect of " + n + " in " + g),
        ("opposite", r"opposite effects for " + n),
        ("omit", r"recompute " + n + " without " + g),
        ("mean", r"mean " + n),
        ("transfer", r"transfer " + n),
        ("catalog", "catalog"),
    ]
    direct += [
        (x, x + r" ([A-Za-z0-9_.\-/]+)")
        for x in ["lineage", "disease", "marker", "project", "spatial", "protein", "qpcr"]
    ]
    if not literal:
        direct.extend(
            [
                (
                    "source",
                    r"(?:find |give |show )?(?:the )?(?:discovery|training) (?:accession|source|study|project) (?:of|for) "
                    + n,
                ),
                ("source", r"which (?:project|study) trained " + n),
                (
                    "pairs",
                    r"(?:how many|give the|number of) (?:matched pairs|patient pairs|paired patients|paired sample count) (?:for|in) "
                    + b,
                ),
                ("pairs", r"how many patients were paired in " + b),
                (
                    "effect",
                    r"(?:report the |give the |what is the )?(?:effect and interval|95% ci|case difference|estimate|effect) (?:for |of )?"
                    + n
                    + r" (?:in|at|from) "
                    + g,
                ),
                (
                    "opposite",
                    r"(?:counterexamples to|find (?:sign|direction) reversals in|which studies disagree with|list projects with the opposite sign for) "
                    + n,
                ),
                ("omit", r"(?:what is the )?mean for " + n + " excluding " + g),
                (
                    "omit",
                    r"(?:leave out|drop|omit) "
                    + g
                    + r" (?:from|for|and summarize) "
                    + n
                    + r"(?: and (?:average the rest|recalculate))?",
                ),
            ]
        )
    for kind, fmt in direct:
        found = re.fullmatch(fmt, q, flags=re.I)
        if found:
            args = found.groups()
            if kind == "omit" and args[0].upper().startswith("GSE"):
                args = args[::-1]
            return kind, args
    return "unsupported", ()


if __name__ == "__main__":
    hub = Hub()
    try:
        print(
            json.dumps(
                hub.ask(" ".join(sys.argv[1:])), indent=2, ensure_ascii=False, allow_nan=False
            )
        )
    finally:
        hub.close()
