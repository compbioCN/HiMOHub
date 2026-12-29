"""Bounded local context for public comparisons. No expression/sample vectors or network requests."""

from collections import OrderedDict
from dataclasses import dataclass
from math import isfinite
from secrets import token_hex
import logging, sys, threading, time
import numpy as np
import replay72, study72

log = logging.getLogger("HiMOHub")
LIBRARIES = {
    "bp": "GO biological process",
    "cc": "GO cellular component",
    "mf": "GO molecular function",
    "reactome": "Reactome",
    "kegg": "KEGG MEDICUS",
    "hallmark": "Hallmark",
    "tf": "ChEA human TF targets",
}
TTL = 1800
LIMIT = 64 * 1024**2


@dataclass
class Snapshot:
    meta: dict
    data: np.ndarray
    names: str
    ora: dict
    size: int
    key: tuple
    until: float = 0
    aliases: str = ""


def enrichment(obj):
    if not obj or obj.get("library") not in LIBRARIES:
        return {}
    d = {
        k: obj[k]
        for k in ("library", "background", "up_n", "down_n", "tested", "conflicts")
        if k in obj
    }
    for side in ("up", "down"):
        hits = [r for r in obj[side] if r["q"] < 0.05]
        d[side] = len(hits)
        d["_" + side] = tuple((r["term"], float(r["q"]), r["genes"]) for r in hits)
        if hits:
            h = min(hits, key=lambda r: (r["q"], r["p"]))
            d[side + "_term"] = h["term"]
            d[side + "_q"] = h["q"]
    return d


def enrichment_bytes(d):
    # Include retained hit lists in the LRU limit, even when the source object is cached.
    return 4096 + sum(
        256 + sys.getsizeof(term) + sys.getsizeof(genes)
        for side in ("_up", "_down")
        for term, _, genes in d.get(side, ())
    )


def identity(kind, args):
    return (
        kind,
        tuple(sorted((k, v) for k, v in args.items() if k not in ("view", "library") and v)),
    )


class Registry:
    def __init__(self, engine, cat, service, matrix, details):
        self.lock = threading.Lock()
        self.items = OrderedDict()
        self.by_id = {t["idx"]: t for t in cat["rows"]}
        self.by_study = {t["sc"]: t for t in cat["rows"] if t.get("sc") is not None}
        self.old = engine.views71
        self.service = service
        self.details = details
        self.threshold = matrix.svc.threshold63
        self.used = 0

    def add(self, item):
        token = token_hex(16)
        item.until = time.monotonic() + TTL
        with self.lock:
            self.items[token] = item
            self.used += item.size
            while self.used > LIMIT or len(self.items) > 128:
                self.used -= self.items.popitem(last=False)[1].size
        return token

    def get(self, token):
        with self.lock:
            item = self.items.get(token)
            if item is not None:
                if item.until <= time.monotonic():
                    self.used -= self.items.pop(token).size
                    return
                self.items.move_to_end(token)
                item.until = time.monotonic() + TTL
                return item

    def matrix_meta(self, d, z):
        rec = self.by_id[int(d["idx"])]
        meta = z["summary"]
        method = meta.get("method") or ("Paired t test" if meta["paired"] else "Welch t test")
        unit = meta.get("unit") or ("measurements" if meta.get("missingDonor") else "donors")
        label = (
            "gene"
            if z.get("level") == "gene"
            else "probe"
            if z.get("level") == "probe"
            else "taxon"
            if rec["assay"] == "16S"
            else "feature"
        )
        tally = z.get("tally") or {}
        return dict(
            project=rec["project"],
            study=rec["title"],
            assay=rec["assay"],
            feature=label,
            method=method,
            caption="",
            tissue={"GEO/GSE130563": "rectus abdominis muscle", "GSA/CRA003232": "stool"}.get(
                rec["project"], ""
            ),
            group1=meta["first"],
            group2=meta["second"],
            n1=meta["n1"],
            n2=meta["n2"],
            materials=self.details.get(str(rec["idx"]), {}).get("tissue", ""),
            group_field=d.get("field", ""),
            collapsed=meta.get("collapsed"),
            columns1=meta.get("columns1"),
            columns2=meta.get("columns2"),
            unit=unit,
            paired=meta["paired"],
            unknown=meta.get("missingDonor", 0),
            scale=z["unit"],
            design=meta.get("note", ""),
            url=replay72.url(d),
            tally=tally,
            requested=z.get("requested"),
            subset=bool(d.get("rows")),
        )

    def study_meta(self, d, z):
        study = int(d["id"])
        source = self.by_study[study]
        fit = z["mode"] == "model"
        if fit:
            model = self.old.models[d["model"]]
            first, second = z["case"], z["ref"]
            label = model["label"]
            paired = model["paired"]
            tissue = model["tissue"]
        else:
            names = self.service.service42.registry[study]["fields"][d["by"]]["labels"]
            first, second = names[int(d["a"])], names[int(d["b"])]
            if d.get("reverse") == "1":
                first, second = second, first
            label = "All annotated profiles"
            if d.get("population"):
                name, index = d["population"].split(":")
                label = (
                    {
                        "local": "Project cell type",
                        "lineage": "Atlas cell type",
                        "subtype": "Atlas subtype",
                    }.get(name, name)
                    + " · "
                    + self.service.sc.info(study)["fields"][name][int(index)]["label"]
                )
            paired = z["mode"] == "paired"
            tissue = ""
        desc = z["mode"] == "descriptive"
        design = z.get("design", {})
        return dict(
            project=source["project"],
            study=source["title"],
            assay=source["assay"],
            feature="gene",
            group1=first,
            group2=second,
            n1=z["n1"],
            n2=z["n2"],
            paired=paired,
            profiles=z.get("profiles"),
            caption=label,
            tissue=tissue,
            materials=self.details.get(str(source["idx"]), {}).get("tissue", ""),
            group_field=d.get("by", ""),
            unit=design.get("unit", "profiles") if desc else "donors",
            method="Donor pseudobulk · TMM · limma-voom"
            if fit
            else "Descriptive"
            if desc
            else "Paired t test"
            if paired
            else "Welch t test",
            descriptive=desc,
            scale="log₂ FC" if fit else "Δ log expression",
            url=study72.link(d),
            donors=design.get("donors"),
            reason=design.get("reason"),
        )

    def attach(self, kind, d, z):
        if not isinstance(z, dict):
            return z
        view = d.get("view", "")
        if kind == "matrix" and (
            view not in ("compare", "enrich") or d.get("field") == "Custom columns"
        ):
            return z
        if kind == "study" and view not in ("", "genes", "enrichment"):
            return z
        key = identity(kind, d)
        if view in ("enrich", "enrichment"):
            ora = enrichment(z)
            if not ora:
                return z
            size = enrichment_bytes(ora)
            if size > LIMIT:
                return z
            return dict(z, source72=self.add(Snapshot({}, None, "", ora, size, key)))
        if not z.get("rows"):
            return z
        meta = self.matrix_meta(d, z) if kind == "matrix" else self.study_meta(d, z)
        if not meta.get("url"):
            return z
        rows = z["rows"]
        meta.update(total=int(z.get("total", len(rows))), size=len(rows))
        # Retain only per-feature summary statistics from this completed request.
        stats = np.asarray(
            [(r.get("effect"), r.get("p"), r.get("q"), r.get("lo"), r.get("hi")) for r in rows],
            dtype="d",
        )
        probe = meta["feature"] == "probe"
        names = "\n".join(
            str((r.get("feature") if probe else r.get("gene")) or r.get("feature") or "").replace(
                "\n", " "
            )[:160]
            for r in rows
        )
        ora = enrichment(z.get("ora"))
        aliases = (
            "\n".join(str(r.get("gene") or "").replace("\n", " ")[:100] for r in rows)
            if probe
            else ""
        )
        size = (
            sys.getsizeof(aliases)
            + stats.nbytes
            + sys.getsizeof(names)
            + 16384
            + enrichment_bytes(ora)
        )
        if size > LIMIT:
            return z
        token = self.add(Snapshot(meta, stats, names, ora, size, key, aliases=aliases))
        return dict(
            z,
            view72=dict(
                token=token,
                project=meta["project"].split("/")[-1],
                caption=meta["caption"],
                url=meta["url"],
            ),
        )

    def capture(self, kind, d, z):
        try:
            return self.attach(kind, d, z)
        except (KeyError, TypeError, IndexError, ValueError, AttributeError, OverflowError) as exc:
            log.warning("Comparison without assistant context (%s, %s)", kind, type(exc).__name__)
            return z

    def counts(self, item, cutoff):
        x = item.data
        show = np.isfinite(x[:, 0]) & (x[:, 1] >= 0) & (x[:, 1] <= 1)
        rp = show & (x[:, 1] < cutoff)
        bq = show & (x[:, 2] >= 0) & (x[:, 2] < cutoff)
        p, q = int(rp.sum()), int(bq.sum())
        total = item.meta["total"]
        if total != len(x):
            tally = item.meta.get("tally", {})
            if cutoff != 0.05:
                tally = (
                    self.threshold.query(dict(token=tally["token"], cutoff=cutoff))
                    if tally.get("token")
                    else {}
                )
            if tally.get("total") == total:
                p, q = int(tally["p"]), int(tally["q"])
            else:
                return None, rp, bq
        return (total, p, q), rp, bq
