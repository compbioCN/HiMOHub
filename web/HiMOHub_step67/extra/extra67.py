"""Install read-only project-level enrichment, regulatory and communication analyses."""

from pathlib import Path
import csv, sys, json, importlib.util
from functools import wraps

HERE = Path(__file__).resolve().parent
TF = HERE / "cellstate/data"


def _read(p):
    return json.loads(p.read_bytes())


def _status():
    with (HERE / "extra30/groups.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == 780
    if "version15" in sys.modules:
        items = {(r["id"], r["grouping"]): int(r["tf_signed"]) for r in rows}
        for r in sys.modules["version15"].tfa:
            values = {lv: items[str(r["id"]), lv] for lv in ("lineage", "subtype", "local")}
            r.update({k: str(v) for k, v in values.items()}, tf_scores=str(sum(values.values())))
    counts = {
        lv: sum(int(r["tf_signed"]) for r in rows if r["grouping"] == lv)
        for lv in ("lineage", "subtype", "local")
    }
    return dict(
        tf=len({r["id"] for r in rows if int(r["tf_signed"])}),
        tf_rows=sum(counts.values()),
        by_group=counts,
    )


def install():
    import service_ex31 as ex, static37, service_mx31 as mx
    from extra30 import extra_service30 as old
    from cellstate import service as cs

    if getattr(ex, "merged67", False):
        return
    assert ex.old is old
    sys.modules["extra_service30"] = old
    old.D = HERE / "extra30/data5"
    old.P = HERE
    ex.H = HERE / "extra31"
    ex.D = ex.H / "data"
    for fn in (
        old.study,
        old.ranked,
        old.lr,
        old.book,
        old.pairs,
        old.net,
        ex.small,
        ex.array,
        ex.sets,
        ex.factors,
        ex.cellchat,
        ex.info,
    ):
        fn.cache_clear()
    static37.networks = lambda i: ex.D / str(static37._study(i)) / "networks.pdf"
    previous_status = mx.status
    coverage = _read(ex.H / "coverage.json")
    assert len(coverage) == 260 and sum(v["profiles"] for v in coverage.values()) == 23031807
    mx.status = lambda: dict(previous_status(), sc=coverage)
    # Keep shared trajectory and profile endpoints intact. Isolate group-based reads.
    spec = importlib.util.spec_from_file_location("cellstate_extra67", cs.__file__)
    pooled = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pooled)
    pooled.DATA = TF
    status = _status()
    status["donor"] = _read(TF / "effects.json")
    verified = _read(TF.parent / "donors.ready.json")
    assert all(status["donor"][k] == verified[k] for k in ("models", "tests", "projects"))
    previous = cs.query

    @wraps(previous)
    def query(args):
        view = args.get("view", "info")
        if view in ("tf", "tf_de", "annotation"):
            return pooled.query(args)
        result = previous(args)
        if view == "status":
            return dict(result, **status)
        if view == "info":
            meta = pooled.query(args)
            return dict(result, tf=meta["tf"], tf_de=meta["tf_de"])
        return result

    cs.query = query
    ex.merged67 = True
