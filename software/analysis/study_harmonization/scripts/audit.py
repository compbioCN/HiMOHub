"""Release invariants and independent checks of multiplicity and direction."""

from base import *
import numpy as np, math

c = db(ROOT / "HiMOHub_atlas.sqlite")


def val(q):
    return c.execute(q).fetchone()[0]


out = {}


def bh(a):
    s = a.argsort()
    j = np.arange(1, len(a) + 1)
    v = a[s] * len(a) / j
    q = np.zeros_like(a)
    q[s] = np.minimum(1, np.minimum.accumulate(v[::-1])[::-1])
    return q


def check(rows, name):
    a = np.asarray(list(rows), float)
    assert len(a) > 0
    assert np.isfinite(a).all() and a.min() >= 0 and a.max() <= 1
    err = np.abs(bh(a[:, 0]) - a[:, 1]).max()
    assert err < 1e-8, (name, err)
    return float(err)


for t, k, p, cond in [
    ("program", "bh", "p", "1"),
    ("recurrent", "p_bh", "p", "1"),
    ("transfer", "bh", "p", "1"),
    ("cpg_pair", "bh", "p", "1"),
    ("ibd_check", "bh", "p", "1"),
    ("controlled", "q", "p", "1"),
    ("fine_composition", "global_bh", "p", "status='ok'"),
    ("adt", "global_fdr", "p", "1"),
]:
    out[t] = check(c.execute("select " + p + "," + k + " from " + t + " where " + cond), t)
units = 0
total = 0
maximum = 0
for r in c.execute("""select c.id,c.category,c.contrast from comparison c join batch_key b using(id)
 where b.batch='study_harmonization' and c.category in ('fine','single','bulk_final','methyl')"""):
    pairs = list(c.execute("select p,fdr from measurement where id=?", (r["id"],)))
    maximum = max(maximum, check(pairs, tuple(r)))
    units += 1
    total += len(pairs)
out.update(recomputed_models=units, feature_tests=total, max_abs_error=maximum)
signs = {r["gene"]: r["direction"] for r in c.execute("select *from transfer")}
keys = list(
    json.loads(Path("analysis/transfer_design.json").read_text())["system_choices"].values()
)
for t in c.execute("select *from transfer"):
    v = []
    for x in c.execute("select * from transfer_source where gene=?", (t["gene"],)):
        if x["contrast"] in keys:
            v.append(x["p"] / 2 if signs[t["gene"]] * x["effect"] > 0 else 1 - x["p"] / 2)
    assert len(v) == t["systems"] and math.isclose(
        min(1, sorted(v)[1] * (len(v) - 1)), t["p"], rel_tol=1e-11
    )
for t in c.execute("select *from ibd_check where bh<0.05"):
    assert t["discovery"] * t["replication"] > 0
assert (
    val("select count(*)from projects where keys>0")
    == val("select count(distinct project)from comparison")
    == 510
)
assert val("select sum(keys) from projects") == 1170
assert val("select count(*)from traits where usable=1") == 947
assert val("select count(*)from traits where windows=0 and coordinates>0") == 0
assert val("select sum(windows) from traits") == val("select count(*)from gwas") == 95626
assert not c.execute("pragma foreign_key_check").fetchall()
assert val("pragma integrity_check") == "ok"
assert val("select count(*)from measurement") == 14760173
assert (
    val(
        "select count(*) from cell_readout where fraction_n1 is null and pattern!='fraction_unavailable'"
    )
    == 0
)
assert val("select count(*) from comparison where id not in (select id from measurement)") == 0
assert val("select count(*) from sc_summary") == 94
out["status"] = "PASS"
Path("logs/audit.json").write_text(json.dumps(out, indent=2))
print(out)
