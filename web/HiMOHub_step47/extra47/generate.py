from pathlib import Path
import itertools, sys, csv, json, subprocess
import numpy as np
import more47 as ext

D = ext.ROOT
P = D.parent
G = P / "groups"
O = D / "release"
sys.path[:0] = [str(P.parent / "HiMOHub_step46"), str(G)]
sys.path.insert(0, str(P.parent / "HiMOHub_step30/portal31"))
import server31
import groups47, cached46, contrasts, design46
from cached46 import svc


def read(f):
    return json.loads(f.read_text())


def dump(f, data):
    f.write_text(json.dumps(data, ensure_ascii=False, allow_nan=False))


groups47.install(cached46)
overlay = {}
for name in ("linked", "link_geo", "link_misc"):
    f = P / name / "overlay.json"
    if f.exists():
        raw = read(f)
        assert not set(overlay) & raw.keys()
        overlay.update(raw)
dump(D / "reviewed.json", overlay)
ext.install(cached46)
for k, a, b in [("1842_s6876903bc", "1-3", "36-38"), ("1803_main", "1-70", "71-145")]:
    try:
        svc.design(svc.INDEX[k], dict(field=svc.MANUAL, a=a, b=b))
    except ValueError as err:
        assert any(word in str(err) for word in ["scale", "pool"])
    else:
        raise AssertionError(k)
ledger = read(G / "release/contrasts.json")
assert not set(overlay) & set(d["key"] for d in ledger)
labels = {r["key"]: r for r in csv.DictReader((G / "release/matrices.tsv").open(), delimiter="\t")}
checked = []
for key in overlay:
    r = svc.INDEX[key]
    lab = labels[key]
    print(key, lab["project"], flush=True)
    done = contrasts.process(key)
    wanted = 0
    for field, arms in r["fields"].items():
        for a, b in itertools.combinations(arms, 2):
            try:
                svc.design(r, dict(field=field, a=a, b=b))
            except ValueError:
                continue
            wanted += 1
    assert len(done) == wanted and wanted, (key, wanted, len(done))
    for d in done:
        x, y, m = svc.design(r, d)
        assert d["tested"] > 0
        d.update(
            project=lab["project"],
            assay=lab["assay"],
            design=design46.canonical(key, x, y, m["paired"]),
            unmatched=m["unmatched"],
            link=lab["open"].split(":8765")[-1],
            id=cached46.folder(key, d["field"], d["a"], d["b"]).name,
        )
        assert set(d) == set(ledger[0])
        q = dict(idx=d["idx"], key=key, field=d["field"], a=d["a"], b=d["b"], view="compare")
        live = cached46.query(q)
        back = cached46.query(dict(q, a=q["b"], b=q["a"]))
        assert (
            live["precomputed"]
            and live["hits"] == d["hits"]
            and live["total"] == back["total"] == d["tested"]
        )
        for v, w in zip(live["rows"], back["rows"]):
            assert (
                v["row"] == w["row"]
                and abs(v["effect"] + w["effect"]) < 1e-9
                and abs(v["lo"] + w["hi"]) < 1e-9
                and v["q"] == w["q"]
            )
        rows = live["rows"][:5]
        chk = svc.execute(dict(q, rows=",".join(str(v["row"]) for v in rows)))
        assert np.allclose([r["p"] for r in chk["rows"]], [r["p"] for r in rows])
        print(
            d["field"],
            d["a"],
            d["b"],
            d["n1"],
            d["n2"],
            d["paired"],
            d["tested"],
            d["hits"],
            flush=True,
        )
        checked.append(d)
        ledger.append(d)
dump(D / "added.json", checked)
ledger.sort(key=lambda r: (r["idx"], r["key"], r["field"], r["a"], r["b"]))
dump(O / "contrasts.json", ledger)
with (O / "contrasts.tsv").open("w") as f:
    wr = csv.DictWriter(f, fieldnames=list(ledger[0]), delimiter="\t", lineterminator="\n")
    wr.writeheader()
    wr.writerows(ledger)
n = len(ledger)
designs = len({d["design"] for d in ledger})
a = len({d["idx"] for d in ledger})
total = dict(
    pairs=n,
    projects=a,
    matrices=len({r["key"] for r in ledger}),
    designs=designs,
    tests=sum(r["tested"] for r in ledger),
    paired=sum(r["paired"] for r in ledger),
    unlinked=sum(bool(r["missing"]) for r in ledger),
    ora=sum(bool(r["ora_libs"]) for r in ledger),
)
print(total, flush=True)
dump(D / "totals.json", total)
