from h5 import *


def redo(k):
    jobs = info(k)
    if not jobs:
        return
    for j in jobs:
        u = "h" + k[:12] + "r" + str(j[2])
        d = path / u
        if (d / "READY").exists():
            (d / "READY").rename(d / "REPLACING")
            with open("incoming/changed.txt", "a") as b:
                print(u, file=b)
        assert write(j)
    i = k[:12]
    c = json.loads((audit / (i + ".context")).read_text())
    (audit / (i + ".json")).write_text(json.dumps({**c, "status": "ready"}))
    print(i, "saved", len(jobs), c["selected"], flush=True)


if __name__ == "__main__":
    P = [
        k
        for k in O
        if (audit / (k[:12] + ".json")).exists()
        and (
            k.startswith(("03ae2c", "e4a43d", "a728d6"))
            or O[k]["project"].startswith(
                ("GEO/GSE204762", "GEO/GSE222374", "GEO/GSE233145", "HCA/c0518445")
            )
        )
    ]
    with mp.get_context("fork").Pool(8) as t:
        t.map(redo, P)
