from shared import *
import concurrent.futures, shutil

tmp.mkdir(mode=0o700, exist_ok=True)
v = {r["file_id"]: r for r in rd(T / "manifest.tsv")}
f = {}
for k, x in cons():
    if "_derived" not in x["filename"]:
        f[x["file_id"]] = (x["filename"], x["sha256"])
for x in rd(P2 / "design/analyses.tsv"):
    f[x["file_id"]] = (x["filename"], "")


def copy(t):
    a, (name, expected) = t
    p = Path(v[a]["path"]) if a in v else S / "bulk/sources" / name
    z = tmp / a
    try:
        if not z.exists():
            file = z.with_suffix(".copy")
            shutil.copyfile(p, file)
            file.rename(z)
        sha = hashs(z)
        if expected:
            assert expected == sha
        print(a[:5], name, z.stat().st_size, flush=True)
        return dict(
            file_id=a,
            name=name,
            source=str(p),
            sha256=sha,
            size=z.stat().st_size,
            expected=expected,
        )
    except Exception as ex:
        print("HOLD", name, repr(ex))
        return None


with concurrent.futures.ThreadPoolExecutor(7) as ex:
    a = list(ex.map(copy, f.items()))
save("atlas/staged.tsv", [x for x in a if x])
print("OK", len(f), sum(x != None for x in a))
assert len(f) == 472 and all(a), "Missing or mismatched archived inputs. Check stage.log."
