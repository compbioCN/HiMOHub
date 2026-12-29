from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "technical"))
from other import *

ms = [x["project"] for x in read(ROOT.parent / "technical" / "other_project_keys.tsv")]
os.chdir(ROOT)
C = ROOT / ".tmp"
C.mkdir(exist_ok=True)
targets = [18, 19, 20, 22, 23, 24, 0, 3, 4, 1, 2, 5]
selected = sorted(
    [f for f, x in fs.items() if any(ms[i] in x["project"].split("|") for i in targets)],
    key=lambda f: (
        min(
            targets.index(ms.index(j))
            for j in fs[f]["project"].split("|")
            if j in ms and ms.index(j) in targets
        ),
        int(mf[f]["expected_bytes"]),
    ),
)


def copy(f):
    p = C / f
    if p.exists():
        return
    x = mf[f]
    src = Path(x["path"])
    if (cache / f).exists():
        src = cache / f
    with tempfile.NamedTemporaryFile(dir=C, delete=False) as h:
        with src.open("rb") as g:
            shutil.copyfileobj(g, h, 2**22)
    assert Path(h.name).stat().st_size == int(x["expected_bytes"])
    os.replace(h.name, p)


if __name__ == "__main__":
    for i in targets:
        print(
            i,
            ms[i],
            len([f for f in selected if ms[i] in fs[f]["project"].split("|")]),
            sum(
                int(mf[f]["expected_bytes"])
                for f in selected
                if ms[i] in fs[f]["project"].split("|")
            )
            / 1e9,
        )
    with ThreadPoolExecutor(5) as pool:
        for i, v in enumerate(pool.map(copy, selected)):
            if i % 10 == 0:
                print(i, time.asctime())
