from pathlib import Path
import json, os, numpy as np

HERE = Path(__file__).resolve().parent
P = HERE.parents[1] / "HiMOHub_step14" / "perstudy"
DATA = HERE / "data"
studies = json.loads((P / "studies.json").read_text())
subtitles = json.loads((P / "subtype_index.json").read_text())["projects"]
assert len(studies) == 260 and sum(s["n"] for s in studies) == 23031807
genes = np.asarray((P / "genes.txt").read_text().splitlines())
gi = {v: j for j, v in enumerate(genes)}


def target(i):
    p = DATA / str(i)
    p.mkdir(exist_ok=True)
    return p


def dump(obj, path):
    t = path.with_suffix(".tmp")
    t.write_text(json.dumps(obj, ensure_ascii=False, allow_nan=False))
    os.replace(t, path)


def project(i):
    p = P / "data" / str(i)
    info = json.loads((p / "info.json").read_text())
    assert info["id"] == i and info["n"] == studies[i]["n"]
    return p, info
