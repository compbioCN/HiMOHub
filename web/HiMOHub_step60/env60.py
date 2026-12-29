from pathlib import Path
import sys, json, csv

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ANN = ROOT / "HiMOHub_step58/annotation"
sys.path.insert(0, str(ROOT / "HiMOHub_step30/portal31"))


def read(f):
    with f.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(f, items):
    with f.open("w") as stream:
        w = csv.DictWriter(stream, fieldnames=list(items[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(items)


def save(f, x):
    tmp = f.with_suffix(".work")
    tmp.write_text(json.dumps(x, ensure_ascii=False, allow_nan=False, separators=(",", ":")))
    tmp.replace(f)
