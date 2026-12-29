from base import *
import concurrent.futures, shutil

root = Path(os.environ["SC_CACHE"])
jobs = "53849 173081 267170 46650 164468 111942 121192 117929 198972 179801 166373 32146 42921 104471 109446 118468 52074 107143 152084 157651 111396 137716 40360 92511 119078 85566 241366 32148 217124 166207 106648 42861".split()
files = [
    r
    for r in rows(T / "manifest.tsv")
    if r["modality"] == "DNA 甲基化" and r["projects"][7:] in jobs and r["role"] == "series_matrix"
]


def copy(r):
    p = root / r["name"]
    if not p.exists():
        with open(r["path"], "rb") as f, p.with_suffix(".part").open("xb") as g:
            shutil.copyfileobj(f, g, 2097152)
        p.with_suffix(".part").rename(p)
    assert p.stat().st_size == int(r["expected_bytes"])
    print(p.name, flush=True)


if __name__ == "__main__":
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        list(pool.map(copy, sorted(files, key=lambda r: jobs.index(r["projects"][7:]))))
