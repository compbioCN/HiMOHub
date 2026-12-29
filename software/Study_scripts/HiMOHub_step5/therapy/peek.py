from pathlib import Path
import csv, sqlite3, collections, re, gzip, json

root = Path("../..")


def db(f):
    return sqlite3.connect("file:" + str(root / f) + "?mode=ro&immutable=1", uri=True)


a = db("HiMOHub_phase3_final/HiMOHub_atlas.sqlite")
b = db("HiMOHub_steps34/HiMOHub_steps34.sqlite")
a.row_factory = b.row_factory = sqlite3.Row


def get(d, t):
    return [dict(r) for r in d.execute("select * from " + t)]


def tsv(x):
    return list(csv.DictReader(open(x), delimiter="\t"))


if __name__ == "__main__":
    for d in [a, b]:
        for t in ["comparison", "measurement"]:
            print(dict(d.execute("select * from " + t + " limit 1").fetchone()))
        r = get(d, "comparison")
        print(len(r))
        for k in r[0]:
            if len(set(v[k] for v in r)) < 21:
                print(k, collections.Counter(v[k] for v in r).most_common(25))


def out(path, data):
    with Path(path).open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(data)


data = {t + str(r["id"]): r for t, d in [("A", a), ("B", b)] for r in get(d, "comparison")}
p1 = root / "HiMOHub_phase1"
p2 = root / "HiMOHub_phase2"
p3 = root / "HiMOHub_phase3_final"
p4 = root / "HiMOHub_steps34"
paths = {
    "bulk3": root / "HiMOHub_phase3/bulk",
    "bulk3b": root / "HiMOHub_phase3b/bulk",
    "bulk_final": p3 / "bulk",
    "bulk": p4 / "bulk",
}
summ = {q: {r["contrast"]: r for r in tsv(d / "contrasts.tsv")} for q, d in paths.items()}


def indexes(g, m):
    return [g + str(i) for i in m]


bulk = indexes(
    "A",
    [
        12,
        13,
        15,
        16,
        *range(18, 30),
        105,
        245,
        246,
        258,
        259,
        824,
        833,
        834,
        852,
        853,
        878,
        890,
        891,
        893,
        1001,
        1046,
        1049,
        1050,
        1051,
        1073,
        1074,
        1109,
        1110,
    ],
) + indexes(
    "B", [26, 27, 30, 31, 32, 33, 52, 72, 79, *range(90, 95), 97, 99, 101, 103, 122, 123, 124, 133]
)
ref = indexes("A", [77, 37, 947, 268, 1, 4, 279, 1072, 30, 32, 257, 300, 302, 823, 1108]) + indexes(
    "B", [116, 117, 118]
)


def row(k):
    r = data[k]
    return summ[r.get("category", r.get("batch"))][r["contrast"]]


sc = indexes("A", [472, 476, 477, 478, 479, 480, 488, 489, 1167])
programs = tsv(p3 / "scripts/programs.tsv")
candidates = {v["gene"]: int(v["direction"]) for v in tsv(p4 / "integration/candidates.tsv")}
targets = set(candidates) | set(g for v in programs for g in v["symbols"].split())
ref += indexes("A", [73, 80, 939, 1143])
