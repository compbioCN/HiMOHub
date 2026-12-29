from loc import *
import gzip


def design():
    return {r["gse"]: r for r in csv.DictReader(open("logs/designs.tsv"), delimiter="\t")}


def gse(g):
    return "GEO/GSE" + str(g)


def configs(g):
    return Y[gse(g)]


def samples(g):
    return list(geos(gse(g)))


def results(g):
    return sorted([i for i in configs(g) if i["category"] == "result"], key=lambda r: r["name"])


if __name__ == "__main__":
    for g in sys.argv[1:]:
        data = results(g)
        n = sum(int(r["expected_bytes"]) for r in data) / 1e6
        health = collections.Counter(r["disposition"] for r in data)
        print(
            g,
            round(n),
            dict(health),
            data[0]["name"] if data else "",
            data[-1]["name"] if data else "",
        )
