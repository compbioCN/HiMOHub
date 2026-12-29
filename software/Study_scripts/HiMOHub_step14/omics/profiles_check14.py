from profiles_base14 import *
import gzip
from concurrent.futures import ThreadPoolExecutor


def kinds(path):
    with gzip.open(path, "rt", errors="replace") as h:
        v = []
        for s in h:
            if s.startswith("!Series_type"):
                v.append(s.strip().split("\t")[1].strip('"'))
            if s.startswith("!Sample_title"):
                break
    return "|".join(v)


if __name__ == "__main__":
    z = pd.DataFrame(json.load(open(P / "profiles_standard.json")))
    w = z[z.platform != "NCBI"].copy()
    paths = f.drop_duplicates("file_id").set_index("file_id").path
    with ThreadPoolExecutor(10) as pool:
        w["series_type"] = list(pool.map(kinds, w.source_file_id.map(paths)))
    w[["key", "project", "platform", "series_type"]].to_csv(
        P / "profiles_series_check.tsv", sep="\t", index=False
    )
    print(w.groupby("series_type").size().sort_values(ascending=False).head(25))
    print(
        w[~w.series_type.str.contains("expression|RNA", case=False)][
            ["project", "platform", "series_type"]
        ].head(14)
    )
