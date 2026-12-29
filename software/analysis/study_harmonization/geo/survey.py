from loc import *
import gzip, json, concurrent.futures


def job(g):
    yn = Y[g]
    r = next((r for r in yn if "series_matrix" in r["name"]), None)
    findings = []
    summary = []
    key = ""
    if r:
        key = r["file_id"]
        try:
            p = cp(key)
        except (TypeError, FileNotFoundError, ValueError, OSError, AssertionError):
            p = None
    if r and p:
        with gzip.open(p, "rt", errors="replace") as file:
            for i, line in enumerate(file):
                if line.startswith("!Series_overall_design"):
                    findings.append(line.partition("\t")[2].strip().strip('"'))
                if line.startswith("!Series_summary"):
                    summary.append(line.partition("\t")[2].strip().strip('"'))
                if i > 1000 or line.startswith("!Sample_"):
                    break
    x = Pr[g]
    data = [r for r in yn if r["category"] == "result"]
    fm = collections.Counter(v["format"] for v in data)
    return dict(
        gse=g[7:],
        title=x["title"],
        dx=x["disease_ids"],
        n=int(x["n_gsm"]),
        nf=len(data),
        mtx=fm["mtx"],
        h5=fm["10x_h5"],
        arch=fm["archive"],
        text=fm["text_or_table"],
        rds=fm["serialized_R"],
        h5ad=fm["h5ad"],
        mb=round(sum(int(v["expected_bytes"]) for v in data) / 1e6),
        flags=x["source_registry_flags"],
        design=" ".join(findings),
        summary=" ".join(summary),
        file=key,
    )


if __name__ == "__main__":
    with concurrent.futures.ThreadPoolExecutor(2) as pool:
        x = list(pool.map(job, sorted(Pr)))
        save(
            "logs/designs",
            [{k: v for k, v in r.items() if k not in ("design", "summary")} for r in x],
        )
