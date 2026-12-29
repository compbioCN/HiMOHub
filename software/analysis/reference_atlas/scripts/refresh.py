from units import *

if __name__ == "__main__":
    x = units()
    ii = [
        (k, d)
        for k, d in x.items()
        if (
            (cache(k) / "error").exists()
            or (cache(k) / "qc.json").exists()
            and any(
                (d / f).stat().st_mtime > (cache(k) / "qc.json").stat().st_mtime
                for f in ["obs.tsv.gz", "meta.json", "READY"]
            )
        )
    ]
    print("refresh", len(ii))
    with mp.get_context("fork").Pool(16) as pool:
        print(sum(pool.map(prepare, ii)))
