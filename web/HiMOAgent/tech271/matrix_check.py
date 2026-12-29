from audit271 import *
import numpy as np

B = c.cached46.svc.bulk
M = B.index((B.W / "index.json").stat().st_mtime_ns)
if __name__ == "__main__":
    for i in sys.argv[1:]:
        print("study", i, records[i]["project"])
        for v in series[records[i]["project"]]:
            with gzip.open(v["path"], "rt", errors="replace") as f:
                for line in f:
                    if line.startswith("!series_matrix_table_begin"):
                        break
                    if line.startswith(
                        (
                            "!Sample_data_processing",
                            "!Series_platform_id",
                            "!Sample_library_strategy",
                            "!Series_supplementary_file",
                            "!Sample_platform_id",
                            "!Sample_instrument_model",
                        )
                    ):
                        print(
                            line.split("\t")[0],
                            line.split("\t")[1][:190].rsplit("/", 1)[-1].strip(),
                        )
        for m in byid[i]:
            key = m["matrix_key"]
            x, *_ = B.matrix(key)
            print(key, x.shape, x.dtype, np.nanmin(x), np.nanmax(x))
        print(M[i].keys())
        print(list(M[i].get("matrices") or [])[:1].__str__()[:620])
