import os
import glob, gzip, re

root = os.environ["HIMOHUB_DATA_ROOT"].rstrip("/") + "/systems/01*/01.02*/GEO_*/*/data/*series*"
if __name__ == "__main__":
    for f in sorted(glob.glob(root)):
        try:
            fields = []
            n = 0
            for row in gzip.open(f, "rt", errors="replace"):
                if row.startswith("!Sample_title"):
                    n = row.count("\t")
                if row.startswith("!Sample_characteristics"):
                    fields += list(
                        {x.lstrip('"').split(":")[0] for x in row.split("\t")[1:] if ":" in x}
                    )
                if row.startswith("!series_matrix_table_begin") or row.startswith(
                    "!Sample_data_processing"
                ):
                    break
            if re.search("sledai|activity|flare|bilag|score|respond", str(fields), re.I):
                print(f.split("/")[-1], n, ",".join(fields), flush=True)
        except Exception:
            pass
