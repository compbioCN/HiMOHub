from base import *
import shutil

tmp = Path(os.environ["SC_CACHE"])
for r in rows(T / "manifest.tsv"):
    if (
        "E-MTAB-169" in r["projects"] or "IBDverse" in r["projects"] or "pQTL" in r["modality"]
    ) and int(r["expected_bytes"]) < 1e8:
        p = tmp / r["file_id"][:6]
        if not p.is_file():
            shutil.copyfile(r["path"], p)
        assert p.stat().st_size == int(r["expected_bytes"])
        print(r["name"], p.name, flush=True)
