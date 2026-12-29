from common import *
import urllib.request

for p in ("PRJEB8463", "PRJNA316126"):
    url = (
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession="
        + p
        + "&result=read_run&fields=run_accession,sample_accession,sample_alias,sample_title,scientific_name,study_title&format=tsv"
    )
    try:
        target = H / "tables" / (p + "_metadata.tsv")
        if target.exists():
            continue
        with urllib.request.urlopen(url, timeout=22) as req:
            t = req.read(5000000)
        assert len(t) < 5e6 and t.startswith(b"run_accession")
        target.write_bytes(t)
        print(p, t[:290])
    except Exception as e:
        print(p, e)
