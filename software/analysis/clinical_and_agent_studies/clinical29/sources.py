"""Fetch only the three specified processed study files. Ignore any partial downloads."""

import urllib.request, hashlib, sys
from read import *

files = [
    (
        "GSE73661",
        "matrix/GSE73661_series_matrix.txt.gz",
        "GSE73661.txt.gz",
        "3e988a71e35c69bfdc3dcaabb96554acf9e644d4ab7140ed770a958b2185437d",
    ),
    (
        "GSE150961",
        "matrix/GSE150961_series_matrix.txt.gz",
        "GSE150961_series_matrix.txt.gz",
        "91df9cd63756d7e6aadf41c4348f903d7f68ebe55edc066cd959f199944b8f59",
    ),
    (
        "GSE150961",
        "suppl/GSE150961_Raw_Counts.txt.gz",
        "GSE150961_Raw_Counts.txt.gz",
        "20763b744351deedd0ad6851f3fe0c35dd72c4963820a6e57ed709a09d8a60df",
    ),
]
records = []
for s, path, local, sha in files:
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{s[:-3]}nnn/{s}/{path}"
    file = src / local
    if not file.exists() and "--download" in sys.argv:
        with urllib.request.urlopen(url, timeout=120) as h:
            data = h.read()
        assert hashlib.sha256(data).hexdigest() == sha
        file.write_bytes(data)
    assert hashlib.sha256(file.read_bytes()).hexdigest() == sha
    records.append([s, url, local, file.stat().st_size, sha])
pd.DataFrame(records, columns="study url file bytes sha256".split()).to_csv(
    O / "Clinical29_sources.tsv", sep="\t", index=False
)
