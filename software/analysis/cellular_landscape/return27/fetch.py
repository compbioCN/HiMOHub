"""Fetch only GEO annotation and count matrices. Preserve any preexisting data."""

from pathlib import Path
import hashlib, urllib.request, shutil

P = Path(__file__).resolve().parent / "private"
P.mkdir(exist_ok=True, mode=0o700)
expected = """
5f5abe3358e891e0cae55f14ffd7051b0e4c50a54034effc301dc1757d28b743  GSE115770_raw_counts_nasal_muppits523.txt.gz
25dcbf95ff7cf16c2b306b3ffe84c5c70517aed50e19b7002d4092f7378483ba  GSE115nnn_GSE115770_matrix_GSE115770_series_matrix.txt.gz
8a8585f6b89655faa55cb811f3e690e02804163cf79ee2c62a954fb9df8afa51  GSE192861_raw_counts_MUPPITS2_nasal_samples.csv.gz
31feac46619323cdb0972150d8d0597f73a327ff111f4bf2a9548d3f9e09ad64  GSE192nnn_GSE192861_matrix_GSE192861_series_matrix.txt.gz
077c54553f5d5d1c9204c59372092012c42ebc656efc438c72d4696c01b9239c  GSE278888_Recurrence_EoE_raw_counts.txt.gz
2b30248a5cac848f2d9123c0ede9cb3786b1b17a99860c14daa7a2086c7d7f35  GSE278nnn_GSE278888_matrix_GSE278888_series_matrix.txt.gz
f3c0ca7e20208bbef9f1addd9d2b91883a215de55ca1b5e6a7084757ca4284be  GSE292059_counts_raw.tsv.gz
40e6955e77d620d14ac284c06d6fa337263d7e57650733939986defcb68d4da7  GSE292nnn_GSE292059_matrix_GSE292059_series_matrix.txt.gz
"""


def sha(p):
    with open(p, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


for row in expected.strip().splitlines():
    digest, key = row.split()
    path = P / key
    if not path.exists():
        url = "https://ftp.ncbi.nlm.nih.gov/geo/series/"
        if "_series_matrix." in key:
            url += key.replace("_", "/", 3)
        else:
            url += key[:6] + "nnn/" + key.split("_")[0] + "/suppl/" + key
        tmp = path.with_suffix(".part")
        with urllib.request.urlopen(url, timeout=100) as resp, tmp.open("xb") as out:
            shutil.copyfileobj(resp, out)
        assert sha(tmp) == digest, url
        tmp.rename(path)
    assert sha(path) == digest, key
    print("Verified", key)
