"""Retrieve missing platform files. Cached copies were fetched with curl -4."""

from pathlib import Path
import subprocess

for code in ["GPL23119", "GPL33741"]:
    url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={code}&targ=self&form=text&view=full"
    p = Path(__file__).parent / (code + ".soft")
    if p.exists():
        continue
    data = subprocess.check_output(["curl", "-4", "--max-time", "85", "--retry", "2", "-fLsS", url])
    assert b"^PLATFORM = " + code.encode() in data and b"!platform_table_end" in data
    p.write_bytes(data)

p = Path(__file__).parent / "PXD043901.json"
if not p.exists():
    url = "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD043901"
    data = subprocess.check_output(["curl", "-4", "--max-time", "45", "-fLsS", url])
    p.write_bytes(data)
