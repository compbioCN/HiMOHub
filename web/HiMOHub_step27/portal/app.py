"""Serve core database with the read-only family extension attached."""

from portal import *

extra = csvread(R / "index14.tsv") + csvread(R / "family_catalog.tsv") + csvread(R / "index12.tsv")
extension_hash = hashlib.sha256(
    (R / "index14.tsv").read_bytes()
    + (R / "family_catalog.tsv").read_bytes()
    + (R / "index12.tsv").read_bytes()
).hexdigest()[:16]
assert not set(r["dataset"] for r in extra).intersection(meta)
meta.update({r["dataset"]: {**r, "extension": extension_hash} for r in extra})
if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--port", type=int, default=8765)
    serve(ap.parse_args().port)
