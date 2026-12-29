from ingest import *

r = next(files().query("idx==1779 and category=='result'").itertuples())
key = f"{r.idx}_{r.file_id[:16]}"
rec = here / "record" / (key + ".json")
obj = json.loads(rec.read_text())
if obj["kind"].startswith("Peptide probe"):
    print("Already processed")
    exit()
detail = here / "detail" / (key + ".npz")
with np.load(detail, allow_pickle=False) as npz:
    x = {k: npz[k] for k in npz.files}
ids = np.empty(len(x["feature"]), dtype="<U52")
cnt = 0
with gzip.open(r.path, "rb") as fp:
    h = next(fp)
    assert h.startswith(b"SEQ_ID\tPROBE_ID\t")
    for s in fp:
        name, b, c = s.split(b"\t", 2)
        b = b.decode("ascii")
        assert len(b) > 0 and len(b) <= 52 and name.decode("ascii") == x["feature"][cnt]
        ids[cnt] = b
        cnt += 1
assert cnt == len(ids)
print("verified", cnt)
x["feature"] = ids.astype(str)
# Trim fixed-width strings before writing. Each repeated protein ID receives the source assay's probe ID.
k = max(map(len, ids))
x["feature"] = ids.astype(f"<U{k}")
tmp = detail.with_suffix(".probe.npz")
np.savez_compressed(tmp, **x)
obj["top"] = ", ".join(
    x["feature"][j] + " (" + format(x["mean"][j], ".4g") + ")" for j in np.argsort(-x["mean"])[:3]
)
obj["kind"] = "Peptide probe signals"
obj["selection"] = (
    "PROBE_ID, column 2. Signal columns 6 through 31. Repeated protein accessions are expected."
)
obj["method"] = (
    "Mean deposited signal per peptide probe over 26 data columns. Features count probe rows, not proteins."
)
tmp.replace(detail)
savejs(rec, obj)
print(obj)
