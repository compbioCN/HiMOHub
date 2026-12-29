from base import *
from collections import Counter

files = {
    r["file_id"]: r
    for r in rows(T / "manifest.tsv")
    if r["modality"] == "DNA 甲基化" and r["role"] == "series_matrix"
}
groups = collections.defaultdict(list)
for r in rows(T / "geo_samples.tsv.gz"):
    if r["file_id"] in files:
        groups[r["file_id"]].append(r)
write("inventory/methyl_sample_fields.tsv.gz", (r for a in groups.values() for r in a))
for f, a in groups.items():
    if int(files[f]["expected_bytes"]) < 1e6:
        continue
    print(
        a[0]["project"][7:],
        a[0]["platform"][3:],
        len(a),
        len(set(t["donor_id"] for t in a if t["donor_id"])),
        ",".join(dict.fromkeys(t["disease_id"] for t in a))[:16],
        str(Counter(t["disease_raw"] or t["source_name"] for t in a).most_common(4))[:102],
    )
