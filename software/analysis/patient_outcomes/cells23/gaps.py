"""Test paired changes in two functional axes within each matched subtype."""

from stats23 import *

rows = []
signatures = {
    "CCR6 T": ("Residency", "T17"),
    "C1Q macrophages": ("Complement", "Chemokine"),
    "WNT2B fibroblasts": ("Niche", "Inflammatory"),
}
for code, k, d in pd.read_pickle(Q / "matched.pkl"):
    if code != "282122" or k not in signatures:
        continue
    a, b = signatures[k]
    for h, z in d.groupby("history"):
        u = z.groupby("donor")[[a, b]].mean()
        if len(u) < 6:
            continue
        rows.append([k, a, b, h, len(z), len(u), int((u[a] > u[b]).sum()), *test(u[a] - u[b])])
s = frame(
    rows, "subtype first second history pairs people positive beta lo hi p", lambda i: "all", "gaps"
)
print(s.round(4).to_string(index=False))
