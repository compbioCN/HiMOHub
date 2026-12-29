from inspect_data import *
from design import *
import numpy as np, re

a = list(wb(Path("sources/Table_1.xlsx")).worksheets[0].values)
s = {r[0]: r for r in a if re.match("^[CD][0-9]+$", str(r[0]))}
a = list(wb(Path("sources/Table_2.xlsx")).worksheets[0].values)
ids = a[0][12:36]
assert set(ids) == set(s) and len(s) == 24 and a[0][36:] == ("DA22", "DA32")
assert all(
    s[k][1] == "Female" and s[k][3] == ("Positive" if k.startswith("D") else "Negative")
    for k in ids
)
assert all(k[0] == "C" for k in ids[:12]) and all(k[0] == "D" for k in ids[12:])
ss = [
    dict(
        sample_id=k,
        arm="case" if k[0] == "D" else "control",
        age=s[k][2],
        sex=s[k][1],
        smear=s[k][3],
    )
    for k in ids
]
write("ko_samples.tsv", ss)
assert all(r[0] is not None or all(v is None for v in r) for r in a[1:])
a = [r for r in a[1:] if r[0] is not None]
assert len(a) == len(set(r[0] for r in a)) == 6495
b = np.array([r[12:36] for r in a], float)
assert np.isfinite(b).all() and b.min() >= 0
for g in [0, 1]:
    assert np.allclose(
        b[:, g * 12 : g * 12 + 12].mean(1), [r[g + 7] for r in a], rtol=1e-7, atol=1e-17
    )
write("work/ko_matrix.tsv", [dict(feature=r[0], **dict(zip(ids, r[12:36]))) for r in a])
write(
    "ko_annotations.tsv",
    [
        dict(
            feature=r[0],
            description=r[3],
            source_p=r[1],
            mean_case=r[8],
            mean_control=r[7],
            detected_case=sum(x > 0 for x in r[24:36]),
            detected_control=sum(x > 0 for x in r[12:24]),
            included=int(sum(x > 0 for x in r[12:36]) >= 6),
        )
        for r in a
    ],
)
print(len(a), sum(r[1] is not None and isinstance(r[1], (int, float)) and r[1] < 0.05 for r in a))
