from common import *
import h5py

v = sourceids("GEO/GSE294965", "processed_data.h5ad")[0]
with h5py.File(toid(v)) as f:
    h = f["obs"]
    a = h["Patient_Sample_ID/categories"].asstr()[:]
    b = h["Biopsy_ID/categories"].asstr()[:]
    y = h["Patient_Sample_ID/codes"][:].astype(np.int64)
    x = h["Biopsy_ID/codes"][:]
    ids, num = np.unique(y * 1000 + x, return_counts=True)
    rr = [
        [
            hashunit(v["project"], a[k // 1000]),
            hashunit(v["project"], b[k % 1000]),
            count,
            np.sum(ids % 1000 == k % 1000),
        ]
        for k, count in zip(ids, num)
    ]
    write("renal_key_qc.tsv", "unit biopsy cells participant_labels", rr)
    print([r for r in rr if r[-1] > 1])
