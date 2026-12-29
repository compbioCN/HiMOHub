from hlib import *
import numpy as np
from io import BytesIO
from zipfile import ZipFile
import openpyxl

symbols = {q["Symbol"] for q in read(p2 / "design/gene_reference.tsv")}


def lfq():
    meta = json.load(open("PXD043901.json"))
    assert meta["accession"] == "PXD043901" and "Saliva (n=30)" in meta["projectDescription"]
    d = csv.DictReader(open(local("proteinGroups.txt")), delimiter="\t")
    keys = {}
    for h in d.fieldnames:
        if not h.startswith("LFQ intensity "):
            continue
        v = re.search(r"_BA_(\d+)(?:_([16]))?T1?$", h)
        subject = int(v.group(1))
        month = int(v.group(2) or 0)
        assert (subject, month) not in keys
        keys[subject, month] = h
    patients = sorted(set(u[0] for u in keys))
    assert len(patients) == 10 and set(keys) == set(itertools.product(patients, [0, 1, 6]))
    visit = sorted(keys)
    labels = ["sample" + str(i + 1) for i in range(30)]
    write(
        "saliva_lfq_specimens.tsv",
        "key subject month source_column",
        (
            [key, "P" + str(patients.index(k[0]) + 1), k[1], keys[k]]
            for key, k in zip(labels, visit)
        ),
    )
    ann = []
    output = []
    for r in d:
        if any(
            r[k] == "+" for k in ["Only identified by site", "Reverse", "Potential contaminant"]
        ):
            continue
        if int(r["Peptides"]) < 2 or int(r["Unique peptides"]) < 1:
            continue
        pid = r["Protein IDs"].split(";")
        if not all(p.endswith("_HUMAN") and p.startswith(("sp|", "tr|")) for p in pid):
            continue
        gs = re.findall(r" GN=([^ ]+)", r["Fasta headers"])
        gene = gs[0] if len(gs) == len(pid) and len(set(gs)) == 1 and gs[0] in symbols else ""
        k = "MQ_" + r["id"]
        v = np.array([float(r[keys[k]]) for k in visit])
        assert (v >= 0).all() and np.isfinite(v).all()
        ann.append(
            [
                k,
                gene,
                r["Protein IDs"],
                r["Peptides"],
                r["Unique peptides"],
                *[(v.reshape(-1, 3)[:, j] > 0).sum() for j in range(3)],
            ]
        )
        output.append([k, gene, *[np.log2(u) if u > 0 else "NA" for u in v]])
    print("LFQ human groups", len(ann))
    write(
        "saliva_lfq_annotation.tsv",
        "feature gene uniprot_ids peptides unique_peptides n0 n1 n6",
        ann,
    )
    write(str(local("lfq.tsv")), "feature gene " + " ".join(labels), output)


def srm():
    with ZipFile(local("1-s2.0-S1535947620322234-mmc1.zip")) as f:

        def load(pattern, limit):
            (n,) = [n for n in f.namelist() if pattern in n]
            w = openpyxl.load_workbook(BytesIO(f.read(n)), read_only=True, data_only=True)
            return list(w.worksheets[0].iter_rows(min_row=2, max_col=limit, values_only=True))

        ann = load("105969_", 9)
        a = load("105979_", None)
    assert ann[0][7] == "Protein Gene" and a[0][1:3] == ("Condition", "Run")
    groups = collections.defaultdict(set)
    for z in ann[1:]:
        if z[5] and z[5].endswith("_HUMAN"):
            groups[z[5].removesuffix("_HUMAN")].add((z[6], z[7]))
    fields = a[0][3:]
    samples = [x[2] for x in a[1:]]
    assert len(set(samples)) == len(samples) == 69 and len(set(fields)) == len(fields)
    assert all(x[1] in ("Aggressive", "Chronic", "Gingivitis", "Healthy") for x in a[1:])
    write("saliva_srm_specimens.tsv", "sample arm", ([x[2], x[1]] for x in a[1:]))
    annotation = []
    output = []
    for j, feat in enumerate(fields):
        gs = {z[1] for z in groups[feat]}
        g = next(iter(gs)) if len(gs) == 1 and next(iter(gs)) in symbols else ""
        values = [x[j + 3] for x in a[1:]]
        annotation.append(
            [feat, g, ",".join(sorted({z[0] for z in groups[feat]})), values.count("NA")]
        )
        output.append([feat, g, *values])
    write("saliva_srm_annotation.tsv", "feature gene uniprot n_missing", annotation)
    write(str(local("srm.tsv")), "feature gene " + " ".join(samples), output)
    print("SRM", len(annotation), sum(bool(x[1]) for x in annotation))


lfq()
srm()
