from common import *
import openpyxl, io

write("diseases.tsv", "disease_id disease", dx.items())
out = []


def parse(tag):
    p = "GEO/" + tag
    v = files[p][0]
    gs = bygsm(p)
    if v["name"].endswith("xlsx"):
        f = openpyxl.load_workbook(content(v), read_only=True, data_only=True)
        src = f[f.sheetnames[0]].values
    else:
        src = csv.reader(io.TextIOWrapper(content(v), encoding="utf-8-sig"))
    hdr = list(next(src))[1:]
    data = list(src)
    genes = [r[0] for r in data]
    Y = np.array([r[1:] for r in data], float).T
    print(tag, Y.shape, Y.min(), Y.max(), np.median(Y), len(set(genes)), flush=True)
    assert len(set(hdr)) == len(hdr) == len(gs) and len(genes) == len(set(genes))
    groups = collections.defaultdict(list)
    for gsm, s, d in gs:
        if tag == "GSE311745":
            t = s.split(", ")[-1]
            k = next(n for n in hdr if n.endswith(" | " + t))
            u = t.rsplit("-", 1)[0]
            g = "Normal" if t.startswith("Normal") else "IgAN"
            zone = "Glomerular"
        elif tag == "GSE263909":
            u, k = s.split("_DSP-")
            k = "DSP-" + k
            g = u.split("_")[0]
            zone = "Glomerular"
        elif tag == "GSE235714":
            u, mark, n = re.match(r"(.+), (\w+)\+ ROI(\d+)", s).groups()
            k = "_".join((u, n, mark))
            g = u.split("_")[0]
            zone = mark
        else:
            u = d["patient"]
            k = s
            g = d["disease"]
            zone = d["region of_interest_(roi)"]
            if zone != "Epidermis" or g not in ("HS", "Healthy Control"):
                continue
        i = hdr.index(k)
        groups[u, g, zone].append(i)
        out.append([p, v["file_id"], gsm, hashunit(p, u), g, zone, i + 2])
    assert len(set(sum(groups.values(), []))) == sum(map(len, groups.values()))
    yy = []
    md = []
    for (u, g, zone), idx in sorted(groups.items()):
        if tag == "GSE311745":
            z = Y[idx].sum(0)
        elif tag == "GSE273227":
            z = Y[idx].mean(0)
        else:
            z = np.log2(Y[idx] + 1).mean(0)
        yy.append(z)
        md.append(
            [
                tag + "_" + str(len(md) + 1),
                p,
                v["file_id"],
                hashunit(p, u),
                g,
                zone,
                len(idx),
                z.sum(),
                "",
            ]
        )
    profiles(tag, genes, md, yy)


for t in ("GSE311745", "GSE263909", "GSE235714", "GSE273227"):
    parse(t)
write("dsp_roi.tsv", "project file_id gsm unit group region source_col", out)
