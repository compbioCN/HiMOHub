from pathlib import Path
import csv, json, gzip, re, xml.etree.ElementTree as et

W = Path(__file__).resolve().parents[1]


def key(t):
    return re.sub(
        r"[^a-z0-9]",
        "",
        "".join(
            sorted(
                re.findall(
                    "[a-z0-9]+", t.lower().replace("ö", "o").replace("ç", "c").replace("é", "e")
                )
            )
        ),
    )


ref = W / "review/mesh.tsv"
if not ref.exists():
    with ref.open("w") as f, gzip.open(W / "review/desc2026.gz") as h:
        for ev, x in et.iterparse(h):
            if x.tag != "DescriptorRecord":
                continue
            f.write(
                "\t".join(
                    [
                        x.findtext("DescriptorUI"),
                        x.findtext("DescriptorName/String"),
                        *[t.text for t in x.findall(".//Term/String") if t.text],
                    ]
                )
                + "\n"
            )
            x.clear()
d = {}
for l in csv.reader(ref.open(), delimiter="\t"):
    for word in l[1:]:
        d[key(word)] = l[:2]
rows = []
rename = {
    "NMOSD": "Neuromyelitis Optica Spectrum Disorder",
    "Recurrent aphthous stomatitis": "Aphthous Stomatitis",
    "Mucous membrane pemphigoid": "Benign Mucous Membrane Pemphigoid",
    "Chronic gastritis": "Gastritis",
    "Metabolic steatohepatitis": "Nonalcoholic Steatohepatitis",
}
for i in json.loads((W / "index/catalog.json").read_text())["diseases"]:
    name = i["label"]
    tag = rename.get(name, name)
    mid, mh = d.get(key(tag), ["", ""])
    print(name, "=>", mid, mh)
    rows.append(dict(mesh=mid, mh=mh))
(W / "index/mesh.json").write_text(json.dumps(rows))
