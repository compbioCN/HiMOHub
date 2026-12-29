from ingest import *
import zipfile, xml.etree.ElementTree as ET


def parse(r):
    rows = []
    ids = []
    sel = None
    with zipfile.ZipFile(r.path) as z, z.open("xl/worksheets/sheet.xml") as h:
        carry = b""
        while True:
            part = h.read(1024**2)
            if not part:
                break
            *items, carry = (carry + part).split(b"</x:row>")
            for item in items:
                if sel is not None and b"Master Protein" not in item[:550]:
                    continue
                raw = item[item.index(b"<x:row") :] + b"</x:row>"
                root = ET.fromstring(
                    raw.replace(
                        b"<x:row ",
                        b'<x:row xmlns:x="http://schemas.openxmlformats.org/spreadsheetml/2006/main" ',
                        1,
                    )
                )
                cells = ["".join(c.itertext()) for c in root]
                if sel is None:
                    assert cells[4] == "Accession"
                    sel = [
                        j for j, x in enumerate(cells) if x.startswith("Abundances (Normalized): F")
                    ]
                    n = len(cells)
                    assert len(sel) > 3
                    continue
                if len(cells) != n or cells[:2] != ["High", "Master Protein"] or not cells[4]:
                    continue
                ids.append(cells[4])
                rows.append([cells[k] for k in sel])
    v = num(pd.DataFrame(rows))
    return accept(
        r,
        ids,
        v,
        "Protein group abundances",
        "Mean reported normalized abundance over file columns, native units. No peptides or spectral matches pooled.",
        "Proteins sheet. High-confidence master proteins only. Normalized abundance F columns, excluding non-protein rows.",
    )


for r in files().query("category=='result' and idx==1808").itertuples():
    job(r, parse)
