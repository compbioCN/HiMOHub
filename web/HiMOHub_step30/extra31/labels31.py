"""Strict source-feature provenance for peptide arrays and PD hierarchical sheets."""

from pathlib import Path
import sys, collections, xml.etree.ElementTree as ET

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "multi31"))
from base31 import *


def binding():
    r = next(r for r in files(1779) if "_GEO." in r.name)
    d = OUT / "1779_main"
    meta = json.loads((d / "info.json").read_text())
    a = np.load(d / "matrix.npy")
    assert a.shape == (4678668, 26) and meta["origin"] == r.name
    names = []
    container = collections.Counter()
    with gzip.open(r.path, "rt") as src:
        h = next(src).rstrip().split("\t")
        assert (
            h[:5] == ["SEQ_ID", "PROBE_ID", "CONTAINER", "PROBE_SEQUENCE", "POSITION"]
            and len(h) == a.shape[1] + 5
        )
        for i, line in enumerate(src):
            seq, probe, kind, peptide, position, data = line.split("\t", 5)
            if i % 1000 == 0 or i == len(a) - 1:
                v = np.asarray(
                    [
                        float(x) if x not in ("", "NA", "null", "NaN") else np.nan
                        for x in data.rstrip("\n\r").split("\t")
                    ]
                )
                assert np.allclose(v, a[i], equal_nan=True, rtol=1e-10, atol=1e-12), (i, probe)
            names.append(
                f"{seq} · {kind} · {peptide} · position {position} · {probe} · row {i + 2}"
            )
            container[kind] += 1
    assert len(names) == len(a) and max(map(len, names)) <= 220
    print("1779 probes", container, flush=True)
    save(
        1779,
        "main",
        a,
        names,
        "Peptide binding array",
        "Source binding signal",
        meta["unit"],
        r.name,
        labs=meta["labels"],
        notes="Each feature is a probe. Labels give sequence ID, source container, peptide, position, probe ID and file row including the header. Distinct probe forms are kept separate. Columns are assay channels, not participant counts.",
        overwrite=True,
    )


if __name__ == "__main__" and "1779" in sys.argv:
    binding()


def source_top_rows(r):
    # Explicitly respect the PD workbook hierarchy. Level 1/2 columns
    # describe peptides and peptide-spectrum matches, not protein rows.
    with zipfile.ZipFile(r.path) as z, z.open("xl/worksheets/sheet.xml") as sh:
        buf = b""
        n = 0
        while True:
            b = sh.read(4 << 20)
            if not b:
                break
            chunks = (buf + b).split(b"</x:row>")
            buf = chunks.pop()
            for row in chunks:
                n += 1
                if b'outlineLevel="0"' not in row[:360]:
                    continue
                text = row[row.index(b"<x:row ") :] + b"</x:row>"
                root = ET.fromstring(
                    b'<root xmlns:x="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
                    + text
                    + b"</root>"
                )[0]
                assert root.get("outlineLevel") == "0"
                assert not any(c.get("r") is not None for c in root)  # sequential positions
                yield n, ["".join(c.itertext()).strip() for c in root]
        assert b"<x:row " not in buf


def proteins(r):
    src = source_top_rows(r)
    n, h = next(src)
    assert n == 1 and h[:2] == ["Protein FDR Confidence: Combined", "Master"]
    cols = [k for k, s in enumerate(h) if s.startswith("Abundances (Normalized):")]
    labs = []
    counts = collections.Counter()
    for k in cols:
        group = h[k].split(",")[-1].strip()
        assert group in ["Ctrls", "AIH", "PBC"]
        counts[group] += 1
        labs.append(f"{group} {counts[group]:02d}")
    assert len(labs) in [27, 45]
    skip = collections.Counter()
    names = []
    values = []
    seen = collections.Counter()
    for n, t in src:
        assert len(t) == len(h), (len(t), len(h), n)
        if t[1] != "Master Protein":
            skip["other protein assignment"] += 1
            continue
        acc = t[h.index("Accession")]
        desc = t[h.index("Description")]
        if not acc or any(z in acc.lower() for z in ["contam", "decoy", "rev_", "con_"]):
            skip["flagged accession"] += 1
            continue
        if "OX=9606" not in desc and "OS=Homo sapiens" not in desc:
            skip["taxon not confirmed human"] += 1
            continue
        gene = re.search(r"\bGN=([^\s]+)", desc)
        display = desc.split(" OS=")[0]
        lab = (
            acc
            + (" · " + gene[1] if gene else "")
            + f" · group {t[3]} · row {n} · {t[0]} · "
            + display
        )
        val = [float(t[j]) if t[j] and t[j] != "N/A" else np.nan for j in cols]
        if not np.isfinite(val).any():
            skip["no abundance"] += 1
            continue
        seen[acc] += 1
        names.append(clean(lab))
        values.append(val)
    assert len(set(names)) == len(names) > 50
    title = "Low molecular weight" if "lowMW" in r.name else "Entire lane"
    print(
        "1808",
        title,
        counts,
        skip,
        len(seen),
        "distinct accessions",
        len(names),
        "rows",
        names[:1],
        flush=True,
    )
    save(
        1808,
        "p" + r.file_id[:7],
        values,
        names,
        title + " · human master proteins",
        "Normalized protein abundance",
        "channels",
        r.name,
        labs=labs,
        notes="Human master proteins at workbook outline level 0 with measured abundance. Labels include accession, gene when provided, protein group, sheet row, reported confidence and description. Peptide and spectrum matches excluded. AIH, PBC and Ctrls channels are numbered within source group in file order.",
        overwrite=True,
    )


if __name__ == "__main__" and "1808" in sys.argv:
    for r in files(1808):
        proteins(r)
