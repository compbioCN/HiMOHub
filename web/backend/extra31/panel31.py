"""Registry-level input file QC. No cell measurements or patient-level records are published."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "multi31"))
from base31 import save, files, R
import pandas as pd, numpy as np
import re, csv, os, collections, zipfile, tarfile, gzip, io, json, traceback
from multiprocessing import get_context

H = Path(__file__).resolve().parent


def read_h(z):
    line = z.readline()
    if not line.lower().startswith(b"%%matrixmarket matrix coordinate"):
        raise ValueError("unsupported header")
    while line:
        line = z.readline()
        if line.strip() and not line.startswith(b"%"):
            break
    x = list(map(int, line.split()))
    assert len(x) == 3 and min(x) > 0
    return x


def feature(data, adt=False):
    lines = [
        line.strip().split("\t") for line in data.decode("utf-8-sig").splitlines() if line.strip()
    ]
    antibodies = []
    nr = 0
    for row in lines:
        if adt or (len(row) > 2 and row[2].strip().lower() == "antibody capture"):
            f = row[1] if len(row) > 1 else row[0]
            antibodies.append(f.strip())
        elif len(row) == 2 or (len(row) > 2 and row[2].lower() == "gene expression"):
            nr += 1
    assert all(antibodies)
    return antibodies, nr, len(lines)


def get_catalog(args):
    i, name, path, other, label = args
    try:
        adt = "_ADT_" in name
        if name.endswith(".tar.gz"):
            found = None
            header = None
            with tarfile.open(path, "r|gz") as tar:
                for entry in tar:
                    if not entry.isfile() or "/._" in entry.name:
                        continue
                    kind = Path(entry.name).name.lower()
                    if not re.fullmatch("(genes.tsv|features.tsv|matrix.mtx)(.gz)?", kind):
                        continue
                    z = tar.extractfile(entry)
                    if kind.startswith("matrix."):
                        if kind.endswith(".gz"):
                            z = gzip.GzipFile(fileobj=z)
                        header = read_h(z)
                    else:
                        assert entry.size < 2e7
                        data = z.read()
                        if kind.endswith(".gz"):
                            data = gzip.decompress(data)
                        found = feature(data, adt)
                    if found is not None and header is not None:
                        break
            assert found is not None and header is not None
        else:
            found = feature(gzip.open(path, "rb").read(), adt)
            header = read_h(gzip.open(other, "rb"))
        ab, nr, total = found
        assert total == header[0], (name, total, header)
        iso = [j for j in ab if "isotyp" in j.lower()]
        ht = [j for j in ab if re.search(r"HTO|hash.tag|hashtag", j, re.I)]
        rec = dict(
            id=i,
            label=label,
            name=name,
            rows=total,
            genes=nr,
            antibody_tags=len(ab),
            hashtag_tags=len(ht),
            isotype_tags=len(iso),
            tags=ab,
            barcode_axis=header[1],
            stored_entries=header[2],
        )
        return rec
    except Exception:
        return dict(id=i, label=label, name=name, error=traceback.format_exc())


def cite_inputs():
    pending = []
    for i in range(1821, 1827):
        inventory = {q.name: q.path for q in files(i)}
        for pos, (name, path) in enumerate(inventory.items()):
            if i == 1821 and name != "GSE144744_ADT_counts.tar.gz":
                continue
            if name.endswith(".tar.gz"):
                label = (
                    {
                        1821: "Merged ADT counts",
                        1822: name.split("_")[1].split(".")[0],
                        1825: "AbSeq %02d" % (pos),
                    }
                )[i]
                pending.append((i, name, path, None, label))
            elif name.endswith("_features.tsv.gz"):
                if i == 1826:
                    label = name.split("_")[1] + " " + name.split("_")[2]
                else:
                    label = name.split("_")[0]
                other = name.replace("features.tsv.gz", "matrix.mtx.gz")
                assert other in inventory
                pending.append((i, name, path, inventory[other], label))
    return pending


def fcs(args):
    path, label = args
    panels = []
    with zipfile.ZipFile(path) as f:
        for u in f.infolist():
            if (
                not u.filename.lower().endswith(".fcs")
                or "__MACOSX" in u.filename
                or Path(u.filename).name.startswith("._")
            ):
                continue
            with f.open(u) as z:
                v = z.read(58)
                assert v.startswith(b"FCS3")
                start, end = int(v[10:18]), int(v[18:26])
                assert 58 <= start <= end <= 2**20
                z.read(start - 58)
                text = z.read(end - start + 1).decode("latin1")
                words = text.split(text[0])[1:-1]
                d = dict(zip(words[::2], words[1::2]))
                n = int(d["$PAR"])
                channels = [(d["$P%dN" % j], d["$P%dS" % j]) for j in range(1, n + 1)]
                assert all(
                    re.fullmatch("[a-zA-Z0-9_.+-]+", k) and re.fullmatch("[a-zA-Z0-9_.+-]+", v)
                    for k, v in channels
                ), channels
                panels.append(channels)
    return label, panels


def capture():
    with get_context("fork").Pool(9) as pool:
        res = pool.map(get_catalog, cite_inputs())
        (H / "catalog_capture.json").write_text(json.dumps(res, indent=2))
        assert not any("error" in x for x in res)
        payload = pool.map(
            fcs,
            [
                (p.path, t)
                for p, t in zip(
                    [p for p in files(1832) if p.name.endswith(".zip")],
                    ["Tube 1", "Tube 2", "Tetramer"],
                )
            ],
        )
        (H / "catalog_fcs.json").write_text(json.dumps(dict(payload)))


if __name__ == "__main__":
    os.umask(0o077)
    capture()
