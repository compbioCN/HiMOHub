from audit import *
import gzip, csv, json, io
from collections import defaultdict
from panel132.build132 import P, openpyxl

G = D.parents[1] / "HiMOHub_step59/maps/raw/human_gene_info.tsv.gz"


def approved():
    data = {}
    with gzip.open(G, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            symbol = r["Symbol_from_nomenclature_authority"]
            if (
                r["#tax_id"] != "9606"
                or r["Nomenclature_status"] != "O"
                or r["type_of_gene"] != "protein-coding"
                or r["Symbol"] != symbol
                or "HGNC:HGNC:" not in r["dbXrefs"]
            ):
                continue
            hgnc = next(s[5:] for s in r["dbXrefs"].split("|") if s.startswith("HGNC:HGNC:"))
            key = symbol.upper()
            if key in data:
                data[key] = None
            else:
                data[key] = (symbol, r["GeneID"], hgnc)
    return {k: v for k, v in data.items() if v}


if __name__ == "__main__":
    data = approved()
    print("approved", len(data))
    skin = openpyxl.load_workbook(
        io.BytesIO((P / "skinprotein/supp2.zip").read_bytes()), read_only=True, data_only=True
    )
    labels = Counter(
        r[1].strip().upper() for r in skin["S1"].iter_rows(min_row=3, values_only=True) if r[1]
    )
    s2 = Counter(
        r[1].strip().upper() for r in skin["S2"].iter_rows(min_row=3, values_only=True) if r[1]
    )
    panel = json.loads((D.parent / "panel132/evidence132.json").read_text())
    for dx, rows in protein_data().items():
        wanted = {r["gene"] for r in panel if r["dx"] == dx}
        valid = [
            g
            for g in rows
            if g.upper().strip() in data and (dx == "UC" or labels[g.strip().upper()] == 1)
        ]
        validKey = {g.strip().upper() for g in valid}
        print(dx, len(valid), len(validKey), "excluded from 132", wanted - validKey)
        print(
            "ambiguous skin",
            [
                (g, r["row"], r["skin_in_S2"])
                for g, r in rows.items()
                if dx == "PsO" and labels[g.strip().upper()] > 1
            ],
        )
        print(
            "S2 mismatch",
            [
                g
                for g in valid
                if dx == "PsO" and bool(s2[g.strip().upper()]) != rows[g]["skin_in_S2"]
            ],
        )
        print("excluded", [g for g in rows if g.strip().upper() not in data][:43])
