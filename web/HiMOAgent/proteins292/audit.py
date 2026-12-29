from pathlib import Path
import sys, re
from collections import Counter

D = Path(__file__).resolve().parent
sys.path.insert(0, str(D.parent))
from panel132.build132 import protein_data

if __name__ == "__main__":
    for dx, rows in protein_data().items():
        print(
            dx,
            len(rows),
            len({g.upper().strip() for g in rows}),
            [g for g in rows if not re.fullmatch("[A-Za-z][A-Za-z0-9-]*", g)][:70],
        )
        print(
            "nonuppercase",
            sum(g != g.upper() for g in rows),
            [g for g in rows if g != g.upper()][:20],
        )
        print(
            "missing id",
            sum(not r["protein_ids"] for r in rows.values()),
            "n quant",
            Counter(r["n_quantified"] for r in rows.values()),
        )
        print(
            [
                (g, r["row"], r["fc"], r["passed"], r["n_quantified"], r["protein_ids"])
                for g, r in rows.items()
                if g
                in {
                    "S100A8",
                    "S100A9",
                    "S100A12",
                    "CD3D",
                    "LYZ",
                    "CD2",
                    "STAT1",
                    "ICAM1",
                    "IFI16",
                    "IL32",
                    "THBS1",
                }
            ]
        )
        print(
            "ambiguous IDs",
            [
                (g, r["protein_ids"])
                for g, r in rows.items()
                if not isinstance(r["protein_ids"], str)
            ][:10],
        )
