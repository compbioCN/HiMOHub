"""Score two artificial expression profiles against all 85 HiMOHub gene sets."""
from collections import defaultdict
from csv import DictReader
from math import log1p
from pathlib import Path
from statistics import fmean
import sys


CATALOG = Path(__file__).resolve().parents[1] / "software/Reference_mapping/ref51/program_genes.tsv"


def demo():
    panels = defaultdict(list)
    with CATALOG.open(encoding="utf-8", newline="") as file:
        for row in DictReader(file, delimiter="\t"):
            panels[row["program"]].append(row["gene"])
    genes = sorted({gene for panel in panels.values() for gene in panel})
    targets = ["Interferon response", "S100 inflammatory response"]
    if len(panels) != 85 or len(genes) < 100:
        raise ValueError("Unexpected marker catalog.")
    # Both test profiles have every program gene, plus identical background counts.
    profiles = []
    for target in targets:
        counts = {g: (8 if g in panels[target] else 1) for g in genes}
        library = sum(counts.values())
        norm = {g: log1p(10_000 * c / library) for g, c in counts.items()}
        profiles.append({name: fmean(norm[g] for g in panel) for name, panel in panels.items()})
    if not all(profiles[i][target] > profiles[1-i][target] for i, target in enumerate(targets)):
        raise ValueError("Synthetic positive controls failed.")
    return profiles


if __name__ == "__main__":
    a, b = demo()
    print("program\tsynthetic_IFN\tsynthetic_S100")
    for name in a:
        print(f"{name}\t{a[name]:.7f}\t{b[name]:.7f}")
