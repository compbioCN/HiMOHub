"""Verify the PDF exports after the count checks (requires PyMuPDF)."""

import csv
import re
from pathlib import Path
import pymupdf

root = Path(__file__).resolve().parent
for stem in ("Atlas_global", "Atlas_global_main", "Atlas_subtypes_named"):
    pdf = pymupdf.open(root / (stem + ".pdf"))
    if stem == "Atlas_global_main":
        expected = {1: [23031807]}
    elif stem == "Atlas_global":
        expected = {
            1: [
                int(r["profiles"])
                for r in csv.DictReader((root / (stem + "_panels.tsv")).open(), delimiter="\t")
            ]
        }
    else:
        groups = {}
        for r in csv.DictReader((root / (stem + "_key.tsv")).open(), delimiter="\t"):
            sheet = groups.setdefault(int(r["sheet"]), {})
            sheet[r["panel"]] = sheet.get(r["panel"], 0) + int(r["count"])
        expected = {i: list(group.values()) for i, group in groups.items()}
    assert len(pdf) == len(expected)
    minimum = float("inf")
    for i, page in enumerate(pdf, 1):
        text = page.get_text()
        assert not re.search(
            r"unassigned|unknown|unresolved|unclassified|undetermined|\b\w+\.00\b", text, re.I
        )
        for count in expected[i]:
            assert f"({count:,})" in text, (stem, i, count)
        spans = [
            s
            for b in page.get_text("dict", flags=pymupdf.TEXTFLAGS_TEXT)["blocks"]
            for line in b["lines"]
            for s in line["spans"]
        ]
        assert {s["font"] for s in spans} == {"ArialMT", "Arial-BoldMT"}
        assert all(s["color"] in (0, 0xFFFFFF) and page.rect.contains(s["bbox"]) for s in spans)
        minimum = min(minimum, min(s["size"] for s in spans))
        assert minimum >= 8.999
    print(
        f"{stem}  {len(pdf)} pages  Arial Regular/Bold  min {minimum:.2f} pt  totals checked  no placeholder labels"
    )
