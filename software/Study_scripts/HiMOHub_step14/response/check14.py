import qa_pdf as qa
import csv

issues, docs, images = qa.audit("S17", qa.D / "output")
print(issues[:15])
qa.table(
    __import__("pathlib").Path("audit_S17.tsv"), ["panel", "severity", "type", "detail"], issues
)
qa.table(
    __import__("pathlib").Path("audit_S17_files.tsv"),
    [
        "document",
        "glyphs",
        "fonts",
        "min_pt",
        "max_pt",
        "raster_images",
        "min_dpi",
        "minimum_text_margin_pt",
    ],
    docs,
)
assert not issues
