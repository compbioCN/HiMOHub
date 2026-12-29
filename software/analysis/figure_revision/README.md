# Replacement panels and booklet assembly

Use the [publication environment](../publication_figures/README.md). The seven small files in `figure/inputs` contain aggregate estimates. Stage the preceding single-page `Fig4.pdf`, `Fig7.pdf` and `Fig8.pdf` in that same directory. These pre-replacement plates come from the portal figure working collection. The revised spatial plate uses the [spatial workbooks figure renderer](../../Program_evidence/draw49.py). The earlier shared and regional plots are in [shared response](../shared_response_figures/README.md).

```bash
python -B figure/draw55.py output
python -B plates55.py output legends.json booklet.pdf
```

The first command redraws selected panels with the validation summaries. It uses the original PDF geometry. PyMuPDF 1.28.2 reproduced the three reference renderings at default resolution. PyMuPDF 2.1 changed some line caps in Figure 4 while leaving the text unchanged.

The optional second command composes a separate PDF booklet from supplied one-page figures. Supply `ARIALI.TTF` as well as the regular and bold Arial faces. The original validation code inherited its figure drawing functions from spatial workbooks. The functions are included directly here, with document editing and distribution removed. The legend JSON maps a file stem such as `Fig4` to a two-item array of title and body strings. JSON order determines the page order. Booklet labels use the current file stems. The original PDFs, manuscript text and fonts are external inputs.
