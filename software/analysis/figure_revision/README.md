# Replacement panels and booklet assembly

Use the [publication environment](../publication_figures/README.md). The seven small files in `figure/inputs` contain aggregate estimates. Stage the archived single-page PDFs from the portal figure collection in that same directory. The script expects the page geometry of the original plates.

| Archived PDF input | Current figure using the revised panels |
| --- | --- |
| `Fig4.pdf` | Figure 6, reliability of the intensity and bias comparison |
| `Fig7.pdf` | Figure 5, spatial allocation of transcripts |
| `Fig8.pdf` | Figure 7, regional intestinal injury |

See the [52-figure index](../publication_figures/figures.tsv) for the current figure files. The revised spatial plate uses the [spatial workbooks figure renderer](../../Program_evidence/draw49.py). The earlier shared and regional plots are in [shared response](../shared_response_figures/README.md).

```bash
python -B figure/draw55.py output
python -B plates55.py output legends.json booklet.pdf
```

The first command redraws selected panels with the validation summaries. It uses the original PDF geometry. PyMuPDF 1.28.2 reproduced the three reference renderings at default resolution. PyMuPDF 2.1 changed some line caps in the historical `Fig4.pdf` while leaving the text unchanged.

The optional second command composes a separate PDF booklet from supplied one-page figures. Supply `ARIALI.TTF` as well as the regular and bold Arial faces. The original validation code inherited its figure drawing functions from spatial workbooks. The functions are included directly here, with document editing and distribution removed. The legend JSON maps a file stem such as `Fig4` to a two-item array of title and body strings. JSON order determines the page order. Booklet labels follow the supplied file stems. The original PDFs, manuscript text and fonts are external inputs.
