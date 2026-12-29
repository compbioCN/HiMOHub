# Publication figures and plotting code

[figures.tsv](figures.tsv) lists all **8 main figures, 10 Extended Data figures and 35 supplementary figures** in the final reading order. The titles and numbering use the 53-page collection. The earlier [51-figure map](../Figure_numbers.tsv) is retained for tracing historical analyses.

* `key` gives the current file stem. `source_workbook` identifies its Source Data file. The corresponding XLSX files and figure PDFs are external to this source checkout.
* `analysis_key` identifies the working plot or series. `sources` lists the original drawing, assembly or source-table scripts relative to `software/analysis`. A vertical bar separates paths. `inputs` explains the calculation or earlier plate needed.
* `master_sha256` identifies the exact single-page PDF used in final processing. `workbook_sha256` and `final_sha256` identify the archived workbook and final PDF. Independently saved PDFs can differ in compression or internal identifiers while rendering identically.
* `layout_strokes` counts the reviewed divider lines removed in each figure. [layout_strokes.tsv](work/no_rules/layout_strokes.tsv) gives the audit coordinates in the assembled reading copy. Its page numbers refer to that copy. Use the figure key for joins.

Earlier file stems can refer to different figures. For example, the clinical and agent F9 evidence graphic is Extended Data Fig. 10. The platform and mapping analysis is Supplementary Fig. 35. portal figure restored this ordering. Figure 1 uses the atlas master and the figure assembly registration panel.

## Environment and entry points

Run commands from a writable copy of `software/analysis` using the [study environment](../requirements.txt), Matplotlib, PyMuPDF, fonttools, Pillow and lxml. Set `ARIAL_DIR` to a directory containing licensed `ARIAL.TTF` and `ARIALBD.TTF`. Set `HIMOHUB_ARIAL_DIR` to the same path for the earlier plotting modules. Font files are excluded. PyMuPDF 1.28.2 was used to check the panel replacements. Later versions can render line caps differently during redaction.

| Step | Role |
| --- | --- |
| [32](../figure_drawing/README.md) | Historical source tables and revised axis ranges |
| [35](../figure_assembly/README.md) | Figure 1E, Extended Data Fig. 5, Supplementary Fig. 20 and adjusted-value labels |
| [40](../shared_response_figures/README.md) | Shared responses, lineage rankings, regional injury, blood and spatial evidence |
| [54](../portal_figure/SupFig35_draw.py) | Rebuild Supplementary Fig. 35 directly from its workbook |
| [55](../figure_revision/README.md) | Updated panels in Figures 4, 7 and 8, plus a separate booklet renderer |
| [56](work/no_rules/publish_pdf.py) | Remove reviewed layout strokes from the designated master PDFs and check the result |

```bash
export HIMOHUB_ARIAL_DIR="$ARIAL_DIR"
export MPLBACKEND=Agg
python -B portal_figure/SupFig35_draw.py Source_Data/SupFig35.xlsx SupFig35.pdf
python -B publication_figures/work/no_rules/publish_pdf.py Masters Figures_final
```

The two commands are independent. The second expects the **original, pre-cleanup** PDFs in `Masters/Figures/Fig1.pdf` through `Fig8.pdf`, `Masters/Extended_Data/EDFig1.pdf` through `EDFig10.pdf` and `Masters/Supplementary_Figures/SupFig1.pdf` through `SupFig35.pdf`. Use a separate empty output directory. The script checks the input hashes first because path numbers belong to those exact PDF streams. It preserves vector paths and verifies text, fonts, annotations, images and pixels outside the selected bounds. It never edits an input file.

A check against the archived masters removed 138 reviewed strokes in 25 of 53 figures. Rendering each processed page with the same PyMuPDF defaults produced the same pixels as the final archived individual PDFs. The remaining 28 files were copied unchanged. This check begins with assembled plates. Complete model refitting still requires the corresponding research records.
