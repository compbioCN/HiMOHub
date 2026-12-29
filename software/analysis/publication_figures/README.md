# Manuscript figures

[Guide to all 52 figures](../../../docs/figures.md) · [Current index](figures.tsv) · [Original plate checksums](assembly/inputs.tsv) · [Software environment](../../../docs/environment.md)

Use the manuscript key for a Source Data workbook and the output PDF. For an archived table, follow the corresponding `archive_keys` and `archive_tables` fields. A PDF can combine several earlier analyses. For instance, the clinical comparisons in the present Figure 7 originated in Figure 8. The [original master index](legacy_figures.tsv) is retained for the [earlier layout cleanup](work/no_rules/publish_pdf.py).

## Assemble the plates

Run from the repository root with [checks.txt](../../../requirements/checks.txt) installed. Supply the current Source Data workbooks and the original PDF inputs listed in [inputs.tsv](assembly/inputs.tsv). The original directory contains `Submission/Figures`, `Submission/Extended_Data` and `Submission/Supplementary_Figures`. It is separate from the current submission. The PDF inputs and licensed Arial fonts are external to GitHub and the Zenodo summary archive.

```bash
export ARIAL_DIR=/path/to/directory/containing/Arial
export HIMOHUB_ARIAL_DIR="$ARIAL_DIR"
python -B tools/export_figures.py --source-data /path/to/Source_Data --figure Fig2 --output /tmp/programs
python -B tools/export_figures.py --source-data /path/to/Source_Data \
  --original /path/to/original --output /tmp/plates --submission /path/to/Submission
```

Set `ARIAL_DIR` to the directory holding `ARIAL.TTF` and `ARIALBD.TTF`. Use an empty output directory. The first command draws Figure 2 from its workbook alone. The second assembles all 52 plates, checks the hashes of the supplied current PDFs and compares every output page to its counterpart in RGB at 144 dpi. Omit `--submission` if the current PDFs are unavailable. Equivalent PDF renderings can differ in metadata and byte order.

| Current figure | Original PDF input | Assembly |
| --- | --- | --- |
| Fig1 | Fig1 | [Add the mapping and portal panel](assembly/atlas.py) from the current Fig1 workbook |
| Fig2 | None | [Draw recurrent programs](assembly/programs.py) from Fig2 |
| Fig3 | Fig3 | [Add lineage evidence](assembly/lineages.py) using EDFig5 |
| Fig4 | Fig5 and Fig6 | [Combine epithelial composition and IL1R2 panels](assembly/composition.py) |
| Fig5 | Fig7 | [Add protein and spatial comparisons](assembly/spatial.py) using Fig5 and EDFig6 |
| Fig6 | Fig4 | Retain the original plate |
| Fig7 | Fig8 | [Assemble intestinal site and blood comparisons](assembly/injury.py) using Fig7 |
| Extended Data | EDFig1, 10, 2, 5, 6, 7, 4, 3, 8 and 9 in that order | Keep the plotted content and update PDF titles |
| Supplementary | SupFig1 through SupFig35 | Keep the original files |

The [export tool](../../../tools/export_figures.py) checks the original inputs used in each assembly. For a different data release, review the [source workbook construction](../Source_workbooks.md), panel-specific plotting programs and hashes before exporting. The [numerical checks](../../../docs/REPRODUCE.md) test the underlying results separately.
