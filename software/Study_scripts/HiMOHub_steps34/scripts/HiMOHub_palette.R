# Original study colours for historical QC reports.
himohub_palette <- list(
  categorical = c(
    "#726BAE", "#C7AED5", "#F7DBF0", "#EA945A", "#60A897", "#F5BC6E",
    "#86A667", "#276D9F", "#6488B9", "#ACD48A", "#A5AA99", "#E5948E",
    "#E05F48", "#5D88BF", "#78C4D4", "#8AB6D6"
  ),
  cell_type = c(
    "B cells" = "#EA945A", "Endothelial cells" = "#86A667",
    "Epithelial cells" = "#E05F48", "Fibroblasts" = "#60A897",
    "Mast cells" = "#6488B9", "Mural cells" = "#ACD48A",
    "Myeloid cells" = "#8AB6D6", "NK" = "#726BAE",
    "Plasma cells" = "#F5BC6E", "Proliferative T cells" = "#E5948E",
    "T" = "#C7AED5"
  ),
  # 仅保留配色顺序，使用时按实际研究设计给分组命名。
  groups = c("#8AB6D6", "#F5BC6E", "#E05F48"),
  expression = grDevices::colorRampPalette(c("white", "#276D9F"))(100)
)
