# HiMOHub publication palette and panel typography.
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

# 所有字号以最终刊印尺寸的 pt 计。适用于 HiMOHub 论文图。
# 主图、扩展图和补充图用留白与对齐划分面板和组别，省略装饰性分隔线。
# 保留坐标轴、统计参考线、置信区间和表示数据关系的连线。
himohub_figure_style <- list(
  language = "en",
  family = "Arial",
  text_colour = "#000000",
  panel_tags = LETTERS,
  min_main_panels = NULL, # 按每张图的研究问题和最终版面分别安排
  tag_face = "bold",
  tag_position = "top-left",
  size_pt = c(tag = 14, axis_title = 10, label = 10, tick = 9,
              legend = 9, annotation = 9, minimum = 9),
  subtitle = NULL,
  caption = NULL,
  inset_table = FALSE
)
