#!/usr/bin/env Rscript
# phylotree.R - Galaxy wrapper for phylogenetic tree + Venn diagram analysis
# Fixed version of tree.R:
#   - Parameterized all inputs/outputs via command line arguments
#   - Fixed undefined tax_table_filtered -> node_metadataraw
#   - Removed duplicate variable overwrite (THSD/RSD blocks merged)
#   - Removed duplicate library() calls
#   - FastTree called via system PATH (configurable)

suppressPackageStartupMessages({
  library(optparse)
  library(readr)
  library(Biostrings)
  library(ape)
  library(DECIPHER)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(ggtree)
  library(ggtreeExtra)
  library(treeio)
  library(UpSetR)
  library(ggVennDiagram)
})

# ----------------------- 命令行参数定义 -------------------------
option_list <- list(
  make_option("--otu_table",     type = "character", help = "OTU丰度表 CSV（行名为OTU编号）"),
  make_option("--network_edge",  type = "character", help = "网络边文件 CSV（source,target,weight,cor）"),
  make_option("--network_node",  type = "character", help = "网络节点文件 CSV（第一列为id，含Division列）"),
  make_option("--fasta",         type = "character", help = "OTU序列 FASTA 文件"),
  make_option("--taxonomy",      type = "character", help = "分类学信息表（制表符分隔，第一列为Pro_xxx ID）"),
  make_option("--output_tree",   type = "character", default = "tree_output.jpg",  help = "系统发育树输出图片路径"),
  make_option("--output_venn",   type = "character", default = "venn_output.jpg",  help = "维恩图输出图片路径"),
  make_option("--fasttree_path", type = "character", default = "FastTree", help = "FastTree 可执行文件路径（默认：FastTree）"),
  make_option("--width_tree",    type = "double",    default = 8,   help = "树图宽度（英寸，默认8）"),
  make_option("--height_tree",   type = "double",    default = 8,   help = "树图高度（英寸，默认8）"),
  make_option("--width_venn",    type = "double",    default = 9,   help = "维恩图宽度（英寸，默认9）"),
  make_option("--height_venn",   type = "double",    default = 9,   help = "维恩图高度（英寸，默认9）"),
  make_option("--dpi",           type = "integer",   default = 300, help = "输出图片DPI（默认300）")
)

parser <- OptionParser(option_list = option_list,
                       description = "Phylogenetic tree + Venn diagram analysis for 16S/18S co-network data")
args   <- parse_args(parser)

# 参数校验
required_args <- c("otu_table", "network_edge", "network_node", "fasta", "taxonomy")
for (arg in required_args) {
  if (is.null(args[[arg]])) {
    stop(paste0("缺少必需参数: --", arg))
  }
  if (!file.exists(args[[arg]])) {
    stop(paste0("文件不存在: ", args[[arg]]))
  }
}

cat("=== 系统发育树分析开始 ===\n")
cat("OTU表:", args$otu_table, "\n")
cat("边文件:", args$network_edge, "\n")
cat("节点文件:", args$network_node, "\n")
cat("序列文件:", args$fasta, "\n")
cat("分类表:", args$taxonomy, "\n\n")

# ----------------------- 数据读取与预处理 -------------------------
cat("Step 1: 读取数据...\n")

# 读取OTU丰度表（行名为OTU编号）
otu_table <- read.csv(args$otu_table, row.names = 1, check.names = FALSE)

# 转换为相对丰度百分比（按列标准化）
rel_otu <- as.data.frame(apply(otu_table, 2, function(x) x / sum(x) * 100))

# 计算各OTU的平均相对丰度
rel_otu$Mean_Abundance <- rowMeans(rel_otu)
otu_abun_avg <- rel_otu[, "Mean_Abundance", drop = FALSE]

# 读取网络数据文件
network_dataraw <- read.csv(args$network_edge, check.names = FALSE)
network_dataraw <- network_dataraw[, c("source", "target", "weight", "cor")]

# 读取网络节点文件
network_node_raw <- read.csv(args$network_node, check.names = FALSE)
colnames(network_node_raw)[1] <- "id"

# 读取网络节点ID（仅保留Pro_前缀节点用于系统发育树）
node_df <- network_node_raw

# ----------------------- 序列处理与比对 -------------------------
cat("Step 2: 序列处理与比对...\n")

# 读取OTU序列文件（FASTA格式）
sequences2 <- readDNAStringSet(args$fasta)

# 提取网络数据中的Pro节点ID
pro_columns <- grep("^Pro_", node_df$id, value = TRUE)
cat("  找到 Pro_ 节点数:", length(pro_columns), "\n")

# 转换ID格式：Pro_123 -> OTU_123
otu_names <- gsub("^Pro_", "OTU_", pro_columns)

# 筛选有效OTU序列（仅保留网络数据中存在的OTU）
valid_sequences <- sequences2[names(sequences2) %in% otu_names]
cat("  有效序列数:", length(valid_sequences), "\n")

if (length(valid_sequences) < 3) {
  stop("有效序列数不足（<3），无法构建系统发育树。请检查网络节点ID与FASTA序列名是否匹配。")
}

# 多序列比对（使用DECIPHER包）
cat("  多序列比对中...\n")
alignment <- AlignSeqs(DNAStringSet(valid_sequences), anchor = NA)

# 输出比对结果到临时FASTA文件
alignment_file <- tempfile(fileext = ".fasta")
write.dna(alignment, file = alignment_file, format = "fasta")

# ----------------------- 系统发育树构建 -------------------------
cat("Step 3: 构建系统发育树...\n")

tree_file <- tempfile(fileext = ".nwk")

# 调用FastTree构建系统发育树
fasttree_cmd <- paste(args$fasttree_path, alignment_file, ">", tree_file, "2>/dev/null")
ret_code <- system(fasttree_cmd)

if (!file.exists(tree_file) || file.size(tree_file) == 0) {
  stop(paste("FastTree 运行失败。命令:", fasttree_cmd,
             "\n请确认 FastTree 已安装并在 PATH 中（或通过 --fasttree_path 指定）。"))
}
cat("  系统发育树构建成功\n")

# 读取Newick格式的进化树文件
tree <- read.tree(tree_file)

# ----------------------- 分类信息整合 -------------------------
cat("Step 4: 整合分类信息...\n")

# 读取分类学信息表（第一列为 OTU 编号，支持 OTU_xxx 或数字格式）
tax_table <- read.delim(
  file        = args$taxonomy,
  header      = TRUE,
  row.names   = 1,
  check.names = FALSE,
  strip.white = TRUE
)

# 自动兼容两种格式：
#   旧格式：第一列为 Pro_xxx（与网络节点ID相同）
#   新格式：第一列为 OTU_xxx（与FASTA序列名相同）
if (any(grepl("^Pro_", rownames(tax_table)))) {
  # 旧格式：按 Pro_xxx 匹配，再转换为 OTU_xxx
  taxa <- tax_table[rownames(tax_table) %in% pro_columns, , drop = FALSE]
  rownames(taxa) <- gsub("^Pro_", "OTU_", rownames(taxa))
  cat("  分类表格式：Pro_xxx（已自动转换为OTU_xxx）\n")
} else {
  # 新格式：直接按 OTU_xxx 匹配
  taxa <- tax_table[rownames(tax_table) %in% otu_names, , drop = FALSE]
  cat("  分类表格式：OTU_xxx\n")
}

# ----------------------- 数据可视化准备 -------------------------
cat("Step 5: 准备可视化数据...\n")

# 数据清洗与格式转换
taxa_clean <- taxa %>%
  rownames_to_column(var = "OTU_ID")

# 筛选目标OTU的丰度数据
target_otus <- taxa_clean$OTU_ID
otu_abun_avg_filter <- otu_abun_avg[rownames(otu_abun_avg) %in% target_otus, , drop = FALSE]

# 丰度数据格式转换
otu_clean <- otu_abun_avg_filter %>%
  tibble::rownames_to_column(var = "OTU_ID") %>%
  dplyr::rename(Abundance = Mean_Abundance)

# 合并系统发育树与分类数据
tree_data <- as_tibble(tree) %>%
  left_join(taxa_clean, by = c("label" = "OTU_ID"))

# 转换丰度数据为长格式（适合ggplot2）
otu_long <- otu_clean %>%
  pivot_longer(-OTU_ID, names_to = "Sample", values_to = "Abundance")

# ----------------------- 可视化实现 -------------------------
cat("Step 6: 绘制系统发育树...\n")

# 定义门级分类颜色方案
division_colors <- c(
  "Bacteroidetes"                = "#1f77b4",
  "Firmicutes"                   = "#ff7f0e",
  "Euryarchaeota"                = "#2ca02c",
  "Actinobacteria"               = "#5fb083",
  "Cloacimonetes"                = "#27d0d6",
  "Unclassified"                 = "#d62728",
  "Synergistetes"                = "#95c959",
  "Chloroflexi"                  = "#c9a059",
  "Planctomycetes"               = "#8472d6",
  "Atribacteria"                 = "#752246",
  "Proteobacteria"               = "#E8DC84",
  "Verrucomicrobia"              = "#C4D479",
  "Acidobacteria"                = "#93C27C",
  "Chlamydiae"                   = "#7CC2B2",
  "Armatimonadetes"              = "#7C9FC2",
  "Candidatus Saccharibacteria"  = "#9C7CC2",
  "SR1"                          = "#0f7ea3",
  "Fungi"                        = "#7D7377",
  "Metazoa"                      = "#203957",
  "Chlorophyta"                  = "#806819",
  "Sagenista"                    = "#76B7B2",
  "Mesomycetozoa"                = "#9C755F",
  "Chrompodellids"               = "#B07AA1",
  "Ciliophora"                   = "#59A14F"
)

# 构建基础环形系统发育树
enhanced_tree <- ggtree(tree,
                        layout       = "circular",
                        size         = 0.6,
                        branch.length = "none") %<+%
  tree_data +
  geom_tippoint(aes(color = Division),
                size  = 2,
                alpha = 0.8) +
  scale_color_manual(values = division_colors,
                     name   = "Division",
                     na.value = "grey50")

# 添加分支长度气泡图（注意：branch.length="none"时数据仍可用）
enhanced_tree <- enhanced_tree +
  geom_nodepoint(
    aes(size = ifelse(!is.null(branch.length) & !is.na(branch.length) & branch.length > 0.02,
                      branch.length, NA)),
    color = "gray40",
    alpha = 0.5
  ) +
  scale_size_continuous(range = c(0.5, 3), name = "Branch length") +
  guides(
    color = guide_legend(order = 1),
    fill  = guide_legend(order = 2),
    size  = guide_legend(order = 3)
  )

# -------- 提取真核生物节点并构建外圈相关性数据 --------

# 定义目标真菌门
target_fungi <- c("Fungi")
# 定义其他真核门（第二外圈）
target_euk <- c("Metazoa", "Chlorophyta", "Sagenista", "Mesomycetozoa",
                "Chrompodellids", "Ciliophora", "Unclassified")

# 从节点文件获取真菌/真核OTU的id（EUK_前缀）
fungi_ids     <- node_df %>%
  filter(Division %in% target_fungi) %>%
  select(id) %>%
  distinct()

euk_ids <- node_df %>%
  filter(Division %in% target_euk) %>%
  select(id, Division) %>%
  distinct()

# 提取与真菌相关的Pro_节点连边
sub_net_fungi <- network_dataraw %>%
  filter(source %in% fungi_ids$id) %>%
  mutate(Division = "Fungi") %>%
  mutate(target = paste0("OTU_", gsub("^Pro_", "", target))) %>%
  filter(target %in% unique(enhanced_tree$data$label)) %>%
  distinct(target, .keep_all = TRUE)

# 提取与其他真核生物相关的Pro_节点连边
# 通过join获取每行实际的Division值（避免rep()循环赋值歧义）
sub_net_euk <- network_dataraw %>%
  filter(source %in% euk_ids$id) %>%
  left_join(euk_ids, by = c("source" = "id")) %>%
  mutate(target = paste0("OTU_", gsub("^Pro_", "", target))) %>%
  filter(target %in% unique(enhanced_tree$data$label)) %>%
  distinct(target, .keep_all = TRUE)

# 合并两个数据框
sub_net_combined <- bind_rows(sub_net_fungi, sub_net_euk) %>%
  rename(Correlation_Group = Division)

# 定义单圈层绘制函数
plot_circle <- function(data, group, offset_value) {
  geom_fruit(
    data    = data %>% filter(Correlation_Group == group),
    geom    = geom_point,
    mapping = aes(y = target, shape = cor, color = Correlation_Group),
    size    = 2,
    offset  = offset_value
  )
}

# 构建带外圈相关性点的树图
all_groups <- c("Fungi", "Unclassified", "Metazoa", "Chlorophyta",
                "Sagenista", "Mesomycetozoa", "Chrompodellids", "Ciliophora")

tree_plot <- enhanced_tree
for (grp in all_groups) {
  if (any(sub_net_combined$Correlation_Group == grp)) {
    tree_plot <- tree_plot + plot_circle(sub_net_combined, grp, 0.04)
  }
}

tree_plot <- tree_plot +
  scale_shape_manual(
    values = c("pp" = 19, "np" = 1),
    name   = "Correlation"
  ) +
  theme(
    legend.position = "right",
    legend.title    = element_text(face = "bold"),
    panel.spacing   = unit(12, "lines")
  ) +
  guides(
    color = guide_legend(order = 1),
    shape = guide_legend(order = 2)
  )

# 添加丰度柱状图外圈
enhanced_tree_bar <- tree_plot +
  geom_fruit(
    data    = otu_long,
    geom    = geom_col,
    mapping = aes(x = Abundance, y = OTU_ID, fill = Sample),
    pwidth  = 0.3,
    offset  = 0.05,
    orientation = "y",
    axis.params = list(
      axis      = "x",
      text.size = 2,
      line.size = 0.2,
      vjust     = 0.5
    )
  ) +
  scale_fill_viridis_d(option = "D", name = "Abundance") +
  theme(
    legend.position = "right",
    legend.title    = element_text(face = "bold", size = 8),
    legend.text     = element_text(size = 6),
    plot.margin     = unit(c(1, 2, 1, 2), "cm")
  )

# 保存系统发育树图（强制 JPEG 格式，兼容 Galaxy 使用 .dat 临时文件名的情况）
cat("  保存树图到:", args$output_tree, "\n")
ggsave(
  filename = args$output_tree,
  plot     = enhanced_tree_bar,
  device   = "jpeg",
  width    = args$width_tree,
  height   = args$height_tree,
  dpi      = args$dpi
)

# ----------------------- 维恩图 -------------------------
cat("Step 7: 绘制维恩图...\n")

edge_df     <- network_dataraw
taxonomy_df <- node_df  # 使用已读取的节点文件（第一列已为id）

# 过滤有效边（EUK_源节点 -> Pro_目标节点）
filtered_edge <- filter(
  edge_df,
  grepl("^EUK_\\d+", source),
  grepl("^Pro_\\d+", target)
)

# 合并分类信息（使用Phylum作为分类层级）
if (!"Phylum" %in% colnames(taxonomy_df)) {
  cat("  警告：节点文件中未找到 Phylum 列，尝试使用 Division 列...\n")
  if ("Division" %in% colnames(taxonomy_df)) {
    taxonomy_df$Phylum <- taxonomy_df$Division
  } else {
    stop("节点文件中既无 Phylum 列也无 Division 列，无法生成维恩图。")
  }
}

merged_data <- left_join(
  filtered_edge,
  select(taxonomy_df, id, Phylum),
  by = c("source" = "id")
)

# 增强型数据预处理：构建 presence/absence 矩阵
prepare_upset_data <- function(data_type = "all") {
  sanitize_colnames <- function(names) {
    gsub("[^[:alnum:]]", "_", names) %>% make.names(unique = TRUE)
  }

  filtered_data <- if (data_type != "all") {
    subset(merged_data, cor == data_type) %>%
      dplyr::filter(!is.na(Phylum))
  } else {
    merged_data %>% dplyr::filter(!is.na(Phylum))
  }

  if (nrow(filtered_data) == 0) {
    return(NULL)
  }

  processed_data <- filtered_data %>%
    dplyr::group_by(target, Phylum) %>%
    dplyr::summarise(presence = as.integer(any(!is.na(weight))), .groups = "drop") %>%
    tidyr::pivot_wider(
      id_cols     = target,
      names_from  = Phylum,
      values_from = presence,
      values_fill = 0L
    ) %>%
    as.data.frame()

  colnames(processed_data) <- sanitize_colnames(colnames(processed_data))

  final_matrix <- processed_data %>%
    tibble::column_to_rownames("target") %>%
    as.matrix()
  storage.mode(final_matrix) <- "integer"

  if (ncol(final_matrix) < 2) {
    warning("数据维度不足（<2 个门类），跳过维恩图")
    return(NULL)
  }

  return(final_matrix)
}

total_matrix <- prepare_upset_data(data_type = "all")

if (!is.null(total_matrix)) {
  # 构建维恩图
  venn_list <- lapply(colnames(total_matrix), function(col) {
    rownames(total_matrix)[total_matrix[, col] == 1]
  })
  names(venn_list) <- colnames(total_matrix)

  venn_plot <- ggVennDiagram(
    venn_list,
    category.names = names(venn_list),
    label_alpha    = 0,
    edge_size      = 0.8
  ) +
    scale_fill_gradient(low = "#D1E0F0", high = "#56B4E9") +
    theme_void() +
    labs(title = "") +
    theme(plot.title = element_text(hjust = 0.5, size = 26, face = "bold"))

  cat("  保存维恩图到:", args$output_venn, "\n")
  ggsave(
    filename = args$output_venn,
    plot     = venn_plot,
    device   = "jpeg",
    width    = args$width_venn,
    height   = args$height_venn,
    dpi      = args$dpi
  )
} else {
  cat("  跳过维恩图（数据不足）\n")
  # 生成空白占位图（使用 jpeg 保持格式一致）
  jpeg(args$output_venn, width = args$width_venn * args$dpi,
       height = args$height_venn * args$dpi, res = args$dpi)
  plot.new()
  text(0.5, 0.5, "No data available for Venn diagram", cex = 2)
  dev.off()
}

cat("\n=== 分析完成 ===\n")
cat("树图输出:", args$output_tree, "\n")
cat("维恩图输出:", args$output_venn, "\n")
