
library(readr)        # 数据读取
library(Biostrings)   # 生物序列处理
library(msa)          # 多序列比对
library(ape)          # 系统发育分析
library(DECIPHER)     # 序列处理工具
library(phylobase)    # 系统发育数据结构
library(dplyr)
library(ggtreeExtra)
library(ggtree)

setwd("/Users/weiweicai/Library/CloudStorage/OneDrive-个人/BJTU/experiments/zhaojing/article/wr/新作图/拼图/图4")

#----------------------- 数据读取与预处理 -------------------------
# 读取OTU丰度表（行名为OTU编号）thsd
otu_table <- read.csv("THSD/filtered_otu_THSD_20250830_1204.csv", row.names = 1)


# 读取OTU丰度表（行名为OTU编号）rsd
otu_table <- read.csv("RSD/filtered_otu_RSD_20250830_1204.csv", row.names = 1)

# 转换为相对丰度百分比（按列标准化）
rel_otu <- as.data.frame(apply(otu_table, 2, function(x) x/sum(x)*100))

# 计算各OTU的平均相对丰度
rel_otu$Mean_Abundance <- rowMeans(rel_otu)
otu_abun_avg <- rel_otu[,"Mean_Abundance", drop=FALSE]  # 提取平均值列

# for thsd
# 读取网络数据文件 thsd
network_file <- "THSD/THSD_cor.txt"
network_dataraw <- read.delim(network_file, row.names = 1)

# 读取网络节点ID文件 thsd
network1618 <- "THSD/node_id_THSD1618.txt"
network_1618node <- read_tsv(network1618)

# for rsd
# 读取网络数据文件 rsd
network_file <- "RSD/RSD_cor.txt"
network_dataraw <- read.delim(network_file, row.names = 1)

# 读取网络节点ID文件 rsd
network1618 <- "RSD/rsd1618node_id.txt"
network_1618node <- read_tsv(network1618)

#----------------------- 序列处理与比对 -------------------------
# 读取OTU序列文件（FASTA格式）
sequence_filein <- "Galaxy382-[Unoise_otu_seq.fasta].fasta"
sequences2 <- readDNAStringSet(sequence_filein)

# 提取网络数据中的Pro节点ID
pro_columns <- grep("^Pro_", network_1618node$id, value = TRUE)

# 转换ID格式：Pro_123 -> OTU_123
otu_names <- gsub("Pro_", "OTU_", pro_columns)

# 筛选有效OTU序列（仅保留网络数据中存在的OTU）
valid_sequences <- sequences2[names(sequences2) %in% otu_names]

# 多序列比对（使用DECIPHER包）
alignment <- AlignSeqs(DNAStringSet(valid_sequences), anchor = NA)

# 输出比对结果到FASTA文件
write.dna(alignment, file = "alignment.fasta", format = "fasta")

#----------------------- 系统发育树构建 -------------------------
# FastTree路径配置
fasttree_path <- "/opt/homebrew/bin/FastTree"
input_file <- "alignment.fasta"
output_file <- "fasttree.nwk"

# 调用FastTree构建系统发育树（通过系统命令）
system(paste("/opt/homebrew/bin/FastTree", input_file, ">", output_file))

# 验证树文件生成
if (file.exists(output_file)) {
  cat("系统发育树已生成：", output_file, "\n")
} else {
  cat("FastTree 运行失败，请检查输入文件和路径。\n")
}

# 读取Newick格式的进化树文件
fasttree <- read.tree("fasttree.nwk")
tree <- fasttree  # 创建副本用于后续分析


#----------------------- 分类信息整合 -------------------------
# 读取分类学信息表 thsd
tax_table <- read.delim(
  file = "THSD/thsd all node taxa.txt", 
  header = TRUE,
  row.names = 1,
  check.names = FALSE,
  strip.white = TRUE
)

# 读取分类学信息表 rsd
tax_table <- read.delim(
  file = "RSD/rsd all node taxa.txt", 
  header = TRUE,
  row.names = 1,
  check.names = FALSE,
  strip.white = TRUE
)


# 筛选与网络数据匹配的分类信息
taxa <- tax_table[rownames(tax_table) %in% pro_columns, ]
rownames(taxa) <- gsub("Pro_", "OTU_", rownames(taxa))  # 统一ID格式

#----------------------- 数据可视化准备 -------------------------
# 加载可视化相关包
library(ggtree)
library(ggplot2)
library(tidyr)
library(dplyr)
library(treeio)
library(ggtreeExtra)

# 数据清洗与格式转换
taxa_clean <- taxa %>%
  rownames_to_column(var = "OTU_ID")  # 行名转为列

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

#----------------------- 可视化实现 -------------------------
# 定义门级分类颜色方案
division_colors <- c(
  "Bacteroidetes" = "#1f77b4",
  "Firmicutes" = "#ff7f0e",
  "Euryarchaeota" = "#2ca02c",
  "Actinobacteria" = "#5fb083",
  "Cloacimonetes" = "#27d0d6",
  "Unclassified" = "#d62728",
  "Synergistetes" = "#95c959",
  "Chloroflexi" = "#c9a059",
  "Planctomycetes" = "#8472d6",
  "Atribacteria" = "#752246",
  "Proteobacteria" = "#E8DC84",
  "Verrucomicrobia" = "#C4D479",
  "Acidobacteria" = "#93C27C", 
  "Chlamydiae" = "#7CC2B2",
  "Armatimonadetes"  = "#7C9FC2",
  "Candidatus Saccharibacteria"  = "#9C7CC2",
  "SR1" = "#0f7ea3",
  "Fungi" = "#7D7377",
  "Metazoa"="#203957", "Chlorophyta"="#806819",
  "Sagenista" = "#76B7B2", "Mesomycetozoa"="#9C755F", 
  "Chrompodellids"="#B07AA1", "Ciliophora"="#59A14F"
)

                 
           # 构建增强型系统发育树可视化
enhanced_tree <- ggtree(tree, 
                        layout = "circular",  # 设置树图布局为环形
                        size = 0.6,           # 设置分支线宽为 0.6
                        branch.length = "none") %<+%  # 不显示分支长度
  tree_data +                                # 将树图与数据结合
  
  # 添加末端节点颜色标记（按门分类）
  geom_tippoint(aes(color = Division),       # 根据 Division 分类为末端节点添加颜色
                size = 2,                    # 设置节点大小为 2
                alpha = 0.8) +               # 设置节点透明度为 0.8
  scale_color_manual(values = division_colors, # 手动设置颜色方案
                     name = "Division")      # 图例标题为 "Division"


# 添加分支长度可视化（节点气泡图）
enhanced_tree <- enhanced_tree + 
  geom_nodepoint(
    aes(size = ifelse(branch.length > 0.02, branch.length, NA)), 
    color = "gray40", 
    alpha = 0.5
  ) +
  scale_size_continuous(range = c(0.5, 3), name = "Branch length") +
  
  # 图例排序设置
  guides(
    color = guide_legend(order = 1),
    fill = guide_legend(order = 2),
    size = guide_legend(order = 3)
  )

# 输出最终可视化图形
print(enhanced_tree)





#Mac
# 加载微生物网络数据 THSD
network_file <- "/Users/weiweicai/Library/CloudStorage/OneDrive-个人/BJTU/experiments/zhaojing/article/wr/新作图/拼图/增补材料/THSD/network16&18S/edge_16^018.csv" # 替换为你的网络数据文件路径
network_dataraw <- read.csv(network_file)
network_dataraw<- network_dataraw[,c("source","target","weight","cor")]

node_metadata_file <- "/Users/weiweicai/Library/CloudStorage/OneDrive-个人/BJTU/experiments/zhaojing/article/wr/新作图/拼图/增补材料/THSD/network16&18S/node_16^018.csv" # 替换为节点元数据文件路径
node_metadataraw <- read.csv(node_metadata_file)

# 加载微生物网络数据 RSD

network_file <- "/Users/weiweicai/Library/CloudStorage/OneDrive-个人/BJTU/experiments/zhaojing/article/wr/新作图/拼图/增补材料/RSD/1618/RSDedge_16^018.csv" # 替换为你的网络数据文件路径
network_dataraw <- read.csv(network_file)
network_dataraw<- network_dataraw[,c("source","target","weight","cor")]

node_metadata_file <- "/Users/weiweicai/Library/CloudStorage/OneDrive-个人/BJTU/experiments/zhaojing/article/wr/新作图/拼图/增补材料/RSD/1618/RSDnode_16^018.csv" # 替换为节点元数据文件路径
node_metadataraw <- read.csv(node_metadata_file)


target_phylum <- c("Fungi")
fungi_data <- distinct(select(filter(tax_table_filtered, Division == target_phylum), id))

target_phylum <- c( "Metazoa", "Chlorophyta",
                   "Sagenista", "Mesomycetozoa", 
                   "Chrompodellids", "Ciliophora",
                   "Unclassified")
selected_data <- distinct(select(filter(tax_table_filtered, Division %in% target_phylum), id))

# 合并两圈数据
sub_net_fungi <- network_dataraw[network_dataraw$source %in% fungi_data$id,] %>%
  mutate(Division = "Fungi") %>%
  mutate(target = paste0("OTU_", gsub("Pro_", "", target))) %>%
  filter(target %in% unique(enhanced_tree$data$label)) %>%
  distinct(target, .keep_all = TRUE)

sub_net_selected_data <- network_dataraw[network_dataraw$source %in% selected_data$id,] %>%
  mutate(Division = rep(target_phylum, length.out = n())) %>% # 循环赋值
  mutate(target = paste0("OTU_", gsub("Pro_", "", target))) %>%
  filter(target %in% unique(enhanced_tree$data$label)) %>%
  distinct(target, .keep_all = TRUE)



# 合并两个数据框
sub_net_combined <- bind_rows(sub_net_fungi, sub_net_selected_data)

# 重命名 Division 列为 Correlation_Group
sub_net_combined <- sub_net_combined %>%
  rename(Correlation_Group = Division)






# 添加相关性点到树图的外圈
# 构建树图，并添加两圈相关性点数据
# 定义一个函数，用于绘制单个圈层

plot_circle <- function(data, group, offset_value) {
  geom_fruit(
    data = data %>% filter(Correlation_Group == group),
    geom = geom_point,
    mapping = aes(y = target, shape = cor, color = Correlation_Group),
    size = 2,
    offset = offset_value
  )
}
tree_plot <- enhanced_tree +
  # Fungi 的 pp 和 np 在同一个圈层
  plot_circle(sub_net_combined, "Fungi", 0.04) +
  # Unclassified 的 all 数据
  plot_circle(sub_net_combined, "Unclassified", 0.04) +
  # Metazoa 的 all 数据
  plot_circle(sub_net_combined, "Metazoa", 0.04) +
  plot_circle(sub_net_combined, "Chlorophyta", 0.04) +
  plot_circle(sub_net_combined, "Sagenista", 0.04) +
  plot_circle(sub_net_combined, "Mesomycetozoa", 0.04) +
  plot_circle(sub_net_combined, "Chrompodellids", 0.04) +
  plot_circle(sub_net_combined, "Ciliophora", 0.04) +
  
  # 定义形状样式
  scale_shape_manual(
    values = c("pp" = 19, "np" = 1), # pp 为实心三角形，np 为空心三角形
    name = "Correlation Shape"
  ) +
  theme(
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    panel.spacing = unit(12, "lines")
  ) +
  guides(
    color = guide_legend(order = 1),
    shape = guide_legend(order = 2)
  )



tree_plot 



# 构建增强型系统发育树可视化
enhanced_tree_bar <- tree_plot  +
  
  # 添加丰度柱状图（使用geom_fruit扩展）
  geom_fruit(
    data = otu_long,
    geom = geom_col,
    mapping = aes(x = Abundance, y = OTU_ID, fill = Sample),
    pwidth = 0.3,       # 柱状图宽度占比
    offset = 0.05,       # 与树的间距
    orientation = "y",  # 纵向排列
    axis.params = list( # x轴参数设置
      axis = "x",
      text.size = 2,
      line.size = 0.2,
      vjust = 0.5
    )
  ) +
  
  # 配色方案设置
  scale_fill_viridis_d(option = "D", name = "Abundance") +
  
  # 主题样式调整
  theme(
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 8),
    legend.text = element_text(size = 6),
    plot.margin = unit(c(1,2,1,2), "cm")
  )

enhanced_tree_bar 

# 输出发育树 thsd
thsd_tree <- enhanced_tree_bar 

ggsave( "THSD/thsdtree_with_fungi_correlation.jpg",
       plot = thsd_tree, 
       width = 8, 
       height = 8, 
       dpi = 600)


# 输出发育树 rsd
rsd_tree <- enhanced_tree_bar 

ggsave("RSD/rsdtree_with_fungi_correlation.jpg", 
       plot = rsd_tree , 
       width = 11, 
       height = 11, 
       dpi = 600)












































# 维恩图，统计每个division真核对16s控制的重合程度


# 加载必要包 ----------------------------------------------------------
library(dplyr)
library(tidyr)
library(UpSetR)
library(ggplot2)
library(gridExtra)
library(ggVennDiagram)
# 数据读取 ----------------------------------------------------------

# 加载微生物网络数据 THSD
network_file <- "/Users/weiweicai/Library/CloudStorage/OneDrive-个人/BJTU/experiments/zhaojing/article/wr/新作图/拼图/增补材料/THSD/network16&18S/edge_16^018.csv" # 替换为你的网络数据文件路径
network_dataraw <- read.csv(network_file)
network_dataraw<- network_dataraw[,c("source","target","weight","cor")]

node_metadata_file <- "/Users/weiweicai/Library/CloudStorage/OneDrive-个人/BJTU/experiments/zhaojing/article/wr/新作图/拼图/增补材料/THSD/network16&18S/node_16^018.csv" # 替换为节点元数据文件路径
node_metadataraw <- read.csv(node_metadata_file)

# 加载微生物网络数据 RSD

network_file <- "/Users/weiweicai/Library/CloudStorage/OneDrive-个人/BJTU/experiments/zhaojing/article/wr/新作图/拼图/增补材料/RSD/1618/RSDedge_16^018.csv" # 替换为你的网络数据文件路径
network_dataraw <- read.csv(network_file)
network_dataraw<- network_dataraw[,c("source","target","weight","cor")]

node_metadata_file <- "/Users/weiweicai/Library/CloudStorage/OneDrive-个人/BJTU/experiments/zhaojing/article/wr/新作图/拼图/增补材料/RSD/1618/RSDnode_16^018.csv" # 替换为节点元数据文件路径
node_metadataraw <- read.csv(node_metadata_file)




edge_df <- network_dataraw 
taxonomy_df <- node_metadataraw 
  

colnames(taxonomy_df)[1] <- "id"  # 确保第一列名为id

# 数据预处理 ======================================================
# 过滤有效数据（根据实际数据调整正则表达式）
filtered_edge <- filter(
  edge_df,
  grepl("^EUK_\\d+", source),  # 匹配EUK_开头+数字的OTU
  grepl("^Pro_\\d+", target)    # 匹配Pro_开头+数字的OTU
)

# 合并分类信息（使用Phylum作为分类层级）
merged_data <- left_join(
  filtered_edge, 
  select(taxonomy_df, id, Phylum),  # 只保留Phylum信息
  by = c("source" = "id")
)
colnames(merged_data)[ncol(merged_data)] <- "Phylum"  # 重命名分类列



# 增强型数据预处理管道
prepare_upset_data <- function(data_type = "all") {
  # 增强型列名清洗
  sanitize_colnames <- function(names) {
    gsub("[^[:alnum:]]", "_", names) %>%  # 替换特殊字符
      make.names(unique = TRUE)           # 确保列名合法性
  }
  
  # 类型安全过滤
  filtered_data <- if (data_type != "all") {
    subset(merged_data, cor == data_type) %>% 
      dplyr::filter(!is.na(Phylum))       # 防止空分类
  } else {
    merged_data
  }
  
  # 矩阵构建增强
  processed_data <- filtered_data %>%
    dplyr::group_by(target, Phylum) %>%
    dplyr::summarise(
      presence = as.integer(any(!is.na(weight))),
      .groups = "drop"
    ) %>%
    tidyr::pivot_wider(
      id_cols = target,
      names_from = Phylum,
      values_from = presence,
      values_fill = 0L
    ) %>%
    as.data.frame()
  
  # 列名消毒处理
  colnames(processed_data) <- sanitize_colnames(colnames(processed_data))
  
  # 矩阵格式转换
  final_matrix <- processed_data %>%
    tibble::column_to_rownames("target") %>%
    as.matrix() %>%
    `storage.mode<-`("integer")
  
  # 维度验证
  if (ncol(final_matrix) < 2) {
    stop("数据维度不足，至少需要2个门类进行分析")
  }
  
  return(final_matrix)
}

total_matrix <- prepare_upset_data(data_type = "all")
pp_matrix <- prepare_upset_data(data_type = "pp")
np_matrix <- prepare_upset_data(data_type = "np")

# 清理列名并转换数据格式
clean_matrix <- as.data.frame(total_matrix)
colnames(clean_matrix) <- gsub(" ", "_", colnames(clean_matrix))  # 处理特殊字符
rownames(clean_matrix) <- gsub("Pro_", "Sample_", rownames(clean_matrix))  # 标准化样本ID

# 创建二进制存在矩阵 (0/1)
binary_matrix <- apply(clean_matrix, 2, function(x) ifelse(x > 0, 1, 0))




# 动态生成花瓣图
venn_plot <- ggVennDiagram(
  lapply(colnames(binary_matrix), function(col) {
    rownames(binary_matrix)[binary_matrix[,col] == 1]
  }),
  category.names = colnames(binary_matrix),  # 关键修改点
  label_alpha = 0,
  edge_size = 0.8
) + 
  scale_fill_gradient(low = "#D1E0F0", high = "#56B4E9") +
  theme_void() +
  labs(title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 26, face = "bold"))


print(venn_plot)


ggsave(filename = "venn.jpg",
       venn_plot,
       width = 9,
       height = 9,
       dpi = 600)









