## PhyloTreeViz - Shiny App for Phylogenetic Tree + Venn Diagram
## 运行方式: shiny::runApp("/Users/weiweicai/vs code/phylotree")

options(shiny.maxRequestSize = 200 * 1024^2)  # 最大上传 200 MB

suppressPackageStartupMessages({
  library(shiny)
  library(shinyjs)
  library(waiter)
  library(colourpicker)
  library(bslib)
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
  library(ggVennDiagram)
})

# ============================================================
# 默认分类颜色
# ============================================================
DEFAULT_DIVISION_COLORS <- c(
  "Bacteroidetes"               = "#1f77b4",
  "Firmicutes"                  = "#ff7f0e",
  "Euryarchaeota"               = "#2ca02c",
  "Actinobacteria"              = "#5fb083",
  "Cloacimonetes"               = "#27d0d6",
  "Unclassified"                = "#d62728",
  "Synergistetes"               = "#95c959",
  "Chloroflexi"                 = "#c9a059",
  "Planctomycetes"              = "#8472d6",
  "Atribacteria"                = "#752246",
  "Proteobacteria"              = "#E8DC84",
  "Verrucomicrobia"             = "#C4D479",
  "Acidobacteria"               = "#93C27C",
  "Chlamydiae"                  = "#7CC2B2",
  "Armatimonadetes"             = "#7C9FC2",
  "Candidatus Saccharibacteria" = "#9C7CC2",
  "SR1"                         = "#0f7ea3",
  "Fungi"                       = "#7D7377",
  "Metazoa"                     = "#203957",
  "Chlorophyta"                 = "#806819",
  "Sagenista"                   = "#76B7B2",
  "Mesomycetozoa"               = "#9C755F",
  "Chrompodellids"              = "#B07AA1",
  "Ciliophora"                  = "#59A14F"
)

EUK_GROUPS <- c("Fungi", "Metazoa", "Chlorophyta", "Sagenista",
                 "Mesomycetozoa", "Chrompodellids", "Ciliophora", "Unclassified")

# ============================================================
# 纯函数：构建树图
# ============================================================
build_tree_plot <- function(pd, div_colors, p) {
  # pd = processed data list, p = params list

  base_tree <- ggtree(pd$tree,
                      layout        = p$layout,
                      linewidth     = p$branch_linewidth,
                      branch.length = "none") %<+%
    pd$tree_data +
    geom_tippoint(aes(color = Division),
                  size  = p$tip_size,
                  alpha = p$tip_alpha) +
    scale_color_manual(values = div_colors,
                       name   = "Division",
                       na.value = "grey50")

  if (p$show_node_bubbles) {
    base_tree <- base_tree +
      geom_nodepoint(
        aes(size = ifelse(!is.na(branch.length) & branch.length > 0.02,
                          branch.length, NA)),
        color = p$node_bubble_color,
        alpha = p$node_bubble_alpha
      ) +
      scale_size_continuous(range = p$node_bubble_range,
                            name  = "Branch length")
  }

  base_tree <- base_tree +
    guides(
      color = guide_legend(order = 1),
      fill  = guide_legend(order = 2),
      size  = guide_legend(order = 3)
    )

  # 外圈相关性点
  sub_net <- pd$sub_net_combined
  if (!is.null(sub_net) && nrow(sub_net) > 0 && length(p$euk_groups) > 0) {
    for (grp in p$euk_groups) {
      grp_data <- sub_net %>% filter(Correlation_Group == grp)
      if (nrow(grp_data) > 0) {
        base_tree <- base_tree +
          geom_fruit(
            data    = grp_data,
            geom    = geom_point,
            mapping = aes(y = target, shape = cor, color = Correlation_Group),
            size    = p$ring_point_size,
            offset  = p$ring_offset
          )
      }
    }
    base_tree <- base_tree +
      scale_shape_manual(
        values = c("pp" = 19, "np" = 1),
        name   = "Correlation"
      ) +
      guides(color = guide_legend(order = 1),
             shape = guide_legend(order = 2))
  }

  base_tree <- base_tree +
    theme(
      legend.position = p$legend_position,
      legend.title    = element_text(face = "bold",
                                     size = p$legend_title_size),
      legend.text     = element_text(size = p$legend_text_size),
      plot.margin     = unit(c(1, p$plot_margin_right, 1, 1), "cm")
    )

  # 丰度柱状图（提前提取参数值，避免 geom_fruit 内 p 作用域冲突）
  if (p$show_abundance_bar && !is.null(pd$otu_long) && nrow(pd$otu_long) > 0) {
    .bar_pwidth    <- p$bar_pwidth
    .bar_offset    <- p$bar_offset
    .bar_txt_size  <- p$bar_axis_text_size
    .viridis_opt   <- p$viridis_option
    base_tree <- base_tree +
      geom_fruit(
        data    = pd$otu_long,
        geom    = geom_col,
        mapping = aes(x = Abundance, y = OTU_ID, fill = Sample),
        pwidth  = .bar_pwidth,
        offset  = .bar_offset,
        orientation = "y",
        axis.params = list(
          axis      = "x",
          text.size = .bar_txt_size,
          line.size = 0.2,
          vjust     = 0.5
        )
      ) +
      scale_fill_viridis_d(option = .viridis_opt, name = "Abundance")
  }

  base_tree
}

# ============================================================
# 纯函数：构建维恩图
# ============================================================
build_venn_plot <- function(pd, p) {
  edge_df     <- pd$network_edge
  taxonomy_df <- pd$node_df

  if (!"Phylum" %in% colnames(taxonomy_df)) {
    if ("Division" %in% colnames(taxonomy_df)) {
      taxonomy_df$Phylum <- taxonomy_df$Division
    } else {
      return(NULL)
    }
  }

  filtered_edge <- filter(edge_df,
                           grepl("^EUK_\\d+", source),
                           grepl("^Pro_\\d+", target))

  merged_data <- left_join(
    filtered_edge,
    select(taxonomy_df, id, Phylum),
    by = c("source" = "id")
  )

  prepare_data <- function(cor_type) {
    sanitize <- function(x) gsub("[^[:alnum:]]", "_", x) %>% make.names(unique = TRUE)
    fd <- if (cor_type != "all") {
      merged_data %>% filter(cor == cor_type, !is.na(Phylum))
    } else {
      merged_data %>% filter(!is.na(Phylum))
    }
    if (nrow(fd) == 0) return(NULL)

    mat <- fd %>%
      group_by(target, Phylum) %>%
      summarise(presence = as.integer(any(!is.na(weight))), .groups = "drop") %>%
      pivot_wider(id_cols = target, names_from = Phylum,
                  values_from = presence, values_fill = 0L) %>%
      as.data.frame()
    colnames(mat) <- sanitize(colnames(mat))
    m <- mat %>% column_to_rownames("target") %>% as.matrix()
    storage.mode(m) <- "integer"
    if (ncol(m) < 2) return(NULL)
    m
  }

  mat <- prepare_data(p$venn_cor_filter)
  if (is.null(mat)) return(NULL)

  venn_list <- lapply(colnames(mat), function(col) rownames(mat)[mat[, col] == 1])
  names(venn_list) <- colnames(mat)

  ggVennDiagram(venn_list,
                category.names = names(venn_list),
                label_alpha    = p$label_alpha,
                edge_size      = p$edge_size) +
    scale_fill_gradient(low = p$fill_low, high = p$fill_high) +
    theme_void() +
    labs(title = p$title) +
    theme(
      plot.title      = element_text(hjust = 0.5, size = p$title_size, face = "bold"),
      legend.position = p$legend_position
    )
}

# ============================================================
# UI
# ============================================================
ui <- navbarPage(
  title  = "PhyloTreeViz",
  theme  = bs_theme(version = 5, bootswatch = "flatly",
                    primary = "#2C3E50", secondary = "#18BC9C"),
  header = tagList(useWaiter(), useShinyjs()),

  tabPanel("分析",
    sidebarLayout(
      # ---- 侧边栏 ----
      sidebarPanel(width = 3,
        style = "overflow-y: auto; max-height: 90vh; font-size: 13px;",

        # === 输入文件 ===
        tags$details(open = TRUE,
          tags$summary(tags$b("📁 输入文件")),
          tags$br(),
          fileInput("fi_otu",  "OTU丰度表 (CSV)",
                    accept = c(".csv", ".txt", ".tsv")),
          fileInput("fi_edge", "网络边文件 (CSV)",
                    accept = c(".csv", ".txt")),
          fileInput("fi_node", "网络节点文件 (CSV)",
                    accept = c(".csv", ".txt")),
          fileInput("fi_fasta","OTU序列 (FASTA)",
                    accept = c(".fasta",".fa",".fna",".fas")),
          fileInput("fi_tax",  "分类学信息表 (TSV)",
                    accept = c(".txt",".tsv",".tab",".csv")),
          textInput("fasttree_path", "FastTree 路径", value = "FastTree"),
          tags$hr()
        ),

        # === 运行按钮 ===
        actionButton("btn_run", "▶ 运行分析",
                     class = "btn-primary w-100 mb-3",
                     style = "font-weight:bold;"),

        # === 树图参数 ===
        tags$details(
          tags$summary(tags$b("🌲 树图参数")),
          tags$br(),
          selectInput("tree_layout", "布局",
                      choices = c("环形" = "circular",
                                  "矩形" = "rectangular",
                                  "扇形" = "fan",
                                  "等角" = "equal_angle"),
                      selected = "circular"),
          sliderInput("branch_lw",  "分支线宽",     0.05, 3,   0.6,  0.05),
          sliderInput("tip_size",   "末端点大小",   0.5,  10,  2,    0.25),
          sliderInput("tip_alpha",  "末端点透明度", 0,    1,   0.8,  0.05),
          tags$hr(),
          checkboxInput("show_bubbles", "显示节点气泡", TRUE),
          conditionalPanel("input.show_bubbles",
            sliderInput("bubble_range", "气泡大小范围", 0.1, 10, c(0.5, 3), 0.1),
            textInput("bubble_color", "气泡颜色", "gray40"),
            sliderInput("bubble_alpha", "气泡透明度", 0, 1, 0.5, 0.05)
          ),
          tags$hr()
        ),

        # === 相关性外圈 ===
        tags$details(
          tags$summary(tags$b("⭕ 相关性外圈")),
          tags$br(),
          checkboxGroupInput("euk_groups", "显示的真核生物门",
                             choices  = EUK_GROUPS,
                             selected = EUK_GROUPS),
          sliderInput("ring_pt_size", "点大小",   0.5, 8,    2,    0.25),
          sliderInput("ring_offset",  "圈层间距", 0,   0.3,  0.04, 0.005),
          tags$hr()
        ),

        # === 丰度柱状图 ===
        tags$details(
          tags$summary(tags$b("📊 丰度柱状图")),
          tags$br(),
          checkboxInput("show_bar", "显示丰度柱状图", TRUE),
          conditionalPanel("input.show_bar",
            sliderInput("bar_pwidth",    "柱状图宽度占比",  0.05, 1.5,  0.3,  0.05),
            sliderInput("bar_offset",    "与树的间距",      0,    0.3,  0.05, 0.005),
            sliderInput("bar_txt_size",  "坐标轴字号",      0.5,  5,    2,    0.25),
            selectInput("viridis_opt",   "配色方案",
                        choices  = c("viridis(D)"="D","magma(A)"="A","inferno(B)"="B",
                                     "plasma(C)"="C","cividis(E)"="E"),
                        selected = "D")
          ),
          tags$hr()
        ),

        # === Division 颜色 ===
        tags$details(
          tags$summary(tags$b("🎨 Division 配色")),
          tags$br(),
          uiOutput("ui_div_colors"),
          tags$hr()
        ),

        # === 图例与边距 ===
        tags$details(
          tags$summary(tags$b("🗺 图例与布局")),
          tags$br(),
          selectInput("legend_pos",  "图例位置",
                      choices  = c("右" = "right", "左" = "left",
                                   "上" = "top",   "下" = "bottom",
                                   "无" = "none"),
                      selected = "right"),
          sliderInput("legend_title_sz", "图例标题字号", 4, 20, 8, 1),
          sliderInput("legend_text_sz",  "图例文字字号", 4, 16, 6, 1),
          sliderInput("plot_margin_r",   "右侧边距(cm)", 0, 10, 2, 0.5),
          tags$hr()
        ),

        # === 维恩图参数 ===
        tags$details(
          tags$summary(tags$b("🔵 维恩图参数")),
          tags$br(),
          radioButtons("venn_cor", "相关性类型",
                       choices  = c("全部" = "all",
                                    "正相关(pp)" = "pp",
                                    "负相关(np)" = "np"),
                       selected = "all", inline = TRUE),
          colourpicker::colourInput("venn_low",   "填充渐变 - 浅色", "#D1E0F0"),
          colourpicker::colourInput("venn_high",  "填充渐变 - 深色", "#56B4E9"),
          sliderInput("venn_edge",  "边框粗细",    0.1, 5,   0.8, 0.05),
          sliderInput("venn_lalpha","标签透明度",  0,   1,   0,   0.05),
          textInput("venn_title",   "图标题",      ""),
          sliderInput("venn_tsize", "标题字号",    8,   40,  20,  1),
          selectInput("venn_leg",   "图例位置",
                      choices = c("右"="right","左"="left","无"="none"),
                      selected = "right"),
          tags$hr()
        ),

        # === 导出设置 ===
        tags$details(
          tags$summary(tags$b("💾 导出设置")),
          tags$br(),
          tags$b("树图"),
          fluidRow(
            column(4, numericInput("exp_tw", "宽(in)", 10, 3, 40, 0.5)),
            column(4, numericInput("exp_th", "高(in)", 10, 3, 40, 0.5)),
            column(4, numericInput("exp_td", "DPI",   300,72,1200,50))
          ),
          selectInput("exp_tfmt", "格式",
                      c("JPEG"="jpeg","PNG"="png","PDF"="pdf","SVG"="svg"),
                      "jpeg"),
          tags$br(),
          tags$b("维恩图"),
          fluidRow(
            column(4, numericInput("exp_vw", "宽(in)", 9,  3, 40, 0.5)),
            column(4, numericInput("exp_vh", "高(in)", 9,  3, 40, 0.5)),
            column(4, numericInput("exp_vd", "DPI",  300, 72,1200,50))
          ),
          selectInput("exp_vfmt", "格式",
                      c("JPEG"="jpeg","PNG"="png","PDF"="pdf","SVG"="svg"),
                      "jpeg")
        )
      ), # end sidebarPanel

      # ---- 主面板 ----
      mainPanel(width = 9,
        tabsetPanel(
          tabPanel("🌲 系统发育树",
            fluidRow(
              column(12,
                br(),
                fluidRow(
                  column(6,
                    sliderInput("preview_tree_h", "预览高度(px)",
                                400, 1200, 700, 50, width = "100%")
                  ),
                  column(6, style = "padding-top:25px;",
                    downloadButton("dl_tree", "下载树图",
                                   class = "btn-success")
                  )
                ),
                div(id = "tree_container",
                  plotOutput("plot_tree", height = "700px")
                )
              )
            )
          ),

          tabPanel("🔵 维恩图",
            fluidRow(
              column(12,
                br(),
                fluidRow(
                  column(6,
                    sliderInput("preview_venn_h", "预览高度(px)",
                                400, 1000, 600, 50, width = "100%")
                  ),
                  column(6, style = "padding-top:25px;",
                    downloadButton("dl_venn", "下载维恩图",
                                   class = "btn-success")
                  )
                ),
                div(id = "venn_container",
                  plotOutput("plot_venn", height = "600px")
                )
              )
            )
          ),

          tabPanel("📋 运行日志",
            br(),
            verbatimTextOutput("run_log")
          )
        )
      ) # end mainPanel
    )
  ), # end tabPanel 分析

  # ---- 帮助页 ----
  tabPanel("📖 文件格式说明",
    fluidRow(column(10, offset = 1,
      br(),
      h3("输入文件格式说明"),
      h4("1. OTU丰度表 (CSV)"),
      p("行为OTU（第一列为OTU编号，如 OTU_001），列为样本。"),
      tags$pre("     ,S1,S2,S3
OTU_001,423,512,380
OTU_002,187,243,210"),
      h4("2. 网络边文件 (CSV)"),
      p("必须包含列：source（EUK_xxx）、target（Pro_xxx）、weight、cor（pp/np）"),
      tags$pre("source,target,weight,cor
EUK_001,Pro_001,0.87,pp
EUK_002,Pro_003,-0.72,np"),
      h4("3. 网络节点文件 (CSV)"),
      p("第一列为节点ID（EUK_xxx 或 Pro_xxx），必须包含 Division 列。"),
      tags$pre("id,Division,Phylum
Pro_001,Firmicutes,Firmicutes
EUK_001,Fungi,Fungi"),
      h4("4. OTU序列 (FASTA)"),
      p("序列名需与 OTU 丰度表的行名一致（OTU_xxx 格式）。"),
      tags$pre(">OTU_001
ATCGATCGATCG..."),
      h4("5. 分类学信息表 (TSV)"),
      p("制表符分隔，第一列为 OTU_xxx 编号（兼容旧版 Pro_xxx 格式），必须包含 Division 列。"),
      tags$pre("OTU_ID\tDomain\tPhylum\tDivision
OTU_001\tBacteria\tFirmicutes\tFirmicutes"),
      br()
    ))
  )
)

# ============================================================
# SERVER
# ============================================================
server <- function(input, output, session) {

  # --- 日志 ---
  log_lines <- reactiveVal(character(0))
  # --- 处理结果存储（显式赋值，避免 req()+bindEvent 链断依赖问题）---
  pd_store <- reactiveVal(NULL)
  add_log <- function(...) {
    msg <- paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", paste(...))
    log_lines(c(log_lines(), msg))
    message(msg)
  }
  output$run_log <- renderText(paste(log_lines(), collapse = "\n"))

  # --- 动态 Division 颜色 UI ---
  output$ui_div_colors <- renderUI({
    divs  <- names(DEFAULT_DIVISION_COLORS)
    pairs <- split(seq_along(divs), ceiling(seq_along(divs) / 2))
    tagList(lapply(pairs, function(idx) {
      fluidRow(
        column(6, colourpicker::colourInput(
          paste0("dc_", make.names(divs[idx[1]])),
          divs[idx[1]], DEFAULT_DIVISION_COLORS[idx[1]]
        )),
        if (length(idx) > 1) column(6, colourpicker::colourInput(
          paste0("dc_", make.names(divs[idx[2]])),
          divs[idx[2]], DEFAULT_DIVISION_COLORS[idx[2]]
        ))
      )
    }))
  })

  # 读取当前 Division 颜色
  r_div_colors <- reactive({
    cols <- DEFAULT_DIVISION_COLORS
    for (nm in names(DEFAULT_DIVISION_COLORS)) {
      key <- paste0("dc_", make.names(nm))
      val <- input[[key]]
      if (!is.null(val) && nzchar(val)) cols[nm] <- val
    }
    cols
  })

  # ============================================================
  # 第一阶段：读取文件（廉价，仅在点击"运行"时触发）
  # ============================================================
  r_raw <- reactive({
    req(input$fi_otu, input$fi_edge, input$fi_node,
        input$fi_fasta, input$fi_tax)
    add_log("读取输入文件...")

    otu  <- read.csv(input$fi_otu$datapath,  row.names = 1, check.names = FALSE)
    edge <- read.csv(input$fi_edge$datapath, check.names = FALSE)
    node <- read.csv(input$fi_node$datapath, check.names = FALSE)
    fasta <- readDNAStringSet(input$fi_fasta$datapath)
    tax  <- read.delim(input$fi_tax$datapath, header = TRUE, row.names = 1,
                       check.names = FALSE, strip.white = TRUE)

    colnames(node)[1] <- "id"

    validate(
      need("source" %in% colnames(edge) & "target" %in% colnames(edge) &
             "cor" %in% colnames(edge),
           "边文件缺少必要列（source/target/cor）"),
      need("Division" %in% colnames(node),
           "节点文件缺少 Division 列")
    )

    add_log(sprintf("OTU表: %d行 × %d列", nrow(otu), ncol(otu)))
    add_log(sprintf("边文件: %d条连边", nrow(edge)))
    add_log(sprintf("节点文件: %d个节点", nrow(node)))
    add_log(sprintf("FASTA序列: %d条", length(fasta)))

    list(otu = otu, edge = edge, node = node, fasta = fasta, tax = tax)
  }) |> bindEvent(input$btn_run)

  # ============================================================
  # 第二阶段：序列比对（DECIPHER，耗时）
  # ============================================================
  r_alignment <- reactive({
    d <- r_raw()
    pro_cols  <- grep("^Pro_", d$node$id, value = TRUE)
    otu_names <- gsub("^Pro_", "OTU_", pro_cols)
    valid_seqs <- d$fasta[names(d$fasta) %in% otu_names]

    validate(need(length(valid_seqs) >= 3,
      sprintf("有效序列数不足（%d条）。请确认节点ID与FASTA序列名对应。",
              length(valid_seqs))))

    add_log(sprintf("开始多序列比对（%d条序列）...", length(valid_seqs)))
    aln      <- AlignSeqs(DNAStringSet(valid_seqs), anchor = NA)
    aln_file <- tempfile(fileext = ".fasta")
    write.dna(aln, file = aln_file, format = "fasta")
    add_log("多序列比对完成")

    list(aln_file = aln_file, otu_names = otu_names, pro_cols = pro_cols)
  }) |> bindEvent(r_raw())

  # ============================================================
  # 第三阶段：FastTree 建树（耗时）
  # ============================================================
  r_tree <- reactive({
    aln_info  <- r_alignment()
    tree_file <- tempfile(fileext = ".nwk")
    add_log("FastTree 建树中...")
    exit_code <- system2(input$fasttree_path,
                         args   = aln_info$aln_file,
                         stdout = tree_file,
                         stderr = FALSE)
    validate(need(
      file.exists(tree_file) && file.size(tree_file) > 0,
      paste("FastTree 执行失败。请确认路径正确:", input$fasttree_path)
    ))
    tree <- read.tree(tree_file)
    add_log(sprintf("建树完成，共 %d 个叶节点", length(tree$tip.label)))
    tree
  }) |> bindEvent(r_alignment())

  # ============================================================
  # 第四阶段：数据处理（廉价）
  # ============================================================
  r_processed <- reactive({
    req(r_tree(), r_raw(), r_alignment())
    d        <- r_raw()
    aln_info <- r_alignment()
    tree     <- r_tree()

    add_log("处理数据...")

    # 相对丰度
    rel_otu <- as.data.frame(apply(d$otu, 2, function(x) x / sum(x) * 100))
    rel_otu$Mean_Abundance <- rowMeans(rel_otu)
    otu_abun_avg <- rel_otu[, "Mean_Abundance", drop = FALSE]

    # 分类表兼容
    tax <- d$tax
    if (any(grepl("^Pro_", rownames(tax)))) {
      taxa <- tax[rownames(tax) %in% aln_info$pro_cols, , drop = FALSE]
      rownames(taxa) <- gsub("^Pro_", "OTU_", rownames(taxa))
    } else {
      taxa <- tax[rownames(tax) %in% aln_info$otu_names, , drop = FALSE]
    }

    taxa_clean <- taxa %>% rownames_to_column(var = "OTU_ID")
    target_otus <- taxa_clean$OTU_ID

    otu_abun_filt <- otu_abun_avg[rownames(otu_abun_avg) %in% target_otus, , drop = FALSE]
    otu_clean <- otu_abun_filt %>%
      rownames_to_column(var = "OTU_ID") %>%
      rename(Abundance = Mean_Abundance)

    tree_data <- as_tibble(tree) %>%
      left_join(taxa_clean, by = c("label" = "OTU_ID"))

    otu_long <- otu_clean %>%
      pivot_longer(-OTU_ID, names_to = "Sample", values_to = "Abundance")

    # 真核-原核相关性网络
    node_df <- d$node
    fungi_ids <- node_df %>% filter(Division %in% "Fungi") %>% select(id) %>% distinct()
    euk_ids   <- node_df %>%
      filter(Division %in% EUK_GROUPS) %>%
      select(id, Division) %>% distinct()

    sub_net_fungi <- d$edge %>%
      filter(source %in% fungi_ids$id) %>%
      mutate(Division = "Fungi",
             target   = paste0("OTU_", gsub("^Pro_", "", target))) %>%
      filter(target %in% unique(tree_data$label)) %>%
      distinct(target, .keep_all = TRUE)

    sub_net_euk <- d$edge %>%
      filter(source %in% euk_ids$id) %>%
      left_join(euk_ids, by = c("source" = "id")) %>%
      mutate(target = paste0("OTU_", gsub("^Pro_", "", target))) %>%
      filter(target %in% unique(tree_data$label)) %>%
      distinct(target, .keep_all = TRUE)

    sub_net_combined <- bind_rows(sub_net_fungi, sub_net_euk) %>%
      rename(Correlation_Group = Division)

    add_log("数据处理完成，开始绘图...")

    list(
      tree          = tree,
      tree_data     = tree_data,
      otu_long      = otu_long,
      sub_net_combined = sub_net_combined,
      network_edge  = d$edge,
      node_df       = node_df
    )
  })

  # ============================================================
  # 进度指示器（Waiter）
  # ============================================================
  w <- Waiter$new(
    html  = tagList(
      spin_fading_circles(),
      br(), br(),
      h4("分析进行中..."),
      p("正在执行序列比对和系统发育树构建，这可能需要几分钟。"),
      br(),
      verbatimTextOutput("run_log_waiter")
    ),
    color = "rgba(20, 20, 30, 0.85)"
  )
  output$run_log_waiter <- renderText(paste(tail(log_lines(), 5), collapse = "\n"))

  observeEvent(input$btn_run, {
    log_lines(character(0))
    pd_store(NULL)          # 清空旧结果，让图先空白
    w$show()
    tryCatch({
      r_tree()
      result <- r_processed()
      add_log("✅ 分析完成！")
      pd_store(result)      # 显式赋值 → 触发 renderPlot 重绘
    }, error = function(e) {
      add_log(paste("❌ 错误:", conditionMessage(e)))
      showNotification(conditionMessage(e), type = "error", duration = NULL)
    })
    w$hide()
  })

  # ============================================================
  # 树图渲染（参数变化时立即重绘，不重跑建树）
  # ============================================================
  r_tree_params <- reactive({
    list(
      layout             = input$tree_layout    %||% "circular",
      branch_linewidth   = input$branch_lw      %||% 0.6,
      tip_size           = input$tip_size       %||% 2,
      tip_alpha          = input$tip_alpha      %||% 0.8,
      show_node_bubbles  = input$show_bubbles   %||% TRUE,
      node_bubble_range  = input$bubble_range   %||% c(0.5, 3),
      node_bubble_color  = input$bubble_color   %||% "gray40",
      node_bubble_alpha  = input$bubble_alpha   %||% 0.5,
      ring_point_size    = input$ring_pt_size   %||% 2,
      ring_offset        = input$ring_offset    %||% 0.04,
      euk_groups         = input$euk_groups     %||% EUK_GROUPS,
      show_abundance_bar = input$show_bar       %||% TRUE,
      bar_pwidth         = input$bar_pwidth     %||% 0.3,
      bar_offset         = input$bar_offset     %||% 0.05,
      bar_axis_text_size = input$bar_txt_size   %||% 2,
      viridis_option     = input$viridis_opt    %||% "D",
      legend_position    = input$legend_pos     %||% "right",
      legend_title_size  = input$legend_title_sz %||% 8,
      legend_text_size   = input$legend_text_sz  %||% 6,
      plot_margin_right  = input$plot_margin_r   %||% 2
    )
  }) |> debounce(400)

  r_venn_params <- reactive({
    list(
      venn_cor_filter = input$venn_cor    %||% "all",
      fill_low        = input$venn_low    %||% "#D1E0F0",
      fill_high       = input$venn_high   %||% "#56B4E9",
      edge_size       = input$venn_edge   %||% 0.8,
      label_alpha     = input$venn_lalpha %||% 0,
      title           = input$venn_title  %||% "",
      title_size      = input$venn_tsize  %||% 20,
      legend_position = input$venn_leg    %||% "right"
    )
  }) |> debounce(400)

  output$plot_tree <- renderPlot({
    req(pd_store())
    withProgress(message = "绘制树图...", {
      p <- build_tree_plot(pd_store(), r_div_colors(), r_tree_params())
      print(p)
    })
  }, height = function() input$preview_tree_h %||% 700, res = 96)

  output$plot_venn <- renderPlot({
    req(pd_store())
    withProgress(message = "绘制维恩图...", {
      p <- build_venn_plot(pd_store(), r_venn_params())
      if (is.null(p)) {
        plot.new()
        text(0.5, 0.5, "数据不足，无法生成维恩图\n（需要至少2个门类且有EUK→Pro连边）",
             cex = 1.4, col = "gray50")
      } else {
        print(p)
      }
    })
  }, height = function() input$preview_venn_h %||% 600, res = 96)

  # ============================================================
  # 动态调整预览高度
  # ============================================================
  observeEvent(input$preview_tree_h, {
    shinyjs::runjs(sprintf(
      "document.getElementById('plot_tree').style.height='%dpx';",
      input$preview_tree_h
    ))
  })
  observeEvent(input$preview_venn_h, {
    shinyjs::runjs(sprintf(
      "document.getElementById('plot_venn').style.height='%dpx';",
      input$preview_venn_h
    ))
  })

  # ============================================================
  # 下载处理
  # ============================================================
  output$dl_tree <- downloadHandler(
    filename = function() paste0("phylotree.", input$exp_tfmt),
    content  = function(file) {
      req(pd_store())
      p <- build_tree_plot(pd_store(), r_div_colors(), r_tree_params())
      ggsave(file, plot = p, device = input$exp_tfmt,
             width = input$exp_tw, height = input$exp_th, dpi = input$exp_td)
    }
  )

  output$dl_venn <- downloadHandler(
    filename = function() paste0("venndiagram.", input$exp_vfmt),
    content  = function(file) {
      req(pd_store())
      p <- build_venn_plot(pd_store(), r_venn_params())
      validate(need(!is.null(p), "数据不足，无法生成维恩图"))
      ggsave(file, plot = p, device = input$exp_vfmt,
             width = input$exp_vw, height = input$exp_vh, dpi = input$exp_vd)
    }
  )
}

# ---- NULL-coalescing helper ----
`%||%` <- function(a, b) if (!is.null(a)) a else b

shinyApp(ui, server)
