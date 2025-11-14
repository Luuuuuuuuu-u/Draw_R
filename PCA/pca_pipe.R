#!/usr/bin/env Rscript

library(optparse)
library(ggplot2)
library(ggfortify)
library(scatterplot3d)
library(dplyr)
library(ggforce) # 用于绘制椭圆
library(igraph)  # 用于连接点

# 定义命令行参数
option_list <- list(
  make_option(c("-i", "--input"), type = "character", default = NULL,
              help = "输入数据文件路径（制表符分隔）[默认 %default]"),
  make_option(c("-o", "--outpre"), type = "character", default = NULL,
              help = "输出文件前缀 [默认 %default]"),
  make_option(c("-p", "--pca_result"), type = "character", default = NULL,
              help = "已有的PCA结果文件（制表符分隔）[默认 %default]"),
  make_option(c("-d", "--dimensions"), type = "integer", default = 2,
              help = "绘制2D或3D图 [默认 %default]"),
  make_option(c("-g", "--group"), type = "character", default = NULL,
              help = "分组文件，包含两列：样本和分组（无表头）[默认 %default]"),
  make_option(c("-c", "--color"), type = "character", default = NULL,
              help = "分组颜色变量列名 [默认 %default]"),
  make_option(c("-s", "--shape"), type = "character", default = NULL,
              help = "分组形状变量列名 [默认 %default]"),
  make_option(c("--palette"), type = "character", default = '#4682B4,#FF8C00,#EE6363,#79CDCD,#1cad00,#dbc506,#b17dba,#fdb9c8,#8b6441,#fa387d',
              help = "颜色调色板 [默认 %default]"),
  make_option(c("--scale"), type = "logical", default = TRUE,
              help = "是否标准化数据 [默认 %default]"),
  make_option(c("--center"), type = "logical", default = TRUE,
              help = "是否中心化数据 [默认 %default]"),
  make_option(c("--width"), type = "numeric", default = NULL,
              help = "图形宽度 [默认 %default]"),
  make_option(c("--height"), type = "numeric", default = NULL,
              help = "图形高度 [默认 %default]"),
  make_option(c("-t", "--title"), type = "character", default = 'PCA',
              help = "图形标题 [默认 %default]"),
  make_option(c("--xlab"), type = "character", default = 'PC1',
              help = "X轴标签 [默认 %default]"),
  make_option(c("--ylab"), type = "character", default = 'PC2',
              help = "Y轴标签 [默认 %default]"),
  make_option(c("--zlab"), type = "character", default = 'PC3',
              help = "Z轴标签（3D图使用）[默认 %default]"),
  make_option(c("--xangle"), type = "numeric", default = 0,
              help = "X轴标签角度 [默认 %default]"),
  make_option(c("--legend_pos"), type = "character", default = "right",
              help = "图例位置: none, left, right, bottom, top [默认 %default]"),
  make_option(c("--legend_col"), type = "numeric", default = 1,
              help = "图例列数 [默认 %default]"),
  make_option(c("-f", "--family"), type = "character", default = 'sans',
              help = "字体家族: sans, serif [默认 %default]"),
  make_option(c("--theme"), type = "character", default = "classic",
              help = "主题: classic, bw, minimal, light, dark [默认 %default]"),
  make_option(c("--point_size"), type = "numeric", default = 4,
              help = "数据点大小 [默认 %default]"),
  make_option(c("--point_alpha"), type = "numeric", default = 0.8,
              help = "数据点透明度 [默认 %default]"),
  make_option(c("--label_size"), type = "numeric", default = 4,
              help = "样本标签大小 [默认 %default]"),
  make_option(c("--ellipse"), type = "character", default = "none",
              help = "椭圆类型: none, confidence, mahalanobis, convexhull [默认 %default]"),
  make_option(c("--ellipse_level"), type = "numeric", default = 0.95,
              help = "置信椭圆水平 [默认 %default]"),
  make_option(c("--ellipse_alpha"), type = "numeric", default = 0.1,
              help = "椭圆透明度 [默认 %default]"),
  make_option(c("--ellipse_linewidth"), type = "numeric", default = 0.5,
              help = "椭圆线宽 [默认 %default]"),
  make_option(c("--connect_group"), type = "logical", default = FALSE,
              help = "是否连接同组的点 [默认 %default]"),
  make_option(c("--connect_method"), type = "character", default = "hull",
              help = "连接方法: hull, mst, all [默认 %default]"),
  make_option(c("--connect_alpha"), type = "numeric", default = 0.3,
              help = "连接线透明度 [默认 %default]"),
  make_option(c("--connect_linewidth"), type = "numeric", default = 0.5,
              help = "连接线宽 [默认 %default]")
)

opts <- parse_args(OptionParser(usage = "%prog [options]", option_list = option_list), positional_arguments = F)

if (is.null(opts$input) | is.null(opts$outpre)) {
  stop("必须提供输入文件和输出前缀: Rscript pca_analysis.R -i <file> -o <outpre>")
}

# 执行PCA分析或加载现有结果
if (is.null(opts$pca_result)) {
  # 读取表达量数据（制表符分隔）
  data <- read.delim(opts$input, row.names=1, check.names=FALSE)
  cat("读取数据维度:", dim(data), "\n")
  cat("样本名称:", colnames(data), "\n")
  
  # 转置数据，使样本为行，基因为列
  numeric_data <- t(data)
  cat("转置后数据维度:", dim(numeric_data), "\n")
  
  # 检查是否有NA值
  if (any(is.na(numeric_data))) {
    warning("数据中存在NA值，将被替换为0")
    numeric_data[is.na(numeric_data)] <- 0
  }

  # 执行PCA
  pca_result <- prcomp(numeric_data,
                       center=opts$center,
                       scale.=opts$scale)

  # 保存PCA得分
  pca_scores <- as.data.frame(pca_result$x)
  pca_scores$id <- rownames(pca_scores)
  pca_scores <- pca_scores[, c("id", paste0("PC", 1:ncol(pca_result$x)))]
  write.table(pca_scores, file=paste0(opts$outpre, ".pca_scores.txt"), sep="\t", quote=FALSE, row.names=FALSE)

  # 保存PCA摘要
  pca_summary <- summary(pca_result)$importance
  write.table(pca_summary, file=paste0(opts$outpre, ".pca_summary.txt"), sep="\t", quote=FALSE)

  cat("PCA分析完成，结果已保存到", paste0(opts$outpre, ".pca_scores.txt"), "和", paste0(opts$outpre, ".pca_summary.txt"), "\n")

  plot_data <- as.data.frame(pca_result$x)
  plot_data$id <- rownames(plot_data)

} else {
  # 读取已有的PCA结果
  pca_scores <- read.delim(opts$pca_result, check.names = FALSE)

  # 第1列为样本ID，第2列PC1，第3列PC2，可选第4列PC3
  if (ncol(pca_scores) < 3) {
    stop("已有的PCA结果文件至少需要3列: 样本ID, PC1, PC2")
  }

  colnames(pca_scores)[1:3] <- c("id", "PC1", "PC2")
  if (ncol(pca_scores) >= 4) {
    colnames(pca_scores)[4] <- "PC3"
  }
  rownames(pca_scores) <- pca_scores$id

  # 构造伪造的 pca_result 对象
  pca_result <- list(x = as.matrix(pca_scores[, -1, drop = FALSE]))
  class(pca_result) <- "prcomp"

  plot_data <- pca_scores
  cat("已加载现有的PCA结果，并映射为PC1/PC2/PC3\n")
}

# 添加分组信息（如果有）
if (!is.null(opts$group)) {
  # 读取无表头的分组文件
  group_df <- read.table(opts$group, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  if (ncol(group_df) < 2) stop("分组文件必须至少包含两列: 样本和分组")
  colnames(group_df)[1:2] <- c("sample", "group")
  
  # 检查样本名匹配
  if (!all(plot_data$id %in% group_df$sample)) {
    missing_samples <- setdiff(plot_data$id, group_df$sample)
    warning("以下样本在分组文件中缺失: ", paste(missing_samples, collapse = ", "))
  }
  
  if (!all(group_df$sample %in% plot_data$id)) {
    extra_samples <- setdiff(group_df$sample, plot_data$id)
    warning("分组文件中有以下额外样本不在PCA结果中: ", paste(extra_samples, collapse = ", "))
  }
  
  plot_data <- merge(plot_data, group_df, by.x = "id", by.y = "sample", all.x = TRUE)

  if (is.null(opts$color)) opts$color <- "group"
  if (is.null(opts$shape)) opts$shape <- "group"
  
  cat("分组信息已添加，共有", length(unique(na.omit(group_df$group))), "个分组\n")
}

# 计算方差解释百分比（如果有sdev）
if (!is.null(pca_result$sdev)) {
  variance_explained <- pca_result$sdev^2 / sum(pca_result$sdev^2)
} else {
  variance_explained <- rep(NA, ncol(plot_data)-1)
}

# 自定义主题
my_theme <- function(base_size = 12, base_family = opts$family) {
  theme(
    text = element_text(family = base_family),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(linewidth = .2, colour = "black"),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 1),
    plot.title = element_text(size = 18, face = "bold", colour = "black", hjust = 0.5),
    axis.title.x = element_text(size = 15, color = "black"),
    axis.title.y = element_text(size = 15, color = "black"),
    axis.ticks = element_line(colour = "black"),
    axis.text.x = element_text(color = "black", angle = opts$xangle, hjust = 0.5, vjust = 0.5),
    axis.text.y = element_text(color = "black"),
    legend.position = opts$legend_pos
  )
}

# 选择主题
theme_func <- switch(opts$theme,
  "classic" = theme_classic,
  "bw" = theme_bw,
  "minimal" = theme_minimal,
  "light" = theme_light,
  "dark" = theme_dark,
  theme_classic
)

# 绘制2D PCA图函数
create_2d_pca_plot <- function(plot_data, with_labels = FALSE) {
  p <- ggplot(plot_data, aes(x = PC1, y = PC2)) +
    labs(
      title = opts$title,
      x = paste0("PC1", ifelse(!is.na(variance_explained[1]), paste0(" (", round(variance_explained[1]*100, 1), "%)"), "")),
      y = paste0("PC2", ifelse(!is.na(variance_explained[2]), paste0(" (", round(variance_explained[2]*100, 1), "%)"), ""))
    ) +
    theme_func(base_size = 12) +
    my_theme()

  # 添加点
  if (!is.null(opts$color) && opts$color %in% colnames(plot_data)) {
    p <- p + geom_point(
      aes(color = get(opts$color), shape = if (!is.null(opts$shape) && opts$shape %in% colnames(plot_data)) get(opts$shape) else NULL),
      size = opts$point_size,
      alpha = opts$point_alpha
    ) + labs(color = opts$color)
  } else {
    p <- p + geom_point(
      size = opts$point_size,
      alpha = opts$point_alpha
    )
  }
  
  # 添加样本标签
  if (with_labels) {
    p <- p + geom_text(
      aes(label = id),
      size = opts$label_size,
      vjust = -0.5,
      hjust = 0.5,
      check_overlap = TRUE
    )
  }

  # 设置形状图例
  if (!is.null(opts$shape) && opts$shape %in% colnames(plot_data)) {
    p <- p + labs(shape = opts$shape)
  }

  # 添加椭圆（如果有分组）
  if (opts$ellipse != "none" && !is.null(opts$color) && opts$color %in% colnames(plot_data)) {
    if (opts$ellipse == "confidence") {
      p <- p + stat_ellipse(
        aes(color = get(opts$color), fill = get(opts$color)),
        geom = "polygon", type = "norm", level = opts$ellipse_level,
        alpha = opts$ellipse_alpha, linewidth = opts$ellipse_linewidth, show.legend = FALSE
      )
    } else if (opts$ellipse == "convexhull") {
      p <- p + geom_mark_hull(
        aes(fill = get(opts$color), color = get(opts$color)),
        alpha = opts$ellipse_alpha, linewidth = opts$ellipse_linewidth, show.legend = FALSE
      )
    }
  }

  p <- p + guides(
    color = guide_legend(ncol = opts$legend_col),
    shape = guide_legend(ncol = opts$legend_col)
  )
  
  return(p)
}

# 绘制3D PCA图函数
create_3d_pca_plot <- function(plot_data, with_labels = FALSE) {
  # 设置颜色和形状
  colors <- if (!is.null(opts$color) && opts$color %in% colnames(plot_data)) {
    as.integer(as.factor(plot_data[[opts$color]]))
  } else {
    "black"
  }
  shapes <- if (!is.null(opts$shape) && opts$shape %in% colnames(plot_data)) {
    as.integer(as.factor(plot_data[[opts$shape]]))
  } else {
    16
  }

  # 创建3D散点图
  s3d <- scatterplot3d(plot_data[,c("PC1","PC2","PC3")],
                       color = colors,
                       pch = shapes,
                       main = opts$title,
                       xlab = paste0("PC1", ifelse(!is.na(variance_explained[1]), paste0(" (", round(variance_explained[1]*100, 1), "%)"), "")),
                       ylab = paste0("PC2", ifelse(!is.na(variance_explained[2]), paste0(" (", round(variance_explained[2]*100, 1), "%)"), "")),
                       zlab = paste0("PC3", ifelse(!is.na(variance_explained[3]), paste0(" (", round(variance_explained[3]*100, 1), "%)"), "")))
  
  # 添加样本标签
  if (with_labels) {
    text(s3d$xyz.convert(plot_data[,c("PC1","PC2","PC3")]), 
         labels = plot_data$id,
         cex = opts$label_size/10,  # 调整标签大小
         pos = 4)  # 标签位置（4=右侧）
  }
  
  # 添加图例
  if (!is.null(opts$color) && opts$color %in% colnames(plot_data)) {
    legend("topright", 
           legend = levels(as.factor(plot_data[[opts$color]])),
           col = 1:length(levels(as.factor(plot_data[[opts$color]]))), 
           pch = 16,
           cex = 0.8)
  }
  
  return(s3d)
}

# 主绘图逻辑
if (is.null(opts$width)) opts$width <- 8
if (is.null(opts$height)) opts$height <- 6

if (opts$dimensions == 2) {
  # 生成普通2D PCA图
  p_2d <- create_2d_pca_plot(plot_data, with_labels = FALSE)
  pdf_out <- paste0(opts$outpre, ".pca.pdf")
  png_out <- paste0(opts$outpre, ".pca.png")
  
  # 修复：移除ggsave中的family参数
  ggsave(
    filename = pdf_out,
    plot = p_2d,
    width = opts$width,
    height = opts$height
  )
  
  ggsave(
    filename = png_out,
    plot = p_2d,
    width = opts$width,
    height = opts$height
  )
  
  # 生成带标签的2D PCA图
  p_2d_labeled <- create_2d_pca_plot(plot_data, with_labels = TRUE)
  pdf_labeled_out <- paste0(opts$outpre, ".pca_labeled.pdf")
  png_labeled_out <- paste0(opts$outpre, ".pca_labeled.png")
  
  ggsave(
    filename = pdf_labeled_out,
    plot = p_2d_labeled,
    width = opts$width,
    height = opts$height
  )
  
  ggsave(
    filename = png_labeled_out,
    plot = p_2d_labeled,
    width = opts$width,
    height = opts$height
  )
  
  cat("2D PCA图已保存至:", pdf_out, "和", png_out, "\n")
  cat("带标签的2D PCA图已保存至:", pdf_labeled_out, "和", png_labeled_out, "\n")
  
} else if (opts$dimensions == 3) {
  # 生成普通3D PCA图
  pdf_3d_out <- paste0(opts$outpre, ".pca_3d.pdf")
  png_3d_out <- paste0(opts$outpre, ".pca_3d.png")
  
  # 保存PDF版本
  pdf(pdf_3d_out, width = opts$width, height = opts$height)
  create_3d_pca_plot(plot_data, with_labels = FALSE)
  dev.off()
  
  # 保存PNG版本
  png(png_3d_out, width = opts$width*100, height = opts$height*100)
  create_3d_pca_plot(plot_data, with_labels = FALSE)
  dev.off()
  
  # 生成带标签的3D PCA图
  pdf_3d_labeled_out <- paste0(opts$outpre, ".pca_3d_labeled.pdf")
  png_3d_labeled_out <- paste0(opts$outpre, ".pca_3d_labeled.png")
  
  # 保存带标签的PDF版本
  pdf(pdf_3d_labeled_out, width = opts$width, height = opts$height)
  create_3d_pca_plot(plot_data, with_labels = TRUE)
  dev.off()
  
  # 保存带标签的PNG版本
  png(png_3d_labeled_out, width = opts$width*100, height = opts$height*100)
  create_3d_pca_plot(plot_data, with_labels = TRUE)
  dev.off()
  
  cat("3D PCA图已保存至:", pdf_3d_out, "和", png_3d_out, "\n")
  cat("带标签的3D PCA图已保存至:", pdf_3d_labeled_out, "和", png_3d_labeled_out, "\n")
  
} else {
  stop("维度参数必须是2或3")
}

