library(tidyverse)
library(reshape2)
library(pROC)
library(reshape2)
library(cowplot)
library(qiime2R)
library(vegan)
library(ggpubr) 
library(Hmisc)
library(correctR)
library(patchwork)

setwd("/home/dongbiao/GCN/results")
fold <- c("fold_1", "fold_2", "fold_3", "fold_4", "fold_5")
## synthetic data
metadata <- read.delim("/home/dongbiao/software/Phylo-Spec/data/Synthetic_Dataset_1/metadata.txt", check.names = FALSE, stringsAsFactors = FALSE)
rownames(metadata) <- metadata$sample_id
# metadata$group <- as.factor(metadata$group) 
metadata[metadata$group == 0, "group"] <- c("Group S1 + S3")
metadata[metadata$group == 1, "group"] <- "Group S2 + S4"
n <- 1
p <- list()
groups <- c("Bray_Curtis", "Weighted_Unifrac")
for (method in c("bray_curtis", "weighted_unifrac")){
  dist <- read_qza(paste0("/home/dongbiao/software/Phylo-Spec/data/Synthetic_Dataset_1/beta/", method, "_distance_matrix.qza"))$data
  dist <- as.dist(dist)
  adonis_result <- adonis2(dist ~ group, data = metadata, permutations = 999)
  R2_val <- round(adonis_result$R2[1], 3)
  P_val  <- adonis_result$`Pr(>F)`[1]
  stats_text <- paste("PERMANOVA:\nR2 =", R2_val, "\nP =", P_val)
  
  pcoa_bc <- cmdscale(dist, k = 2, eig = TRUE)
  var_exp <- round(pcoa_bc$eig / sum(pcoa_bc$eig) * 100, 1)
  PC1_label <- paste0("PC1 (", var_exp[1], "%)")
  PC2_label <- paste0("PC2 (", var_exp[2], "%)")
  plot_data <- data.frame(PC1 = pcoa_bc$points[,1],
                          PC2 = pcoa_bc$points[,2])
  plot_data <- merge(plot_data, metadata, by = "row.names")
  
  stats_text <- paste("R2 =", R2_val, "\n P =", P_val)
  
  p[[n]] <- ggplot(plot_data, aes(x = PC1, y = PC2, color = group, fill = group)) +
    geom_point(size = 3, alpha = 0.5) + 
    stat_ellipse(geom = "polygon", alpha = 0.2, level = 0.97, show.legend = FALSE) +
    labs(x = PC1_label, y = PC2_label, title = groups[n], color = NULL, fill = NULL) +
    annotate("text", 
             x = max(plot_data$PC1), 
             y = max(plot_data$PC2),
             label = stats_text, hjust = 1, vjust = 1, size = 4) +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5, size = 12),
          axis.text = element_text(size = 12),
          axis.title = element_text(size = 12)) +
    guides(color = guide_legend(override.aes = list(size = 3)))
  
  n <- n + 1
}
combined <- p[[1]] + p[[2]] + 
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

### RF
df <- read.csv("../data/synthetic_data/results/RF_results.csv")
df[, "label"] <- metadata[df[, 1], "group"] 
RF <- c()
for (i in unique(df$fold)){
    temp <- df %>% filter(fold == i)
    roc_result <- roc(temp$label, temp$pred_prob)
    RF <- c(RF, auc(roc_result))
}
### DeepPhylo
DeepPhylo <- c()
for (i in c(1:5)){
    df <- read.csv(paste0("../data/synthetic_data/results/predictions_deepphylo_", i, ".csv"))
    df[, "label"] <- metadata[df[, 1], "group"]
    roc_result <- roc(df$label, df$Prob_1)
    DeepPhylo <- c(DeepPhylo, auc(roc_result))
}
### Phylo_spec
Phylo_Spec <- c()
for (i in c(1:5)){
    df <- read.csv(paste0("../data/synthetic_data/output/predictions_", i, ".csv"))
    df[, "label"] <- metadata[df[, 1], "group"]
    roc_result <- roc(df$label, df$Prob_Class_1)
    Phylo_Spec <- c(Phylo_Spec, auc(roc_result))
}
### GCN
GCN <- c()
for (i in c(1:5)){
    df <- read.csv(paste0("../data/synthetic_data/results/predictions_", i, ".csv"))
    roc_result <- roc(df$True_Label, df$Prob_Class_1)
    GCN <- c(GCN, auc(roc_result))
}
plot_df <- data.frame(fold = fold, RF = RF, DeepPhylo = DeepPhylo, 
                      Phylo_Spec = Phylo_Spec, PhyloGCNE = GCN)
plot_df <- plot_df %>% melt(id.vars = "fold")
plot_df$variable <- factor(plot_df$variable, levels = c("PhyloGCNE", "Phylo_Spec", "DeepPhylo", "RF"))

p <- ggplot(plot_df, aes(x = variable, y = value)) +
  geom_boxplot() +
  geom_line(aes(group=fold), color = "black") +
  geom_point(size = 3) + 
  labs(x = "", y = "AUC", title = "Synthetic data") +
  theme_bw() +
  theme(axis.text = element_text(size = 12))
p <- plot_grid(combined, p, align="hv", labels = c("a", "b"),
               nrow = 2, ncol=1, plot=FALSE, axis="lb")
ggsave(p, filename = "synthetic_results.pdf", width = 6, height = 7, useDingbats=FALSE, dpi = 600)
ggsave(p, filename = "synthetic_results.png", width = 6, height = 7, dpi = 600)

### benchmark
my_comparisons <- list(c("PhyloGCNE", "Phylo_Spec"),
                       c("PhyloGCNE", "DeepPhylo"),
                       c("PhyloGCNE", "RF"))

# ── helpers ──────────────────────────────────────────────────────────────────
p2sig <- function(p) {
  if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
}

kfold_signif <- function(scores_list, k = 5, p_adjust = "BH") {
  raw_p <- numeric(length(my_comparisons))
  for (i in seq_along(my_comparisons)) {
    comp <- my_comparisons[[i]]
    x    <- scores_list[[comp[1]]]
    y    <- scores_list[[comp[2]]]
    
    if (setequal(comp, c("PhyloGCNE", "Phylo_Spec"))) {
      x <- x[1:k]
      y <- y[1:k]
    }
    n <- length(x)
    res      <- kfold_ttest(x = x, y = y, n = n, k = k, tailed = "two")
    raw_p[i] <- as.numeric(res$p.value)
  }
  adj_p <- p.adjust(raw_p, method = p_adjust)
  sapply(adj_p, p2sig)
}


make_plot <- function(plot_df, scores_list, title_str) {
  labels <- kfold_signif(scores_list,)
  ggplot(plot_df, aes(x = variable, y = value)) +
    geom_boxplot(width = 0.4, alpha = 0.3, color = "gray50", outlier.shape = NA) +
    # geom_line(aes(group = fold), color = "gray50", alpha = 0.3) +
    geom_point(size = 3, alpha = 0.3, color = "gray40") +
    stat_summary(fun.data = mean_cl_normal, geom = "errorbar",
                 width = 0.15, color = "darkred", size = 0.8) +
    stat_summary(fun = mean, geom = "point", shape = 18, size = 3.5, color = "darkred") +
    geom_signif(comparisons = my_comparisons,
                annotations = labels,
                step_increase = 0.12,
                tip_length   = 0.02,
                vjust = 0.5) +
    labs(x = "", y = "AUC", title = title_str) +
    theme_bw() +
    theme(axis.text   = element_text(size = 12),
          axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1))
}

# ── IBD 16S ──────────────────────────────────────────────────────────────────
metadata <- read.csv("/home/dongbiao/software/Phylo-Spec/data/Real_Dateset_16S_IBD/metadata.tsv",
                     sep = "\t", row.names = 1)

df_1 <- read.csv("../data/IBD_16S/results/RF_results.csv")
df_2 <- read.csv("../data/IBD_16S/results/RF_results_5r_5f.csv")
df <- rbind(df_1, df_2) %>% filter(!(fold %in% c("fold_r1_f1", "fold_r1_f2", 
                                               "fold_r1_f3", "fold_r1_f4", "fold_r1_f5")))
df[, "label"] <- metadata[df[, 1], "group"]
RF <- sapply(unique(df$fold), function(i) {
  temp <- df %>% filter(fold == i)
  auc(roc(temp$label, temp$pred_prob))
})

DeepPhylo <- sapply(sub("^fold_", "", unique(names(RF))), function(i) {
  df <- read.csv(paste0("../data/IBD_16S/results/predictions_deepphylo_", i, ".csv"))
  df[, "label"] <- metadata[df[, 1], "group"]
  auc(roc(df$label, df$Prob_1))
})

Phylo_Spec <- sapply(c(1:5), function(i) {
  df <- read.csv(paste0("../data/IBD_16S/output/predictions_", i, ".csv"))
  df[, "label"] <- metadata[df[, 1], "group"]
  auc(roc(df$label, df$Prob_Class_1))
})

GCN <- sapply(sub("^fold_", "", unique(names(RF))), function(i) {
  df <- read.csv(paste0("../data/IBD_16S/results/predictions_", i, ".csv"))
  auc(roc(df$True_Label, df$Prob_Class_1))
})

plot_df <- data.frame(fold = c(sub("^fold_", "", names(RF)), 
                               sub("^fold_", "", names(RF)),
                               c(1:5), sub("^fold_", "", names(RF))), 
                      value = c(RF, DeepPhylo, Phylo_Spec, GCN),
                      variable = c(rep("RF", length(RF)), rep("DeepPhylo", length(DeepPhylo)),
                                   rep("Phylo_Spec", length(Phylo_Spec)), rep("PhyloGCNE", length(GCN)))) %>%
  mutate(variable = factor(variable, levels = c("PhyloGCNE", "Phylo_Spec", "DeepPhylo", "RF")))

p1 <- make_plot(plot_df,
                list(PhyloGCNE = GCN, Phylo_Spec = Phylo_Spec,
                     DeepPhylo = DeepPhylo, RF = RF), title_str = "IBD_16S")

# ── CRC 16S ──────────────────────────────────────────────────────────────────
metadata <- read.csv("/home/dongbiao/software/Phylo-Spec/data/Real_Dateset_16S_CRC/metadata.tsv",
                     sep = "\t", row.names = 1)

df_1 <- read.csv("../data/CRC_16S/results/RF_results.csv")
df_2 <- read.csv("../data/CRC_16S/results/RF_results_5r_5f.csv")
df <- rbind(df_1, df_2) %>% filter(!(fold %in% c("fold_r1_f1", "fold_r1_f2", 
                                                 "fold_r1_f3", "fold_r1_f4", "fold_r1_f5")))
df[, "label"] <- metadata[df[, 1], "group"]
RF <- sapply(unique(df$fold), function(i) {
  temp <- df %>% filter(fold == i)
  auc(roc(temp$label, temp$pred_prob))
})

DeepPhylo <- sapply(sub("^fold_", "", unique(names(RF))), function(i) {
  df <- read.csv(paste0("../data/CRC_16S/results/predictions_deepphylo_", i, ".csv"))
  df[, "label"] <- metadata[df[, 1], "group"]
  auc(roc(df$label, df$Prob_1))
})

Phylo_Spec <- sapply(c(1:5), function(i) {
  df <- read.csv(paste0("../data/CRC_16S/output/predictions_", i, ".csv"))
  df[, "label"] <- metadata[df[, 1], "group"]
  auc(roc(df$label, df$Prob_Class_1))
})


GCN <- sapply(sub("^fold_", "", unique(names(RF))), function(i) {
  df <- read.csv(paste0("../data/CRC_16S/results/predictions_", i, ".csv"))
  auc(roc(df$True_Label, df$Prob_Class_1))
})

plot_df <- data.frame(fold = c(sub("^fold_", "", names(RF)), 
                               sub("^fold_", "", names(RF)),
                               c(1:5), sub("^fold_", "", names(RF))), 
                      value = c(RF, DeepPhylo, Phylo_Spec, GCN),
                      variable = c(rep("RF", length(RF)), rep("DeepPhylo", length(DeepPhylo)),
                                   rep("Phylo_Spec", length(Phylo_Spec)), rep("PhyloGCNE", length(GCN)))) %>%
  mutate(variable = factor(variable, levels = c("PhyloGCNE", "Phylo_Spec", "DeepPhylo", "RF")))

p2 <- make_plot(plot_df,
                list(PhyloGCNE = GCN, Phylo_Spec = Phylo_Spec,
                     DeepPhylo = DeepPhylo, RF = RF), title_str = "CRC_16S")

# ── Dietary Fiber 16S ────────────────────────────────────────────────────────
metadata <- read.csv("/home/dongbiao/GCN/data/dietary_fiber/metadata.tsv",
                     sep = "\t", row.names = 1)

df_1 <- read.csv("../data/dietary_fiber/results/RF_results.csv")
df_2 <- read.csv("../data/dietary_fiber/results/RF_results_5r_5f.csv")
df <- rbind(df_1, df_2) %>% filter(!(fold %in% c("fold_r1_f1", "fold_r1_f2", 
                                                 "fold_r1_f3", "fold_r1_f4", "fold_r1_f5")))
df[, "label"] <- metadata[df[, 1], "group"]
RF <- sapply(unique(df$fold), function(i) {
  temp <- df %>% filter(fold == i)
  auc(roc(temp$label, temp$pred_prob))
})

DeepPhylo <- sapply(sub("^fold_", "", unique(names(RF))), function(i) {
  df <- read.csv(paste0("../data/dietary_fiber/results/predictions_deepphylo_", i, ".csv"))
  df[, "label"] <- metadata[df[, 1], "group"]
  auc(roc(df$label, df$Prob_1))
})

Phylo_Spec <- sapply(1:5, function(i) {
  df <- read.csv(paste0("../data/dietary_fiber/output/predictions_", i, ".csv"))
  df[, "label"] <- metadata[df[, 1], "group"]
  auc(roc(df$label, df$Prob_Class_1))
})

GCN <- sapply(sub("^fold_", "", unique(names(RF))), function(i) {
  df <- read.csv(paste0("../data/dietary_fiber/results/predictions_", i, ".csv"))
  auc(roc(df$True_Label, df$Prob_Class_1))
})

plot_df <- data.frame(fold = c(sub("^fold_", "", names(RF)), 
                               sub("^fold_", "", names(RF)),
                               c(1:5), sub("^fold_", "", names(RF))), 
                      value = c(RF, DeepPhylo, Phylo_Spec, GCN),
                      variable = c(rep("RF", length(RF)), rep("DeepPhylo", length(DeepPhylo)),
                                   rep("Phylo_Spec", length(Phylo_Spec)), rep("PhyloGCNE", length(GCN)))) %>%
  mutate(variable = factor(variable, levels = c("PhyloGCNE", "Phylo_Spec", "DeepPhylo", "RF")))

p3 <- make_plot(plot_df,
                list(PhyloGCNE = GCN, Phylo_Spec = Phylo_Spec,
                     DeepPhylo = DeepPhylo, RF = RF), title_str = "Fiber_16S")

# ── OSCC 16S ─────────────────────────────────────────────────────────────────
metadata <- read.csv("../data/OSCC_16S/metadata.tsv",
                     sep = "\t", row.names = 1)

df_1 <- read.csv("../data/OSCC_16S/results/RF_results.csv")
df_2 <- read.csv("../data/OSCC_16S/results/RF_results_5r_5f.csv")
df <- rbind(df_1, df_2) %>% filter(!(fold %in% c("fold_r1_f1", "fold_r1_f2", 
                                                 "fold_r1_f3", "fold_r1_f4", "fold_r1_f5")))
df[, "label"] <- metadata[df[, 1], "group"]
RF <- sapply(unique(df$fold), function(i) {
  temp <- df %>% filter(fold == i)
  auc(roc(temp$label, temp$pred_prob))
})

DeepPhylo <- sapply(sub("^fold_", "", unique(names(RF))), function(i) {
  df <- read.csv(paste0("../data/OSCC_16S/results/predictions_deepphylo_", i, ".csv"))
  df[, "label"] <- metadata[df[, 1], "group"]
  auc(roc(df$label, df$Prob_1))
})

Phylo_Spec <- sapply(1:5, function(i) {
  df <- read.csv(paste0("../data/OSCC_16S/output/predictions_", i, ".csv"))
  df[, "label"] <- metadata[df[, 1], "group"]
  auc(roc(df$label, df$Prob_Class_1))
})

GCN <- sapply(sub("^fold_", "", unique(names(RF))), function(i) {
  df <- read.csv(paste0("../data/OSCC_16S/results/predictions_", i, ".csv"))
  auc(roc(df$True_Label, df$Prob_Class_1))
})

plot_df <- data.frame(fold = c(sub("^fold_", "", names(RF)), 
                               sub("^fold_", "", names(RF)),
                               c(1:5), sub("^fold_", "", names(RF))), 
                      value = c(RF, DeepPhylo, Phylo_Spec, GCN),
                      variable = c(rep("RF", length(RF)), rep("DeepPhylo", length(DeepPhylo)),
                                   rep("Phylo_Spec", length(Phylo_Spec)), rep("PhyloGCNE", length(GCN)))) %>%
  mutate(variable = factor(variable, levels = c("PhyloGCNE", "Phylo_Spec", "DeepPhylo", "RF")))

p4 <- make_plot(plot_df,
                list(PhyloGCNE = GCN, Phylo_Spec = Phylo_Spec,
                     DeepPhylo = DeepPhylo, RF = RF), title_str = "OSCC_16S")


# ── Gastritis 16S ────────────────────────────────────────────────────────────
metadata <- read.csv("../data/Gastritis_16S/metadata.tsv",
                     sep = "\t", row.names = 1)

df_1 <- read.csv("../data/Gastritis_16S/results/RF_results.csv")
df_2 <- read.csv("../data/Gastritis_16S/results/RF_results_5r_5f.csv")
df <- rbind(df_1, df_2) %>% filter(!(fold %in% c("fold_r1_f1", "fold_r1_f2", 
                                                 "fold_r1_f3", "fold_r1_f4", "fold_r1_f5")))
df[, "label"] <- metadata[df[, 1], "group"]
RF <- sapply(unique(df$fold), function(i) {
  temp <- df %>% filter(fold == i)
  auc(roc(temp$label, temp$pred_prob))
})

DeepPhylo <- sapply(sub("^fold_", "", unique(names(RF))), function(i) {
  df <- read.csv(paste0("../data/Gastritis_16S/results/predictions_deepphylo_", i, ".csv"))
  df[, "label"] <- metadata[df[, 1], "group"]
  auc(roc(df$label, df$Prob_1))
})

Phylo_Spec <- sapply(1:5, function(i) {
  df <- read.csv(paste0("../data/Gastritis_16S/output/predictions_", i, ".csv"))
  df[, "label"] <- metadata[df[, 1], "group"]
  auc(roc(df$label, df$Prob_Class_1))
})

GCN <- sapply(sub("^fold_", "", unique(names(RF))), function(i) {
  df <- read.csv(paste0("../data/Gastritis_16S/results/predictions_", i, ".csv"))
  auc(roc(df$True_Label, df$Prob_Class_1))
})

plot_df <- data.frame(fold = c(sub("^fold_", "", names(RF)), 
                               sub("^fold_", "", names(RF)),
                               c(1:5), sub("^fold_", "", names(RF))), 
                      value = c(RF, DeepPhylo, Phylo_Spec, GCN),
                      variable = c(rep("RF", length(RF)), rep("DeepPhylo", length(DeepPhylo)),
                                   rep("Phylo_Spec", length(Phylo_Spec)), rep("PhyloGCNE", length(GCN)))) %>%
  mutate(variable = factor(variable, levels = c("PhyloGCNE", "Phylo_Spec", "DeepPhylo", "RF")))

p5 <- make_plot(plot_df,
                list(PhyloGCNE = GCN, Phylo_Spec = Phylo_Spec,
                     DeepPhylo = DeepPhylo, RF = RF), title_str = "GC_16S")

# ── CRC WGS ──────────────────────────────────────────────────────────────────
metadata <- read.csv("/home/dongbiao/software/Phylo-Spec/data/Real_Dateset_WGS_CRC/metadata.tsv",
                     sep = "\t", row.names = 1)

df_1 <- read.csv("../data/CRC_WGS/results/RF_results.csv")
df_2 <- read.csv("../data/CRC_WGS/results/RF_results_5r_5f.csv")
df <- rbind(df_1, df_2) %>% filter(!(fold %in% c("fold_r1_f1", "fold_r1_f2", 
                                                 "fold_r1_f3", "fold_r1_f4", "fold_r1_f5")))
df[, "label"] <- metadata[df[, 1], "group"]
RF <- sapply(unique(df$fold), function(i) {
  temp <- df %>% filter(fold == i)
  auc(roc(temp$label, temp$pred_prob))
})

DeepPhylo <- sapply(sub("^fold_", "", unique(names(RF))), function(i) {
  df <- read.csv(paste0("../data/CRC_WGS/results/predictions_deepphylo_", i, ".csv"))
  df[, "label"] <- metadata[df[, 1], "group"]
  auc(roc(df$label, df$Prob_1))
})

Phylo_Spec <- sapply(1:5, function(i) {
  df <- read.csv(paste0("../data/CRC_WGS/output/predictions_", i, ".csv"))
  df[, "label"] <- metadata[df[, 1], "group"]
  auc(roc(df$label, df$Prob_Class_1))
})

GCN <- sapply(sub("^fold_", "", unique(names(RF))), function(i) {
  df <- read.csv(paste0("../data/CRC_WGS/results/predictions_", i, ".csv"))
  auc(roc(df$True_Label, df$Prob_Class_1))
})

plot_df <- data.frame(fold = c(sub("^fold_", "", names(RF)), 
                               sub("^fold_", "", names(RF)),
                               c(1:5), sub("^fold_", "", names(RF))), 
                      value = c(RF, DeepPhylo, Phylo_Spec, GCN),
                      variable = c(rep("RF", length(RF)), rep("DeepPhylo", length(DeepPhylo)),
                                   rep("Phylo_Spec", length(Phylo_Spec)), rep("PhyloGCNE", length(GCN)))) %>%
  mutate(variable = factor(variable, levels = c("PhyloGCNE", "Phylo_Spec", "DeepPhylo", "RF")))

p6 <- make_plot(plot_df,
                list(PhyloGCNE = GCN, Phylo_Spec = Phylo_Spec,
                     DeepPhylo = DeepPhylo, RF = RF), title_str = "CRC_WGS")

# ── T2D WGS ──────────────────────────────────────────────────────────────────
metadata <- read.csv("/home/dongbiao/software/Phylo-Spec/data/Real_Dateset_WGS_T2D/metadata.tsv",
                     sep = "\t", row.names = 1)

df_1 <- read.csv("../data/T2D_WGS/results/RF_results.csv")
df_2 <- read.csv("../data/T2D_WGS/results/RF_results_5r_5f.csv")
df <- rbind(df_1, df_2) %>% filter(!(fold %in% c("fold_r1_f1", "fold_r1_f2", 
                                                 "fold_r1_f3", "fold_r1_f4", "fold_r1_f5")))
df[, "label"] <- metadata[df[, 1], "group"]
RF <- sapply(unique(df$fold), function(i) {
  temp <- df %>% filter(fold == i)
  auc(roc(temp$label, temp$pred_prob))
})

DeepPhylo <- sapply(sub("^fold_", "", unique(names(RF))), function(i) {
  df <- read.csv(paste0("../data/T2D_WGS/results/predictions_deepphylo_", i, ".csv"))
  df[, "label"] <- metadata[df[, 1], "group"]
  auc(roc(df$label, df$Prob_1))
})

Phylo_Spec <- sapply(1:5, function(i) {
  df <- read.csv(paste0("../data/T2D_WGS/output/predictions_", i, ".csv"))
  df[, "label"] <- metadata[df[, 1], "group"]
  auc(roc(df$label, df$Prob_Class_1))
})

GCN <- sapply(sub("^fold_", "", unique(names(RF))), function(i) {
  df <- read.csv(paste0("../data/T2D_WGS/results/predictions_", i, ".csv"))
  auc(roc(df$True_Label, df$Prob_Class_1))
})

plot_df <- data.frame(fold = c(sub("^fold_", "", names(RF)), 
                               sub("^fold_", "", names(RF)),
                               c(1:5), sub("^fold_", "", names(RF))), 
                      value = c(RF, DeepPhylo, Phylo_Spec, GCN),
                      variable = c(rep("RF", length(RF)), rep("DeepPhylo", length(DeepPhylo)),
                                   rep("Phylo_Spec", length(Phylo_Spec)), rep("PhyloGCNE", length(GCN)))) %>%
  mutate(variable = factor(variable, levels = c("PhyloGCNE", "Phylo_Spec", "DeepPhylo", "RF")))

p7 <- make_plot(plot_df,
                list(PhyloGCNE = GCN, Phylo_Spec = Phylo_Spec,
                     DeepPhylo = DeepPhylo, RF = RF), title_str = "T2D_WGS")

# ── Multi-classification ──────────────────────────────────────────────────────
metadata <- read.csv("/home/dongbiao/software/Phylo-Spec/data/Real_Dateset_Multi-classification/metadata.tsv",
                     sep = "\t", row.names = 1)

classes   <- c("ASD", "CRC", "HC", "IBD", "IBS")

df_1 <- read.csv("../data/Multi_classification/results/RF_results.csv")
df_2 <- read.csv("../data/Multi_classification/results/RF_results_5r_5f.csv")
df <- rbind(df_1, df_2) %>% filter(!(fold %in% c("fold_r1_f1", "fold_r1_f2", 
                                                 "fold_r1_f3", "fold_r1_f4", "fold_r1_f5")))
colnames(df) <- c("sample_id", "fold", "ASD", "CRC", "HC", "IBD", "IBS")
df <- df %>% melt(id.vars = c("sample_id", "fold"))
RF <- c()
fold_list <- sub("^fold_", "", unique(df$fold))
for (j in c("ASD", "CRC", "HC", "IBD", "IBS")){
  for (i in unique(df$fold)){
    temp <- df %>% filter(fold == i) %>% filter(variable == j)
    temp[, "label"] <- 0
    temp[metadata[temp[, 1], "disease"] == j, "label"] <- 1
    roc_result <- roc(temp$label, temp$value)
    RF <- c(RF, auc(roc_result))
  }
}

DeepPhylo <- c()
for (j in c("ASD", "CRC", "HC", "IBD", "IBS")){
  for (i in fold_list){
    df <- read.csv(paste0("../data/Multi_classification/results/predictions_deepphylo_", i, ".csv"))
    colnames(df) <- c("sample_id", "ASD", "CRC", "HC", "IBD", "IBS")
    df <- df %>% melt(id.vars = c("sample_id")) %>% filter(variable == j)
    df[, "label"] <- 0
    df[metadata[df[, "sample_id"], "disease"] == j, "label"] <- 1
    roc_result <- roc(df$label, df$value)
    DeepPhylo <- c(DeepPhylo, auc(roc_result))
  }
}

Phylo_Spec <- c()
for (j in c("ASD", "CRC", "HC", "IBD", "IBS")){
  for (i in c(1:5)){
    df <- read.csv(paste0("../data/Multi_classification/output/predictions_", i, ".csv"))
    colnames(df) <- c("sample_id", "ASD", "CRC", "HC", "IBD", "IBS")
    df <- df %>% melt(id.vars = c("sample_id")) %>% filter(variable == j)
    df[, "label"] <- 0
    df[metadata[df[, "sample_id"], "disease"] == j, "label"] <- 1
    roc_result <- roc(df$label, df$value)
    Phylo_Spec <- c(Phylo_Spec, auc(roc_result))
  }
}

GCN <- c()
for (j in c("ASD", "CRC", "HC", "IBD", "IBS")){
  for (i in fold_list){
    df <- read.csv(paste0("../data/Multi_classification/results/predictions_", i, ".csv"))
    colnames(df) <- c("sample_id", "ASD", "CRC", "HC", "IBD", "IBS", "label")
    df <- df %>% melt(id.vars = c("sample_id", "label")) %>% filter(variable == j)
    df[, "label"] <- 0
    df[metadata[df[, "sample_id"], "disease"] == j, "label"] <- 1
    roc_result <- roc(df$label, df$value)
    GCN <- c(GCN, auc(roc_result))
  }
}

# average across classes per fold → 5 values per model
RF_fold        <- tapply(RF, rep(1:25, times = length(classes)), mean)
DeepPhylo_fold <- tapply(DeepPhylo, rep(1:25, times = length(classes)), mean)
Phylo_Spec_fold <- tapply(Phylo_Spec, rep(1:5, times = length(classes)), mean)
GCN_fold       <- tapply(GCN, rep(1:25, times = length(classes)), mean)

plot_df <- data.frame(fold = c(fold_list, fold_list, c(1:5), fold_list), 
                      value = c(RF_fold, DeepPhylo_fold, Phylo_Spec_fold, GCN_fold),
                      variable = c(rep("RF", length(RF_fold)), rep("DeepPhylo", length(DeepPhylo_fold)),
                                   rep("Phylo_Spec", length(Phylo_Spec_fold)), rep("PhyloGCNE", length(GCN_fold)))) %>%
  mutate(variable = factor(variable, levels = c("PhyloGCNE", "Phylo_Spec", "DeepPhylo", "RF")))

p8 <- make_plot(plot_df,
                list(PhyloGCNE = GCN_fold, Phylo_Spec = Phylo_Spec_fold,
                     DeepPhylo = DeepPhylo_fold, RF = RF_fold), title_str = "Multiclass")

# ── combine & save ────────────────────────────────────────────────────────────
p <- plot_grid(p1, p2, p3, p4, p5, p6, p7, p8,
               align = "hv",
               labels = c("a","b","c","d","e","f","g","h"),
               nrow = 2, ncol = 4)

ggsave(p, filename = "Benchmark_auc.png", width = 12, height = 7, dpi = 600)
ggsave(p, filename = "Benchmark_auc.pdf", width = 12, height = 7, dpi = 600)

### Leave one study out CRC 16S
metadata <- read.csv("../data/CRC_16S/metadata.tsv", 
                     sep = "\t", row.names = 1)
### RF
df <- read.csv("../data/CRC_16S/results/RF_results_loso.csv")
df[, "label"] <- metadata[df[, 1], "group"]
RF <- c()
for (i in unique(df$fold)){
  temp <- df %>% filter(fold == i)
  roc_result <- roc(temp$label, temp$pred_prob)
  RF <- c(RF, auc(roc_result))
}
### DeepPhylo
DeepPhylo <- c()
for (i in c(1:6)){
  df <- read.csv(paste0("../data/CRC_16S/results_loso/predictions_deepphylo_", i, ".csv"))
  df[, "label"] <- metadata[df[, 1], "group"]
  roc_result <- roc(df$label, df$Prob_1)
  DeepPhylo <- c(DeepPhylo, auc(roc_result))
}
### Phylo_spec
Phylo_Spec <- c()
for (i in c(1:6)){
  df <- read.csv(paste0("../data/CRC_16S/output_loso/predictions_", i, ".csv"))
  df[, "label"] <- metadata[df[, 1], "group"]
  roc_result <- roc(df$label, df$Prob_Class_1)
  Phylo_Spec <- c(Phylo_Spec, auc(roc_result))
}
### GCN
GCN <- c()
for (i in c(1:6)){
  df <- read.csv(paste0("../data/CRC_16S/results_loso/predictions_", i, ".csv"))
  roc_result <- roc(df$True_Label, df$Prob_Class_1)
  GCN <- c(GCN, auc(roc_result))
}

study <- c('PRJNA911189', 'PRJEB6070', 'PRJNA280026', 'PRJNA318004',
           'PRJNA325650', 'PRJNA290926')
plot_df <- data.frame(study = study, RF = RF, DeepPhylo = DeepPhylo, 
                      Phylo_Spec = Phylo_Spec, PhyloGCNE = GCN)
plot_df <- plot_df %>% melt(id.vars = "study")
plot_df$variable <- factor(plot_df$variable, levels = c("PhyloGCNE", "Phylo_Spec", "DeepPhylo", "RF"))
my_comparisons <- list( c("PhyloGCNE", "Phylo_Spec"), 
                        c("PhyloGCNE", "DeepPhylo"), 
                        c("PhyloGCNE", "RF"))
p <- ggplot(plot_df, aes(x = variable, y = value, color=study)) +
  # geom_boxplot(alpha = 0.6, outlier.shape = NA) + 
  geom_point(size = 3, alpha = 0.7) + 
  stat_summary(fun.data = mean_cl_normal, geom = "errorbar", 
               width = 0.2, color = "darkred", size = 0.8) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 3, color = "darkred") +
  geom_line(aes(group=study), alpha = 0.8) +
  scale_color_brewer(palette = "Paired") +
  labs(x = "", y = "AUC", title = "CRC_16S") +
  theme_bw() +
  theme(axis.text = element_text(size = 12),
        axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1))
ggsave(p, filename = "Leave_one_study_auc.pdf",width = 4.5, height = 3.5, useDingbats=FALSE, dpi=600)
ggsave(p, filename = "Leave_one_study_auc.png",width = 4.5, height = 3.5, dpi=600)

