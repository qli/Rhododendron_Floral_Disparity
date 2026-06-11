### R scripts for analyses in:
### Article: Multidimensional floral disparity in Rhododendron: Evolutionary constraints and environmental filtering in a generalized pollination system
### Authors: Qianni Shen, Ni He, Yilong Kang, Fei Wang, Jing-Yi Lu, Qin Li
### DOI:
### compiled by Qianni Shen & Qin Li 202606

# ------------------------------------------------------------------------
### Trait variation analysis: 
# (1) PCA for separate trait dimensions and multidimensional space
# (2) dissimilarity via MVNH for two major subgenera
# ------------------------------------------------------------------------

library(tidyverse)
library(patchwork)
library(ggnewscale)

source("./Rscript_00_functions.R")
# ------------------------------------------------------------------------
### Visualization for separate trait dimensions (shape, size, nectar)
# ------------------------------------------------------------------------

# load data
trait_ind_dfl = read_csv("data/trait_ind_data.csv")

# plot shape with a wide data frame
shape_ind = trait_ind_dfl %>% filter(trait_type == "shape") %>% 
  pivot_wider(names_from = trait, values_from = value)

subgenus_to_plot = names(which(table(shape_ind$subgenus) >= 10))
shape_plot <- ggplot(shape_ind, aes(shape_PC1, shape_PC2, fill = subgenus)) +
  geom_point(size = 2, shape = 21, color = "black", alpha = 0.8) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey") +
  stat_ellipse(
    data = subset(shape_ind, subgenus %in% subgenus_to_plot),
    aes(group = subgenus), type = "norm", geom = "polygon",
    level = 0.95, alpha = 0.1, linewidth = 1, show.legend = FALSE) +
  scale_fill_manual(values = colour_subgenus) +
  labs(x = "PC1 (53.54%)",y = "PC2 (15.16%)",
       title = "(a) Shape") +
  theme_common

# plot size with a wide data frame
size_ind = trait_ind_dfl %>% filter(trait_type == "size") %>% 
  pivot_wider(names_from = trait, values_from = value)

subgenus_to_plot = names(which(table(size_ind$subgenus) >= 10))
size_plot <- ggplot(size_ind, aes(size_PC1, size_PC2, fill = subgenus)) +
  geom_point(size = 2, shape = 21, color = "black", alpha = 0.8) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey") +
  stat_ellipse(
    data = subset(size_ind, subgenus %in% subgenus_to_plot),
    aes(group = subgenus), type = "norm", geom = "polygon",
    level = 0.95, alpha = 0.1, linewidth = 1, show.legend = FALSE) +
  scale_fill_manual(values = colour_subgenus) +
  labs(x = "PC1 (79.91%)", y = "PC2 (9.12%)",
       title = "(b) Size") +
  theme_common

# plot nectar with a wide data frame
nectar_ind = trait_ind_dfl %>% filter(trait_type == "nectar") %>% 
  pivot_wider(names_from = trait, values_from = value)

subgenus_to_plot = names(which(table(nectar_ind$subgenus) >= 15))
nectar_plot <- ggplot(nectar_ind, aes(n_vol, n_sugar, fill = subgenus)) +
  geom_point(size = 2, shape = 21, color = "black", alpha = 0.8) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey") +
  stat_ellipse(
    data = subset(nectar_ind, subgenus %in% subgenus_to_plot),
    aes(group = subgenus), type = "norm", geom = "polygon",
    level = 0.95, alpha = 0.1, linewidth = 1, show.legend = FALSE) +
  scale_fill_manual(values = colour_subgenus) +
  labs(
    x = "Nectar volume (μl)",
    y = "Nectar sugar concentration (%)",
    title = "(c) Nectar"
  ) +
  theme_common


# ------------------------------------------------------------------------
### species-level PCA analysis
# ------------------------------------------------------------------------
# assigned the common species found in WCSBG with 1, and in Gongga with 2
trait_sp_mean = read.csv("data/trait_sp_mean.csv")
trait_vars = c("shape_PC1", "shape_PC2", "shape_PC3",
               "size_PC1", "size_PC2", "n_vol","n_sugar")
# PCA
set.seed(123)
sp_pca = prcomp(trait_sp_mean[, trait_vars], center = TRUE, scale. = TRUE)
#summary(sp.pca)
#saveRDS(sp_pca, "./trait_sp_mean_pca_result.rds")

# make sign consistent for comparison
# orient according to the dominant loading
if(sp_pca$rotation["shape_PC1","PC1"] < 0){
  sp_pca$x <- -1 * sp_pca$x
  sp_pca$rotation <- -1 * sp_pca$rotation
}


# Variable loadings
var_df = as.data.frame(sp_pca$rotation) %>%
  mutate(varname = rownames(.),
         contrib_PC1 = PC1^2,
         contrib_PC2 = PC2^2,
         contrib_PC3 = PC3^2
  )

## PCA scores
trait_PC = trait_sp_mean %>% select(species, subgenus) %>% 
  left_join(data.frame(species = trait_sp_mean$species,
                       PC1 = sp_pca$x[, 1],
                       PC2 = sp_pca$x[, 2],
                       PC3 = sp_pca$x[, 3]))
#write_csv(trait_PC, "data/trait_PC_scores.csv")

## Explained variance
eig_percent = (sp_pca$sdev^2) / sum(sp_pca$sdev^2) * 100
pc1_lab = paste0("PC1 (", round(eig_percent[1], 2), "%)")
pc2_lab = paste0("PC2 (", round(eig_percent[2], 2), "%)")
pc3_lab = paste0("PC3 (", round(eig_percent[3], 2), "%)")

subgenus_two = c("Hymenanthes","Rhododendron")

## PCA plot(different PC)
arrow_scale = 4
pca12_plot <- ggplot() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey") +
  geom_point(data = trait_PC, aes(x = PC1, y = PC2, fill = subgenus),
             shape = 21, color = "black", size = 2.5) +
  stat_ellipse(data = trait_PC %>% filter(subgenus %in% subgenus_two),
               aes(x = PC1, y = PC2, fill = subgenus, group = subgenus),
               geom = "polygon", type = "norm", level = 0.95, alpha = 0.15, 
               color = NA, show.legend = FALSE) +
  scale_fill_manual(values = colour_subgenus) +
  labs(x = pc1_lab, y = pc2_lab, fill = "Subgenus") +
  new_scale_color() +
  geom_segment(data = var_df, aes(x = 0,y = 0,
                                  xend = PC1 * arrow_scale,
                                  yend = PC2 * arrow_scale,
                                  color = contrib_PC1),
               arrow = arrow(length = unit(0.25, "cm")),
               linewidth = 1) + # variable loadings
  geom_text(data = var_df,
            aes(x = PC1 * arrow_scale * 1.1,
                y = PC2 * arrow_scale * 1.1,
                label = varname), 
            position = position_jitter(1.2), 
            #fontface = 2,
            size = 4) +
  scale_color_gradient(low  = "#FDD0A2", high = "#A63603", 
                       name = "Contribution") + # arrow color gradient
  ggtitle("(d) Multidimensional") +
  theme_common +
  theme(legend.position = "right")

pca_comb_4plot <- shape_plot | size_plot | nectar_plot | pca12_plot
#pca_comb_4plot

#ggsave("plot_output/trait_PCA_comb_4plot.png", pca_comb_4plot, width = 20, height = 5, dpi = 300)

# ------------------------------------------------------------------------
### Trait dissimilarity via MVNH analysis for two major subgenera
# ------------------------------------------------------------------------

library(MVNH)

# Trait subsets
tr_Hym = trait_PC %>% filter(subgenus == "Hymenanthes") %>% select(PC1:PC3)
tr_Rho = trait_PC %>% filter(subgenus == "Rhododendron") %>% select(PC1:PC3)

# shape
shape_Hym = shape_ind %>% filter(subgenus == "Hymenanthes") %>% select(shape_PC1:shape_PC3)
shape_Rho = shape_ind %>% filter(subgenus == "Rhododendron") %>% select(shape_PC1:shape_PC3)

# size
size_Hym = size_ind %>% filter(subgenus == "Hymenanthes") %>% select(size_PC1, size_PC2)
size_Rho = size_ind %>% filter(subgenus == "Rhododendron") %>% select(size_PC1, size_PC2)

# nectar
nectar_Hym = nectar_ind %>% filter(subgenus == "Hymenanthes") %>% select(n_vol, n_sugar)
nectar_Rho = nectar_ind %>% filter(subgenus == "Rhododendron") %>% select(n_vol, n_sugar)

#MVNH_dissimilarity(tr_Hym, tr_Rho)

# dissimilarity results
dissim_trd    = calc_dissim(tr_Hym, tr_Rho)
dissim_shape  = calc_dissim(shape_Hym, shape_Rho)
dissim_size   = calc_dissim(size_Hym, size_Rho)
dissim_nectar = calc_dissim(nectar_Hym, nectar_Rho)

## Plot
dissim_trd_plot <- ggplot(dissim_trd, aes(x = Metric, y = total, fill = Metric)) +
  geom_bar(stat = "identity", color = "black", width = 0.5, alpha = 0.9, linewidth = 0.5) +
  scale_fill_manual(values = c("#D15354", "#5094D5")) +
  labs(x = NULL, y = "Trait dissimilarity") +
  theme_common +
  theme(legend.position = "none")

dissim_shape_plot <- dissim_trd_plot + dissim_shape
dissim_size_plot <- dissim_trd_plot + dissim_size
dissim_nectar_plot <- dissim_trd_plot + dissim_nectar

dissim_comb_4plot <- dissim_shape_plot | dissim_size_plot | dissim_nectar_plot | dissim_trd_plot
dissim_comb_4plot

# combine the PCA plot and dissimilarity plot to generate Figure 2
plot_trait_div <- pca_comb_4plot / dissim_comb_4plot + 
  plot_layout(heights = c(1, 1))

# save the plot
#ggsave("plot_output/Fig2_trait_comb.pdf", plot_trait_div, width = 22, height = 10, dpi = 300)
