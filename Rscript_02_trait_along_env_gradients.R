### R scripts for analyses in:
### Article: Multidimensional floral disparity in Rhododendron: Evolutionary constraints and environmental filtering in a generalized pollination system
### Authors: Qianni Shen, Ni He, Yilong Kang, Fei Wang, Jing-Yi Lu, Qin Li
### DOI:
### compiled by Qianni Shen & Qin Li 202606

# ------------------------------------------------------------------------
### examine trait divergence pattern along environmental gradietns
# 1. interspecific trait divergence ~ distance in environments and along phylogeny
# 2. effects of climatic and elevation gradients on trait disparity for floral PC1-3 separately
# 3. elevational trends in community-weighted means (CWM) of floral traits
# 4. elevational variation in community-level floral functional dispersion (FDis) and phylogenetic diversity (PD)
# ------------------------------------------------------------------------

source("./Rscript_00_functions.R")

# ------------------------------------------------------------------------
# 0. Build trees by UPGMA method 
# ------------------------------------------------------------------------
# with shuffling the species order index of distance matrix
# library(ape)
# library(phangorn)
# 
# # (1) load distance matrix
# PD_dist_m = read.csv(
#   "data/taxonomic_distance_matrix.csv",
#   row.names = 1,
#   check.names = FALSE
# )
# PD_dist_m = as.matrix(PD_dist_m)
# 
# # (2) Define random trees (by shuffle species order index)
# n_trees = 550
# random_trees = list()
# 
# for(i in 1:n_trees) {
#   n_species = nrow(PD_dist_m)
#   set.seed(123+i)
#   shuffled_idx = sample(1:n_species)  # Shuffle the indices
#   shuffled_matrix = PD_dist_m[shuffled_idx, shuffled_idx]
#   temp_tre = upgma(shuffled_matrix) # Build the tree
#   temp_tre = ladderize(temp_tre)
#   temp_tre$edge.length[temp_tre$edge.length == 0] = 0.01 # resolve polytomies
#   random_trees[[i]] = temp_tre
# }
# 
# # (3) Convert to multiPhylo object
# class(random_trees) = "multiPhylo"
# 
# # (4) Extract only the Unique Topologies
# unique_trees = unique(random_trees)
# 
# if (length(unique_trees) > 500){
#     set.seed(123)  # for reproduciability
#     sel_idx = sample(seq_along(unique_trees), 500)
#     unique_trees_500 = unique_trees[sel_idx]
#   }else{
#     unique_trees_500 = unique_trees
# }
# 
# class(unique_trees_500) = "multiPhylo"

# saveRDS(unique_trees_500, file="data/unique_random_trall_trees.rds")

# ------------------------------------------------------------------------
# 1. MRM distance matrix analysis for interspefic variation
# ------------------------------------------------------------------------
library(tidyverse)
library(broom)
library(vegan)
library(ecodist)

trait_PC = read_csv("data/trait_PC_scores.csv")
env_dt = read_csv("data/gongga_sp_climate_pc_elev.csv")

# the common species assigned: in WCSBG with 1, and in Gongga with 2
trait_gongga = env_dt %>% left_join(trait_PC)
trait_gongga$species = gsub("2", "", trait_gongga$species)

trait_dist = trait_gongga %>% select(species, PC1:PC3) %>% 
  column_to_rownames("species") %>% dist(method = "euclidean")

clim_dist = trait_gongga %>% select(species, clim_PC1:clim_PC3) %>% 
  column_to_rownames("species") %>% dist(method = "euclidean")

elev_dist = trait_gongga %>% select(species, elev) %>% 
  mutate(elev = scale(elev)) %>%
  column_to_rownames("species") %>% dist(method = "euclidean")

phylo_dist = PD_dist_m
phylo_dist = phylo_dist[trait_gongga$species, trait_gongga$species]
phylo_dist = as.dist(phylo_dist)

## Permutation test for MRM coefficients

pred_list <- list(
  phylo_dist = phylo_dist,
  clim_dist  = clim_dist,
  elev_dist  = elev_dist
)

# Run permutation tests for three predictors
res_phylo = perm_mrm_test(response_dist = trait_dist, pred_list = pred_list,
                          target = "phylo_dist",nperm = 999)

res_clim = perm_mrm_test(response_dist = trait_dist, pred_list = pred_list,
                         target = "clim_dist", nperm = 999)

res_elev = perm_mrm_test(response_dist = trait_dist, pred_list = pred_list,
                         target = "elev_dist", nperm = 999)

#save(res_phylo, res_clim, res_elev, file = "results/mrm_permutation_results.rds")

# combined results
mrm_res = bind_rows(res_phylo, res_clim, res_elev)
mrm_res$variable = factor(mrm_res$variable, levels = c("clim_dist", "elev_dist","phylo_dist"),
                       labels = c("Climatic distance", "Elevational distance","Phylogenetic distance"))

mrm_res[,2:6] = round(mrm_res[,2:6], 3)
write_csv(mrm_res, "results/mrm_permutation_summary.csv")

## Permutation distributions
mrm_perm_long <- bind_rows(
  data.frame(variable = "Phylogenetic distance", coef = attr(res_phylo, "perm_dist")),
  data.frame(variable = "Climatic distance", coef = attr(res_clim, "perm_dist")),
  data.frame(variable = "Elevational distance", coef = attr(res_elev, "perm_dist")))

mrm_perm_95ci = mrm_perm_long %>%
  group_by(variable) %>%
  summarise(ci_lower = quantile(coef, 0.025, na.rm = TRUE),
            ci_upper = quantile(coef, 0.975, na.rm = TRUE))

## Plot
mrm_perm_plot <- ggplot(mrm_perm_long, aes(x = variable, y = coef)) +
  geom_violin(adjust = 2, scale = "width",fill = NA, color = "grey10", 
              #linewidth = 1.2
              width = 0.6) +
  geom_errorbar(data = mrm_perm_95ci, 
                 aes(x = variable, ymin = ci_lower, ymax = ci_upper),
                inherit.aes = FALSE, width = 0, linewidth = 1.2) +
  geom_boxplot(width = 0.15, outlier.shape = NA, 
               #linewidth = 1,
               fill = "grey80", color = "grey30") +
  geom_point(data = mrm_res, aes(x = variable, y = beta_obs),
             size = 2.5, shape = 21, stroke = 0.8,
             fill = "darkred", color = "black") +
  labs(x = NULL, y = "Regression coefficient") +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(color = "gray10", fill = NA, linewidth = 0.8),
        axis.title = element_text(size = 12),
        axis.text = element_text(size = 12,color = "gray10"))

#mrm_perm_plot
ggsave("plot_output/Fig3_mrm_plot.png", mrm_perm_plot, width = 8, height = 6, dpi = 300)


# ------------------------------------------------------------------------
# 2. PGLS analysis for separate PC axis
# ------------------------------------------------------------------------
library(purrr)
library(tidyverse)
library(caper)
library(ape)
library(phytools)
library(phylolm)

## Phylogenetic trees
#unique_trees_500 = readRDS("data/unique_random_all_trees.rds")

pgls_df = as.data.frame(trait_gongga) %>% 
  mutate(elev_scaled = as.numeric(scale(elev))) %>% 
  rename(floral_PC1 = PC1, floral_PC2 = PC2, floral_PC3 = PC3)

# Run PGLS for climate predictors
responses = c("floral_PC1", "floral_PC2", "floral_PC3")
clim_predictors = c("clim_PC1", "clim_PC2", "clim_PC3")

pgls_clim = map_df(responses, function(resp){ 
  map_df(unique_trees_500, function(tr){
    run_pgls(tr = tr, data = pgls_df, 
             response = resp, predictors = clim_predictors)
  },
  .id = "tree_id")
})

# Run PGLS for elevation predictor
pgls_elev = map_df(responses, function(resp){ 
  map_df(unique_trees_500, function(tr){
    run_pgls(tr = tr, data = pgls_df, 
             response = resp, predictors = "elev_scaled")
  },
  .id = "tree_id")
})

plgs_re_df = rbind(pgls_clim, pgls_elev) %>% 
  mutate(predictor_type = ifelse(grepl("clim_PC", term), "Climate", "Elevation"))

#write_csv(plgs_re_df, "results/pgls_results_all_trees.csv")

plgs_coef_df = plgs_re_df %>%
  group_by(predictor_type, response, term) %>%
  summarise(est_med = mean(estimate, na.rm = TRUE),
            ci_lower_med = median(ci_lower, na.rm = TRUE),
            ci_upper_med = median(ci_upper, na.rm = TRUE),
            r_squred_med = median(r_squred, na.rm = TRUE),
            r_squred_adj = median(r_squred_adj, na.rm = TRUE),
            .groups = "drop") %>% 
  mutate(sig = ifelse(ci_lower_med > 0 | ci_upper_med < 0, 
                      "sig", "non_sig"))

# Plot
plgs_coef_df$response <- factor(plgs_coef_df$response,
                                levels = c("floral_PC1", "floral_PC2", "floral_PC3"),
                                labels = c("floral PC1", "floral PC2", "floral PC3"))

plgs_coef_df$term <- factor(plgs_coef_df$term,
                            levels = c("clim_PC1","clim_PC2","clim_PC3","elev_scaled"),
                            labels = c("Climatic PC1","Climatic PC2","Climatic PC3","Elevation"))


plgs_coef_plot <- ggplot(plgs_coef_df, 
                         aes(x = term, y = est_med, 
                             shape = response, group = response)) +
  geom_hline( yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(ymin = ci_lower_med,
                    ymax = ci_upper_med,
                    color = sig), 
                position = position_dodge(width = 0.6),
                width = 0.0, linewidth = 0.8) +
  geom_point(aes(color = sig), size = 3,
             position = position_dodge(width = 0.6)) +
  scale_color_manual(values = c("grey70","grey20"), guide = "none") +
  scale_shape_manual(values = c(15, 16, 17),) +
  labs(x = NULL, y = "Regression coefficient", 
       shape = "Floral axis") +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(color = "gray10", fill = NA, linewidth = 0.8),
        legend.text = element_text(size = 12),
        axis.title = element_text(size = 12),
        axis.text = element_text(size = 11,color = "gray10"))

#plgs_coef_plot
ggsave("plot_output/Fig4_plgs_coef.png", plgs_coef_plot, width = 8, height = 5, dpi = 300)

plgs_coef_df_2csv = plgs_coef_df
plgs_coef_df_2csv[, 4:8] = round(plgs_coef_df_2csv[, 4:8], 3)
#write_csv(plgs_coef_df_2csv, "results/pgls_coef_median_results.csv")


# ------------------------------------------------------------------------
# 3. elevational trends in floral traits CWMs
# ------------------------------------------------------------------------

library(FD)
library(picante)
library(tidyverse)
library(broom)
library(purrr)

comm_dt = read_csv("data/community_elev_trait_dt.csv")

trait_mat = comm_dt %>% select(species, PC1:PC3) %>% 
  unique() %>% column_to_rownames("species") %>% 
  as.matrix()
  
comm_mat = comm_dt %>% select(species, plot_id, abundance) %>% 
  pivot_wider(names_from = species, values_from = abundance, values_fill = 0) %>%
  column_to_rownames("plot_id") %>% as.matrix()

# CWM calculation
cwm_mat = functcomp(x = trait_mat, a = comm_mat, CWM.type = "all")

cwm_df = as.data.frame(cwm_mat) %>% rownames_to_column("plot_id") %>%
  left_join(comm_dt %>% select(plot_id, elev) %>% unique(), by = "plot_id") %>% 
  mutate(elev_scaled = as.numeric(scale(elev)))

## Linear models
lm_pc1 = lm(PC1 ~ elev_scaled, data = cwm_df)
lm_pc2 = lm(PC2 ~ elev_scaled, data = cwm_df)
lm_pc3 = lm(PC3 ~ elev_scaled, data = cwm_df)

lm_list = list(PC1 = lm_pc1, PC2 = lm_pc2, PC3 = lm_pc3)

coef_summary_elev <- map_df(lm_list, function(mod){
  tidy(mod, conf.int = TRUE) %>%
    filter(term == "elev_scaled")
},
.id = "PC") %>% 
  left_join( map_df(lm_list, ~ glance(.x) %>% select(r.squared),
                    .id = "PC"), by = "PC")

#coef_summary_elev
coef_summary_elev2 = coef_summary_elev
coef_summary_elev2[, 3:9] = round(coef_summary_elev2[, 3:9], 3)
write_csv(coef_summary_elev2, "results/cwm_lm_coef_summary.csv")


cwm_ldf = cwm_df %>% pivot_longer(cols = starts_with("PC"), 
                             names_to = "floral_PC", values_to = "CWM") %>%
  mutate(floral_PC = factor(floral_PC, levels = c("PC1", "PC2", "PC3"),
                            labels = c("(a) Floral PC1", "(b) Floral PC2", "(c) Floral PC3")))

cwm_plot <- ggplot(cwm_ldf, aes(x = elev, y = CWM)) +
  facet_wrap(~ floral_PC, nrow = 1, scale = "free_y") +
  geom_smooth(data = cwm_ldf %>% filter(floral_PC != "(a) Floral PC1"), 
              aes(x = elev, y = CWM),
              method = "lm", se = TRUE, color = "darkred",
              fill = "grey70", linewidth = 1, alpha = 0.3) +
  geom_smooth(data = cwm_ldf %>% filter(floral_PC == "(a) Floral PC1"), 
              aes(x = elev, y = CWM),
              method = "lm", se = F, color = "grey30",
              linetype = "dashed", linewidth = 0.8, alpha = 0.3) +
  geom_point(size = 2, color = "grey10") +
  scale_x_continuous(breaks = seq(2000, 4000, 500),
                     limits = c(2000, 4000)) +
  labs(x = "Elevation (m)", y = "CWM") +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(color = "gray10", fill = NA, linewidth = 0.8),
        strip.text = element_text(size = 12, hjust = 0.0),
        strip.background = element_blank(),
        axis.title = element_text(size = 12),
        axis.text = element_text(size = 11,color = "gray10"))

#cwm_plot
ggsave("plot_output/Fig5_cwm_elev.png", cwm_plot, width = 12, height = 4, dpi = 300)


# ------------------------------------------------------------------------
# 4. floral functional dispersion (FDis) and phylogenetic diversity (PD)
# ------------------------------------------------------------------------

# Functional dispersion (FDis)
fd_res = dbFD(x = trait_mat, a = comm_mat, stand.x = FALSE, w.abun  = TRUE)

fdis_df = tibble(plot_id = names(fd_res$FDis),
                 FDis = as.numeric(fd_res$FDis)) %>%
  left_join(comm_dt %>% select(plot_id, elev) %>% unique(), by = "plot_id")

# Linear model
lm_fdis = lm(FDis ~ elev,data = fdis_df)
summary(lm_fdis)

## Faith's phylogenetic diversity (PD)
unique_tree = readRDS("data/unique_random_all_trees.rds")

## Species shared by community and phylogeny
tree_1 = unique_tree[[1]]
tree_1$tip.label = gsub("2","",tree_1$tip.label)
common_spp = Reduce(intersect, list(colnames(comm_use), tree_1$tip.label))
comm_sub = comm_mat[, common_spp]

# Calculate PD across trees to obtain the median
pd_mat = matrix(NA, nrow = nrow(comm_sub), ncol = length(unique_tree))
rownames(pd_mat) = rownames(comm_sub)
colnames(pd_mat) = paste0("tree",seq_along(unique_tree))

for(i in seq_along(unique_tree)) {
  tree_i = unique_tree[[i]]
  tree_i$tip.label = gsub("2","",tree_i$tip.label)
  pd_res = pd(samp = comm_sub, tree = unique_tree[[i]], include.root = TRUE)
  pd_mat[, i] = pd_res$PD
}

# Summarise across trees
pd_df = data.frame(plot_id = rownames(comm_sub),
                   PD_med = apply(pd_mat, 1, median)
                   #PD_q25 = apply(pd_mat,1,quantile,probs = 0.25,na.rm = TRUE),
                   #PD_q75 = apply(pd_mat,1,quantile,probs = 0.75,na.rm = TRUE)
                   ) %>%
  left_join(comm_dt %>% select(plot_id, elev) %>% unique(), by = "plot_id")

#fdis_pd_df = fdis_df %>% left_join(pd_df)
#write_csv(fdis_pd_df, "results/community_fdis_pd_df.csv")

# Linear models
lm_pd_quad <- lm(PD_med ~ elev + I(elev^2), data = pd_df)
summary(lm_pd_quad)

# extract coef
fd_pd_coef = map_df(list(lm_fdis, lm_pd_quad), function(mod){
  tidy(mod, conf.int = TRUE) %>%
    filter(term == "elev")
}) %>% 
  mutate(Diversit = c("FD", "PD")) %>%  
  left_join(map_df(list(lm_fdis, lm_pd_quad), ~ glance(.x) %>% 
                     select(r.squared)) %>% 
              mutate(Diversit = c("FD", "PD")))
fd_pd_coef[, c(2:7,9)] = round(fd_pd_coef[, c(2:7,9)], 4)
write_csv(fd_pd_coef, "results/fd_pd_coef_summary.csv")


# PLOT
# FDis plot
fdis_plot <- ggplot(fdis_df, aes(x = elev, y = FDis)) +
  geom_point(size = 2, color = "grey10") +
  geom_smooth(method = "lm", se = TRUE, linewidth = 1,
              color = "darkred", fill = "grey70", alpha = 0.3) +
  labs(x = "Elevation (m)",
       y = "FDis") +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(color = "gray10", fill = NA, linewidth = 0.8),
        axis.title = element_text(size = 12),
        axis.text = element_text(size = 11,color = "gray10"))

fdis_plot

# PD plot
pd_plot <- ggplot(pd_df, aes(x = elev, y = PD_med)) +
  geom_point(size = 2, color = "grey10") +
  geom_smooth(method = "lm", formula = y ~ x + I(x^2), se = TRUE, linewidth = 1,
              color = "darkred", fill = "grey70", alpha = 0.3) +
  labs(x = "Elevation (m)",
       y = "PD") +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(color = "gray10", fill = NA, linewidth = 0.8),
        axis.title = element_text(size = 12),
        axis.text = element_text(size = 11,color = "gray10"))

pd_plot

library(patchwork)
comm_elev_plot = (fdis_plot + ggtitle("(a)")) | (pd_plot + ggtitle("(b)"))
ggsave("plot_output/Fig6_fd_pd_elev.png", comm_elev_plot, width = 8, height = 4, dpi = 300)

