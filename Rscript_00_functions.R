### R scripts for analyses in:
### Article: Multidimensional floral disparity in Rhododendron: Evolutionary constraints and environmental filtering in a generalized pollination system
### Authors: Qianni Shen, Ni He, Yilong Kang, Fei Wang, Jing-Yi Lu, Qin Li
### DOI:
### compiled by Qianni Shen & Qin Li 202606

# ------------------------------------------------------------------------
### FUNCTIONS and COMMON SETTINGS
# ------------------------------------------------------------------------

# function to extract niche dissimilarity via MVNH
calc_dissim <- function(x, y) {
  
  res = MVNH_dissimilarity(x, y)
  
  data.frame(Metric = c("Mahalanobis\ndistance", "Determinant\nratio"),
             total = c(res$Mahalanobis_distance["total"],
                       res$Determinant_ratio["total"]))
}

# Permutation function
perm_mrm_test <- function(response_dist = trait_dist, pred_list, target, nperm = 500, seed = 123){
  # species names list for permuation
  sp = rownames(as.matrix(response_dist))
  
  # fit a observed model
  dat_obs = pred_list
  response_name = "trait_dist"
  dat_obs[[response_name]] = response_dist
  
  form_obs = as.formula(paste(response_name, "~", paste(names(pred_list), collapse = " + ")))
  obs_fit = do.call(MRM, list(formula = form_obs, data = dat_obs, nperm = 0))
  beta_obs = obs_fit$coef[target, 1]
  
  # permutation
  beta_perm = numeric(nperm)
  
  for(i in seq_len(nperm)) {
    set.seed(seed + i)
    pred_perm = pred_list
    
    # randomize species order
    perm = sample(sp)
    
    # permute only target predictor and rebuild data list
    target_mat = as.matrix(pred_list[[target]])
    pred_perm[[target]] = as.dist(target_mat[perm, perm])
    dat_perm = pred_perm
    dat_perm[[response_name]] = response_dist
    
    # fit model and extract the coefficient for the target predictor
    fit_perm = do.call(MRM, list(formula = form_obs, data = dat_perm, nperm = 0))
    beta_perm[i] = fit_perm$coef[target, 1]
  }
  
  # SES and P-value
  mu_null = mean(beta_perm, na.rm = TRUE)
  sd_null = sd(beta_perm, na.rm = TRUE)
  SES = (beta_obs - mu_null) / sd_null
  P = (1 + min(sum(beta_obs > beta_perm), sum(beta_obs < beta_perm))) / (1 + nperm)
  
  # output
  out = data.frame(variable = target,
                   beta_obs = beta_obs,
                   null_mean = mu_null,
                   null_sd = sd_null,
                   SES = SES,
                   P = P)
  attr(out, "perm_dist") = beta_perm
  return(out)
}

# Generic PGLS function
run_pgls <- function(tr, data, response, predictors, alpha = 0.05){
  # prune tree if needed
  common_sp = intersect(tr$tip.label, data$species)
  tr_use = drop.tip(tr, setdiff(tr$tip.label, common_sp))
  
  # comparative data: combine phylogenies with dataset
  comp_dt = comparative.data(phy = tr_use, data = data, 
                             names.col = "species", 
                             vcv = TRUE, warn.dropped = FALSE)
  # fit model with a formula
  form = as.formula(paste(response, "~", paste(predictors, collapse = " + ")))
  pgls_fit <- tryCatch(
    pgls(form, data = comp_dt, lambda = "ML"),
    error = function(e) NULL
  )
  
  if (is.null(pgls_fit)) return(NULL)
  
  # summary for coefficients
  fit_summary = summary(pgls_fit)
  coefs = fit_summary$coefficients[-1, , drop = FALSE]
  df_resid = fit_summary$df[2]
  t_crit <- qt(1 - alpha / 2, df = df_resid)
  
  # output
  res = data.frame(response = response,
                   term = rownames(coefs),
                   estimate = coefs[, "Estimate"],
                   std.error = coefs[, "Std. Error"],
                   t.value = coefs[, "t value"],
                   p.value = coefs[, "Pr(>|t|)"],
                   ci_lower = coefs[, "Estimate"] - t_crit * coefs[, "Std. Error"],
                   ci_upper = coefs[, "Estimate"] + t_crit * coefs[, "Std. Error"],
                   r_squred = fit_summary$r.squared,
                   r_squred_adj = fit_summary$adj.r.squared,
                   lambda = pgls_fit$param["lambda"],
                   p_value = pf(fit_summary$fstatistic["value"],
                                fit_summary$fstatistic["numdf"],
                                fit_summary$fstatistic["dendf"],
                                lower.tail = FALSE))
  
  rownames(res) <- NULL
  return(res)
}


# Plotting parameters
theme_common <- theme_classic(base_size = 12) +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
        panel.grid = element_blank(),
        axis.text = element_text(size = 12, color = "black"),
        axis.title = element_text(size = 14),
        axis.ticks.length = unit(0.25, "cm"),
        #legend.position = "right",
        legend.position = "none",
        legend.direction = "vertical",
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        #legend.text = element_text(size = 14, face = "italic"),
        legend.key.size = unit(0.9, "cm"),
        legend.key.width = unit(1.1, "cm"),
        legend.background = element_blank(),
        strip.background = element_blank(),
        strip.text = element_text(size = 16),
        plot.margin = margin(10, 10, 10, 10),
        plot.title = element_text(size = 18, hjust = 0)
  )

colour_subgenus <- c("Rhododendron" = "#E7B800",
                     "Hymenanthes"  = "#00AFBB",
                     "Pentanthera"  = "#FC4E07",
                     "Tsutsusi"     = "#b20000")


