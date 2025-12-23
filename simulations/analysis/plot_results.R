## This script plot the 
## results of simulation with 
## continuous data of different distributions
## The sampler assumes normal Theta and truncated normal 
## lambda, so these plots are really 
## about robustness to misspecification

## plot: 
## Theta MSE
## Lambda MSE
## Theta correlation
## Lambda correlation
## theta coverage?
## lambda coverage -> very bad


library(ggplot2)
library(dplyr)
library(purrr)

## Load and extract data

## Run with heterogeneous data
## including log-normal and power-law
#res <- readRDS("results/objects/experiment_2025-12-07.rds")

# run with heteogeneous data;
res <- readRDS("results/objects/experiment_2025-12-10.rds")

results <- res$results
control <- res$control
param_grid <- res$param_grid

## Flatten to a dataframe:
df <- purrr::map2_dfr(
  results,                  # Data containing model metrics
  seq_along(results),       # Indices to match with param_grid
  function(method_list, i) {
    
    # Get the corresponding parameters for this iteration
    param_df <- as.data.frame(param_grid[i, , drop = FALSE])
    param_df$run_id <- i  # Add run_id for reference
    
    # Loop over each model in the method_list (e.g., "irtm_wrapper", "oracle", "unconstrained")
    map_dfr(names(method_list), function(method) {
      # Extract the metrics for the current model
      metrics <- method_list[[method]]
      
      # Convert metrics to a dataframe
      metrics_df <- as.data.frame(metrics)
      
      # Add a column to identify the model (method)
      metrics_df$method <- method
      
      # Combine the parameters with the model's metrics
      bind_cols(param_df, metrics_df)
    })
  }
)


#### work on plotting:
print(colnames(df))

print(unique(df$dist_pattern)) 
#[1] "normal"          "skewed"          "heavy_t"         "mixture"        
#[5] "bounded"    "hetero_balanced"  "hetero_moderate" 

## Distributions:
homogeneous_dists <- c("normal", "bounded", "skewed","mixture")
                      #"log_normal", "power_law")
heterogeneous_dists <- c("hetero_balanced", "hetero_moderate")

## Set levels to go from left to right in 
## more deviation from normal (misspecification)

## don't need oracle b/c the IRTM synth uses M-matricies
## built from true lambda -> so basically the same
## if want to compare against Oracle
## needs to be mispecified M-matrix

models = c("irtm_wrapper", "unconstrained")

model_plotnames = c("IRTM",
                    "Unconstrained IRT")

cb_palette <- c(
  "IRTM" = "#CC79A7",
  "Unconstrained IRT" = "#E69F00"
)


results_df_clean <- df %>%
  filter(method %in% models) %>% # "method" to match df
  mutate(
    model = factor(
      method,
      levels = models,
      labels = model_plotnames
    ),
    dist_pattern = factor(dist_pattern),
    d = factor(d, levels = sort(unique(d))),
    K = factor(K, levels = sort(unique(K))),
    N = factor(N, levels = sort(unique(N)))
  )

## only homogenous distributions:
results_df_homodist <- results_df_clean %>%
  filter(dist_pattern %in% homogeneous_dists)

results_df_heterodist <- results_df_clean %>%
  filter(dist_pattern %in% heterogeneous_dists)

## Theta boxplot:

p_box_theta_mse1 <- ggplot(results_df_homodist,
                          aes(x = d,
                              y = theta_mse,
                              fill = model)) +
  geom_boxplot(alpha = 0.7,
               outlier.shape = 19,
               outlier.size = 1,
               linewidth = 0.4) +
  facet_grid(N~dist_pattern,
             scales = "fixed") +
  #ylim(0, 5) + #NOTE: bounded b/c high benchmark outliers
  scale_fill_manual(values = cb_palette,
                    name = "Model",
                    labels = model_plotnames) +
  labs(x = "Dimension (d)",
       y = expression(Theta~MSE),
       title = "Estimation Error Under Distributional Forms",
       subtitle = "IRT-M Continuous Extension",
       caption = "Lines at theta MSE = 1 and Theta MSE = 0.3") +
  theme_bw(base_size = 14) +
  geom_hline(yintercept = 1, #not great 
             linetype = "dashed",
             color = "lightgray", 
             size = 0.5) +
  geom_hline(yintercept = 0.3, ## recovering signal
             linetype = "dashed",
             color = "lightgray",
             size = 0.5) +
  theme_bw(base_size = 14) +
  theme(
    strip.background = element_rect(fill = "white",
                                    color = "black"),
    strip.text = element_text(face = "bold", size = 13),
    legend.position = "bottom",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 11),
    panel.grid.major = element_line(color = "grey90",
                                    linewidth = 0.2),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5,
                              face = "bold", size = 15)
  )

p_box_theta_mse1

ggsave(p_box_theta_mse1, 
       width = 9, height = 6,
       file="results/figures/consistentdistributions1211.png")

## Heterogeneous distributions:

p_box_theta_mse2 <- ggplot(results_df_heterodist,
                           aes(x = d,
                               y = theta_mse,
                               fill = model)) +
  geom_boxplot(alpha = 0.7,
               outlier.shape = 19,
               outlier.size = 1,
               linewidth = 0.4) +
  facet_grid(N~dist_pattern,
             scales = "fixed") +
  #ylim(0, 5) + #NOTE: bounded b/c high benchmark outliers
  scale_fill_manual(values = cb_palette,
                    name = "Model",
                    labels = model_plotnames) +
  labs(x = "Dimension (d)",
       y = expression(Theta~MSE),
       title = "Estimation Error Under Distributional Forms",
       subtitle = "IRT-M Continuous Extension",
       caption = "Lines at theta MSE = 1 and Theta MSE = 0.3") +
  theme_bw(base_size = 14) +
  geom_hline(yintercept = 1, #not great 
             linetype = "dashed",
             color = "lightgray", 
             size = 0.5) +
  geom_hline(yintercept = 0.3, ## recovering signal
             linetype = "dashed",
             color = "lightgray",
             size = 0.5) +
  theme_bw(base_size = 14) +
  theme(
    strip.background = element_rect(fill = "white",
                                    color = "black"),
    strip.text = element_text(face = "bold", size = 13),
    legend.position = "bottom",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 11),
    panel.grid.major = element_line(color = "grey90",
                                    linewidth = 0.2),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5,
                              face = "bold", size = 15)
  )

p_box_theta_mse2

ggsave(p_box_theta_mse2, 
       width = 9, height = 6,
       file="results/figures/hetero_distributions1211.png")

## Lambda MSE:

## Heterogeneous distributions:

p_box_lambda_mse2 <- ggplot(results_df_heterodist,
                           aes(x = d,
                               y = lambda_mse,
                               fill = model)) +
  geom_boxplot(alpha = 0.7,
               outlier.shape = 19,
               outlier.size = 1,
               linewidth = 0.4) +
  facet_grid(N~dist_pattern,
             scales = "fixed") +
  #ylim(0, 5) + #NOTE: bounded b/c high benchmark outliers
  scale_fill_manual(values = cb_palette,
                    name = "Model",
                    labels = model_plotnames) +
  labs(x = "Dimension (d)",
       y = expression(lambda~MSE),
       title = "Estimation Error Under Distributional Forms",
       subtitle = "IRT-M Continuous Extension",
       caption = "Lines at lambda MSE = 1 and lambda MSE = 0.3") +
  theme_bw(base_size = 14) +
  geom_hline(yintercept = 1, #not great 
             linetype = "dashed",
             color = "lightgray", 
             size = 0.5) +
  geom_hline(yintercept = 0.3, ## recovering signal
             linetype = "dashed",
             color = "lightgray",
             size = 0.5) +
  theme_bw(base_size = 14) +
  theme(
    strip.background = element_rect(fill = "white",
                                    color = "black"),
    strip.text = element_text(face = "bold", size = 13),
    legend.position = "bottom",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 11),
    panel.grid.major = element_line(color = "grey90",
                                    linewidth = 0.2),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5,
                              face = "bold", size = 15)
  )

p_box_lambda_mse2

ggsave(p_box_lambda_mse2, 
       width = 9, height = 6,
       file="results/figures/lambda_mse_hetero_distributions1211.png")



p_box_lambda_mse1 <- ggplot(results_df_homodist,
                           aes(x = d,
                               y = lambda_mse,
                               fill = model)) +
  geom_boxplot(alpha = 0.7,
               outlier.shape = 19,
               outlier.size = 1,
               linewidth = 0.4) +
  facet_grid(N~dist_pattern,
             scales = "fixed") +
  #ylim(0, 5) + #NOTE: bounded b/c high benchmark outliers
  scale_fill_manual(values = cb_palette,
                    name = "Model",
                    labels = model_plotnames) +
  labs(x = "Dimension (d)",
       y = expression(lambda~MSE),
       title = "Estimation Error Under Distributional Forms",
       subtitle = "IRT-M Continuous Extension",
       caption = "Lines at lambda MSE = 1 and lambda MSE = 0.3") +
  theme_bw(base_size = 14) +
  geom_hline(yintercept = 1, #not great 
             linetype = "dashed",
             color = "lightgray", 
             size = 0.5) +
  geom_hline(yintercept = 0.3, ## recovering signal
             linetype = "dashed",
             color = "lightgray",
             size = 0.5) +
  theme_bw(base_size = 14) +
  theme(
    strip.background = element_rect(fill = "white",
                                    color = "black"),
    strip.text = element_text(face = "bold", size = 13),
    legend.position = "bottom",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 11),
    panel.grid.major = element_line(color = "grey90",
                                    linewidth = 0.2),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5,
                              face = "bold", size = 15)
  )

p_box_lambda_mse1

ggsave(p_box_theta_mse1, 
       width = 9, height = 6,
       file="results/figures/lambda_mse_consistentdistributions1211.png")


## Lambda credible interval coverage:

lambda_coverage_box <- ggplot(results_df_clean,
                           aes(x = d,
                               y = lambda_coverage,
                               fill = model)) +
  geom_boxplot(alpha = 0.7,
               outlier.shape = 19,
               outlier.size = 1,
               linewidth = 0.4) +
  facet_grid(N~dist_pattern,
             scales = "fixed") +
  ylim(0,1) +
  scale_fill_manual(values = cb_palette,
                    name = "Model",
                    labels = model_plotnames) +
  labs(x = "Dimension (d)",
       y = expression(lambda~Coverage),
       title = "Lambda Coverage",
       subtitle = "IRT-M Continuous Extension")+
  theme_bw(base_size = 14) +
  geom_hline(yintercept = 1, #not great 
             linetype = "dashed",
             color = "lightgray", 
             size = 0.5) +
  geom_hline(yintercept = 0.3, ## recovering signal
             linetype = "dashed",
             color = "lightgray",
             size = 0.5) +
  theme_bw(base_size = 14) +
  theme(
    strip.background = element_rect(fill = "white",
                                    color = "black"),
    strip.text = element_text(face = "bold", size = 8), #wrap box titles
    legend.position = "bottom",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 11),
    panel.grid.major = element_line(color = "grey90",
                                    linewidth = 0.2),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5,
                              face = "bold", size = 15)
  )

lambda_coverage_box

ggsave(lambda_coverage_box, 
       width = 9, height = 6,
       file="results/figures/lambda_coverage_1211.png")


### Lambda correlations:
lambda_corr_box <- ggplot(results_df_clean,
                              aes(x = d,
                                  y = lambda_corr,
                                  fill = model)) +
  geom_boxplot(alpha = 0.7,
               outlier.shape = 19,
               outlier.size = 1,
               linewidth = 0.4) +
  facet_grid(N~dist_pattern,
             scales = "fixed") +
  scale_fill_manual(values = cb_palette,
                    name = "Model",
                    labels = model_plotnames) +
  labs(x = "Dimension (d)",
       y = expression(lambda~correlation),
       title = "Correlation True vs Estimated Lambda",
       subtitle = "IRT-M Continuous Extension")+
  theme_bw(base_size = 14) +
  geom_hline(yintercept = 0.75, 
             linetype = "dashed",
             color = "lightgray", 
             size = 0.5) +
  theme_bw(base_size = 14) +
  theme(
    strip.background = element_rect(fill = "white",
                                    color = "black"),
    strip.text = element_text(face = "bold", size = 8),
    legend.position = "bottom",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 11),
    panel.grid.major = element_line(color = "grey90",
                                    linewidth = 0.2),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5,
                              face = "bold", size = 15)
  )

lambda_corr_box

ggsave(lambda_corr_box, 
       width = 9, height = 6,
       file="results/figures/lambda_correlations_1211.png")

## Lambda MSE:

## lambda boxplot:

p_box_lambda_mse1 <- ggplot(results_df_homodist,
                           aes(x = d,
                               y = lambda_mse,
                               fill = model)) +
  geom_boxplot(alpha = 0.7,
               outlier.shape = 19,
               outlier.size = 1,
               linewidth = 0.4) +
  facet_grid(N~dist_pattern,
             scales = "fixed") +
  ylim(0, 5) + #NOTE: bounded b/c high benchmark outliers
  scale_fill_manual(values = cb_palette,
                    name = "Model",
                    labels = model_plotnames) +
  labs(x = "Dimension (d)",
       y = expression(lambda~MSE),
       title = "Estimation Error Under Distributional Forms",
       subtitle = "IRT-M Continuous Extension",
       caption = "Lines at lambda MSE = 1 and lambda MSE = 0.3") +
  theme_bw(base_size = 14) +
  geom_hline(yintercept = 1, #not great 
             linetype = "dashed",
             color = "lightgray", 
             size = 0.5) +
  geom_hline(yintercept = 0.3, ## recovering signal
             linetype = "dashed",
             color = "lightgray",
             size = 0.5) +
  theme_bw(base_size = 14) +
  theme(
    strip.background = element_rect(fill = "white",
                                    color = "black"),
    strip.text = element_text(face = "bold", size = 13),
    legend.position = "bottom",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 11),
    panel.grid.major = element_line(color = "grey90",
                                    linewidth = 0.2),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5,
                              face = "bold", size = 15)
  )

p_box_lambda_mse1

ggsave(p_box_lambda_mse1, 
       width = 9, height = 6,
       file="results/figures/consistentdistributions1211.png")

## Heterogeneous distributions:

p_box_lambda_mse2 <- ggplot(results_df_heterodist,
                           aes(x = d,
                               y = lambda_mse,
                               fill = model)) +
  geom_boxplot(alpha = 0.7,
               outlier.shape = 19,
               outlier.size = 1,
               linewidth = 0.4) +
  facet_grid(N~dist_pattern,
             scales = "fixed") +
  ylim(0, 5) + #NOTE: bounded b/c high benchmark outliers
  scale_fill_manual(values = cb_palette,
                    name = "Model",
                    labels = model_plotnames) +
  labs(x = "Dimension (d)",
       y = expression(lambda~MSE),
       title = "Estimation Error Under Distributional Forms",
       subtitle = "IRT-M Continuous Extension",
       caption = "Lines at lambda MSE = 1 and lambda MSE = 0.3") +
  theme_bw(base_size = 14) +
  geom_hline(yintercept = 1, #not great 
             linetype = "dashed",
             color = "lightgray", 
             size = 0.5) +
  geom_hline(yintercept = 0.3, ## recovering signal
             linetype = "dashed",
             color = "lightgray",
             size = 0.5) +
  theme_bw(base_size = 14) +
  theme(
    strip.background = element_rect(fill = "white",
                                    color = "black"),
    strip.text = element_text(face = "bold", size = 13),
    legend.position = "bottom",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 11),
    panel.grid.major = element_line(color = "grey90",
                                    linewidth = 0.2),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5,
                              face = "bold", size = 15)
  )

p_box_lambda_mse2

ggsave(p_box_lambda_mse2, 
       width = 9, height = 6,
       file="results/figures/hetero_distributions1211.png")

