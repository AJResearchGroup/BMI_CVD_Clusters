library(tidyverse)
library(readxl)
library(ggplot2)
library(cowplot)
library(patchwork)
library(openxlsx)
library(svglite)
library(ggforce)


results <- read_excel("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/FDR_for_all_molecular_traits_CAD_redone.xlsx", sheet = 1)
colnames(results)

sig_results <- results %>%
  filter(IVW_FDR_step2 < 0.05)

sig_results <- sig_results %>%
  filter(trait_type != "metabolite")

# Load data
# Panel A - BMI -> biomarkers; Panel B - biomarkers -> CAD
panel_a_raw <- sig_results %>%
  select(trait, trait_type, IVW_b_C1, IVW_b_C2, IVW_b_null, IVW_se_C1, IVW_se_C2, IVW_se_null, IVW_FDR_C1, IVW_FDR_C2, IVW_FDR_null)

panel_b_raw <- sig_results %>%
  select(trait, trait_type, IVW_b_step2, IVW_se_step2, IVW_FDR_step2)

# Column name mapping
panel_a <- panel_a_raw %>%
  mutate(
    CI_lower_C1 = IVW_b_C1 - 1.96 * IVW_se_C1,
    CI_upper_C1 = IVW_b_C1 + 1.96 * IVW_se_C1,
    CI_lower_C2 = IVW_b_C2 - 1.96 * IVW_se_C2,
    CI_upper_C2 = IVW_b_C2 + 1.96 * IVW_se_C2,
    CI_lower_null = IVW_b_null - 1.96 * IVW_se_null,
    CI_upper_null = IVW_b_null + 1.96 * IVW_se_null
  )

panel_b <- panel_b_raw %>%
  mutate(
    CI_lower = IVW_b_step2 - 1.96 * IVW_se_step2,
    CI_upper = IVW_b_step2 + 1.96 * IVW_se_step2
  )

# Moving columns into 1 row per cluster in panel_a
panel_a_long <- panel_a %>%
  pivot_longer(
    cols = matches("_(c1|c2|null)$", ignore.case = TRUE),
    names_to = c(".value", "cluster"),
    names_pattern = "^(.*)_([Cc][12]|null)$"
  ) %>%
  mutate(cluster = recode(tolower(cluster), c1 = "1", c2 = "2"))

# Checking if the panel names align correctly
# Now check if panel_a and panel_b align correctly
unique_panel_a <- unique(panel_a_long$trait)
unique_panel_b <- unique(panel_b$trait)

# Check which ones from panel_b don't appear in panel_a
setdiff(unique_panel_b, unique_panel_a)

# Set metabolite order by beta in panel B (ascending = smallest beta at bottom)
metabolite_order <- panel_b %>%
  arrange(IVW_b_step2) %>%
  pull(trait)

panel_a_long <- panel_a_long %>%
  mutate(trait = factor(trait, levels = metabolite_order))

panel_b <- panel_b %>%
  mutate(trait = factor(trait, levels = metabolite_order))

# Cluster colours
cluster_colours <- c(
  "1" = "#E69F00",   # orange
  "2" = "#CC79A7",    # pink/purple 
  "null" = "#56B4E9",   # sky blue
  "junk" = "#009E73"   # green
)

# Panel A
# Filter to common significant biomarkers
# Get unique metabolites in their factor order
metabolite_levels <- levels(panel_a_long$trait)

# Create a lookup: metabolite name -> bg_color
stripe_lookup <- tibble(
  trait = factor(metabolite_levels, levels = metabolite_levels),
  row_id          = seq_along(metabolite_levels),
  bg_color        = ifelse(seq_along(metabolite_levels) %% 2 == 0, "grey95", "white")
)

# Join onto both plot dataframes
panel_a_long <- panel_a_long %>% select(-any_of(c("row_id", "bg_color"))) %>% left_join(stripe_lookup, by = "trait")
panel_b <- panel_b %>% select(-any_of(c("row_id", "bg_color"))) %>% left_join(stripe_lookup, by = "trait")

# Stripe data for geom_rect (one row per metabolite)
stripe_data_a <- stripe_lookup
stripe_data_b <- stripe_lookup

plot_a <- ggplot(panel_a_long, aes(x = IVW_b, y = trait, colour = cluster)) +
  geom_rect(
    data = stripe_lookup,
    aes(
      ymin = row_id - 0.5,
      ymax = row_id + 0.5,
      fill = bg_color
    ),
    xmin = -Inf, xmax = Inf,
    inherit.aes = FALSE
  ) +
  scale_fill_identity() +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper),
                 height = 0.25, linewidth = 0.5,
                 position = position_dodge(width = 0.5)) +
  geom_point(size = 2,
             position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = cluster_colours) +
  labs(
    x     = "IVW MR beta estimate BMI to biomarkers with CAD clusters",
    y     = NULL,
    title = "a)"
  ) +
  theme_minimal() +
  theme(
    panel.grid.major.y = element_blank(),
    panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.4),
    plot.background    = element_rect(fill = "white", color = NA),
    panel.background   = element_rect(fill = "white", color = NA),
    legend.position    = "none",
    plot.title         = element_text(face = "bold", size = 11)
  )
plot_a

# Panel B
plot_b <- ggplot(panel_b, aes(x = IVW_b_step2, y = trait)) +
  geom_rect(
    data = stripe_lookup,
    aes(
      ymin = row_id - 0.5,
      ymax = row_id + 0.5,
      fill = bg_color
    ),
    xmin = -Inf, xmax = Inf,
    inherit.aes = FALSE
  ) +
  scale_fill_identity() +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper),
                 height = 0.25, linewidth = 0.5,
                 colour = "grey50") +
  geom_point(size = 2, colour = "grey30") +
  labs(
    x     = "IVW MR beta estimate biomarker to CAD",
    y     = NULL,
    title = "b)"
  ) +
  theme_minimal() +
  theme(
    panel.grid.major.y = element_blank(),
    panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.4),
    plot.background    = element_rect(fill = "white", color = NA),
    panel.background   = element_rect(fill = "white", color = NA),
    axis.text.y        = element_blank(),
    plot.title         = element_text(face = "bold", size = 11)
  )

plot_b

# Shared legend
# Extract legend from plot_a (temporarily turn legend on)
plot_a_with_legend <- plot_a +
  theme(
    legend.position  = "bottom",
    legend.direction = "horizontal",
    legend.title     = element_text(size = 9, face = "bold"),
    legend.text      = element_text(size = 9)
  )

shared_legend <- get_legend(plot_a_with_legend)

# Combine panels
combined <- plot_a + plot_b +
  plot_layout(ncol = 2, widths = c(1.3, 1))

final_figure_cad <- combined + 
  plot_annotation(theme = theme(plot.background = element_rect(fill = "white", color = NA))) &
  theme(
    legend.position  = "bottom",
    legend.direction = "horizontal",
    legend.title     = element_text(size = 12, face = "bold"), 
    legend.text      = element_text(size = 11)                  
  )


# Add legend below using guide_area()
plot_a_legend <- plot_a + 
  theme(
    legend.position  = "bottom",
    legend.direction = "horizontal",
    legend.title     = element_text(size = 13, face = "bold"),
    legend.text      = element_text(size = 13)
  ) +
  scale_fill_identity(guide = "none") +
  scale_colour_manual(
    values = cluster_colours,
    name   = "Cluster"
  )


final_figure_cad <- (plot_a_legend | plot_b) + 
  plot_layout(ncol = 2, widths = c(1.3, 1), guides = "collect") &
  theme(
    legend.position  = "bottom",
    legend.direction = "horizontal",
    legend.title     = element_text(size = 13, face = "bold"),
    legend.text      = element_text(size = 13),
    plot.margin      = margin(5, 10, 5, 5, "mm")  
  )

final_figure_cad


# Save the figures 
ggsave(
  "~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/forest_plot_CAD.pdf",
  plot   = final_figure_cad,
  width  = 28,
  height = 16,
  units  = "cm"
)

ggsave(
  "~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/forest_plot_CAD.png",
  plot   = final_figure_cad,
  width  = 28,
  height = 16,
  units  = "cm",
  dpi    = 300
)

ggsave(
  "~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/forest_plot_CAD.svg",
  plot   = final_figure_cad,
  width  = 28,
  height = 16,
  units  = "cm"
)

##################
# Categories of molecular traits

# Stripe lookup
# Stripe lookup: one row per trait, row_id restarts within each trait_type
stripe_lookup <- panel_b %>%
  distinct(trait, trait_type) %>%
  mutate(trait = factor(trait, levels = metabolite_order)) %>%
  arrange(trait_type, trait) %>%
  group_by(trait_type) %>%
  mutate(
    row_id   = row_number(),
    bg_color = ifelse(row_id %% 2 == 0, "grey95", "white")
  ) %>%
  ungroup()

# Join by both trait and trait_type
panel_a_long <- panel_a_long %>%
  select(-any_of(c("row_id", "bg_color"))) %>%
  left_join(stripe_lookup, by = c("trait", "trait_type"))

panel_b <- panel_b %>%
  select(-any_of(c("row_id", "bg_color"))) %>%
  left_join(stripe_lookup, by = c("trait", "trait_type"))

facet_by_type <- facet_col(
  vars(trait_type),
  scales = "free_y",
  space  = "free",     # box height proportional to number of traits
  labeller = labeller(trait_type = c(biomarker = "Biomarkers", protein = "Proteins", metabolite = "Metabolites"))
)

box_theme <- theme(
  panel.grid.major.y = element_blank(),
  panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.4),
  panel.spacing.y    = unit(4, "mm"),
  plot.background    = element_rect(fill = "white", color = NA),
  panel.background   = element_rect(fill = "white", color = NA),
  strip.background   = element_blank(),
  strip.text         = element_text(face = "bold", size = 10, hjust = 0),  # left-aligned title
  plot.title         = element_text(face = "bold", size = 11)
)


plot_a <- ggplot(panel_a_long, aes(x = IVW_b, y = trait, colour = cluster)) +
  geom_rect(
    data = stripe_lookup,
    aes(
      ymin = row_id - 0.5,
      ymax = row_id + 0.5,
      fill = bg_color
    ),
    xmin = -Inf, xmax = Inf,
    inherit.aes = FALSE
  ) +
  scale_fill_identity() +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper),
                 height = 0.25, linewidth = 0.5,
                 position = position_dodge(width = 0.5)) +
  geom_point(size = 2,
             position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = cluster_colours) +
  labs(
    x     = "IVW MR beta estimate BMI to biomarkers with CAD clusters",
    y     = NULL,
    title = "a)"
  ) +
  theme_minimal() +
  theme(
    panel.grid.major.y = element_blank(),
    panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.4),
    plot.background    = element_rect(fill = "white", color = NA),
    panel.background   = element_rect(fill = "white", color = NA),
    legend.position    = "none",
    plot.title         = element_text(face = "bold", size = 11)
  ) +
    facet_by_type +
  labs(x = "IVW MR beta estimate BMI to biomarkers with CAD clusters",
       y = NULL, title = "a)") +
  theme_minimal() +
  box_theme

plot_a

# Panel B
plot_b <- ggplot(panel_b, aes(x = IVW_b_step2, y = trait)) +
  geom_rect(
    data = stripe_lookup,
    aes(
      ymin = row_id - 0.5,
      ymax = row_id + 0.5,
      fill = bg_color
    ),
    xmin = -Inf, xmax = Inf,
    inherit.aes = FALSE
  ) +
  scale_fill_identity() +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper),
                 height = 0.25, linewidth = 0.5,
                 colour = "grey50") +
  geom_point(size = 2, colour = "grey30") +
  labs(
    x     = "IVW MR beta estimate biomarker to CAD",
    y     = NULL,
    title = "b)"
  ) +
  theme_minimal() +
  theme(
    panel.grid.major.y = element_blank(),
    panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.4),
    plot.background    = element_rect(fill = "white", color = NA),
    panel.background   = element_rect(fill = "white", color = NA),
    axis.text.y        = element_blank(),
    plot.title         = element_text(face = "bold", size = 11)
  ) +
  facet_by_type +
  labs(x = "IVW MR beta estimate biomarker to CAD", y = NULL, title = "b)") +
  theme_minimal() +
  box_theme +
  theme(axis.text.y = element_blank(), legend.position = "none")

plot_b


# Shared legend
# Extract legend from plot_a (temporarily turn legend on)
plot_a_with_legend <- plot_a +
  theme(
    legend.position  = "bottom",
    legend.direction = "horizontal",
    legend.title     = element_text(size = 9, face = "bold"),
    legend.text      = element_text(size = 9)
  )

shared_legend <- get_legend(plot_a_with_legend)

# Combine panels
combined <- plot_a + plot_b +
  plot_layout(ncol = 2, widths = c(1.3, 1))

final_figure_cad <- combined + 
  plot_annotation(theme = theme(plot.background = element_rect(fill = "white", color = NA))) &
  theme(
    legend.position  = "bottom",
    legend.direction = "horizontal",
    legend.title     = element_text(size = 12, face = "bold"), 
    legend.text      = element_text(size = 11)                  
  )


# Add legend below using guide_area()
plot_a_legend <- plot_a + 
  theme(
    legend.position  = "bottom",
    legend.direction = "horizontal",
    legend.title     = element_text(size = 13, face = "bold"),
    legend.text      = element_text(size = 13)
  ) +
  scale_fill_identity(guide = "none") +
  scale_colour_manual(
    values = cluster_colours,
    name   = "Cluster"
  )


final_figure_cad <- (plot_a_legend | plot_b) + 
  plot_layout(ncol = 2, widths = c(1.3, 1), guides = "collect") &
  theme(
    legend.position  = "bottom",
    legend.direction = "horizontal",
    legend.title     = element_text(size = 13, face = "bold"),
    legend.text      = element_text(size = 13),
    plot.margin      = margin(5, 10, 5, 5, "mm")  
  )

final_figure_cad


# Save the figures 
ggsave(
  "~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/forest_plot_CAD_categories.pdf",
  plot   = final_figure_cad,
  width  = 28,
  height = 16,
  units  = "cm"
)

ggsave(
  "~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/forest_plot_CAD_categories.png",
  plot   = final_figure_cad,
  width  = 28,
  height = 16,
  units  = "cm",
  dpi    = 300
)

ggsave(
  "~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/forest_plot_CAD_categories.svg",
  plot   = final_figure_cad,
  width  = 28,
  height = 16,
  units  = "cm"
)

##########
# Plot for representative metabolites and proteins and biomarkers

results <- read_excel("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/FDR_for_all_molecular_traits_CAD_redone.xlsx", sheet = 1)
colnames(results)

sig_results <- results %>%
  filter(IVW_FDR_step2 < 0.05) %>%
  filter(!(trait == "HDL_cholesterol" & trait_type == "biomarker")) # Plot HDL as a metabolite instead

# Selecting the representative metabolites (HDL cholesterol and apolipoprotein B are on the list, but I removed them bc they're already in the biomarker list)
representative_met <- c("Total cholesterol", "Total cholesterol minus HDL-C", "Remnant cholesterol (non-HDL, non-LDL -cholesterol)", "VLDL cholesterol", "Clinical LDL cholesterol", "LDL cholesterol", "HDL cholesterol", "Total triglycerides", "Total phospholipids in lipoprotein particles", "Total esterified cholesterol", "Total free cholesterol", "Total lipids in lipoprotein particles", "Total concentration of lipoprotein particles", "Average diameter for VLDL particles", "Average diameter for LDL particles", "Average diameter for HDL particles", "Phosphoglycerides", "Ratio of triglycerides to phosphoglycerides", "Total cholines", "Phosphatidylcholines", "Sphingomyelins", "Apolipoprotein A1", "Ratio of apolipoprotein B to apolipoprotein A1", "Total fatty acids", "Degree of unsaturation", "Omega-3 fatty acids", "Omega-6 fatty acids", "Polyunsaturated fatty acids", "Monounsaturated fatty acids", "Saturated fatty acids", "Linoleic acid", "Docosahexaenoic acid", "Ratio of polyunsaturated fatty acids to monounsaturated fatty acids", "Ratio of omega-6 fatty acids to omega-3 fatty acids", "Alanine", "Glutamine", "Glycine", "Histidine", "Total concentration of branched-chain amino acids (leucine + isoleucine + valine)", "Isoleucine", "Leucine", "Valine", "Phenylalanine", "Tyrosine", "Glucose", "Lactate", "Pyruvate", "Citrate", "3-Hydroxybutyrate", "Acetate", "Acetoacetate", "Acetone", "Creatinine", "Albumin", "Glycoprotein acetyls")

clean_trait_name <- function(x) {
  x %>%
    str_replace_all("_", " ") %>%
    str_replace_all("[()\\[\\],+]", "") %>%
    str_replace_all("[\u2010\u2011\u2012\u2013\u2014\u2015\u2212]", "-") %>%  # normalize all dash types to a plain hyphen
    str_replace_all("[\u00A0\u2000-\u200A\u202F\u205F]", " ") %>%             # normalize non-breaking/exotic spaces to regular space
    str_squish() %>%
    str_to_lower()
}

representative_met <- clean_trait_name(representative_met)

# Keep a row if it's not a metabolite, or if it appears in representative_met
sig_results <- sig_results %>%
  filter(trait_type != "metabolite" | trait %in% representative_met)

# Load data
# Panel A - BMI -> biomarkers; Panel B - biomarkers -> CAD
panel_a_raw <- sig_results %>%
  select(trait, trait_type, IVW_b_C1, IVW_b_C2, IVW_b_null, IVW_se_C1, IVW_se_C2, IVW_se_null, IVW_FDR_C1, IVW_FDR_C2, IVW_FDR_null)

panel_b_raw <- sig_results %>%
  select(trait, trait_type, IVW_b_step2, IVW_se_step2, IVW_FDR_step2)

# Column name mapping
panel_a <- panel_a_raw %>%
  mutate(
    CI_lower_C1 = IVW_b_C1 - 1.96 * IVW_se_C1,
    CI_upper_C1 = IVW_b_C1 + 1.96 * IVW_se_C1,
    CI_lower_C2 = IVW_b_C2 - 1.96 * IVW_se_C2,
    CI_upper_C2 = IVW_b_C2 + 1.96 * IVW_se_C2,
    CI_lower_null = IVW_b_null - 1.96 * IVW_se_null,
    CI_upper_null = IVW_b_null + 1.96 * IVW_se_null
  )

panel_b <- panel_b_raw %>%
  mutate(
    CI_lower = IVW_b_step2 - 1.96 * IVW_se_step2,
    CI_upper = IVW_b_step2 + 1.96 * IVW_se_step2
  )

# Moving columns into 1 row per cluster in panel_a
panel_a_long <- panel_a %>%
  pivot_longer(
    cols = matches("_(c1|c2|null)$", ignore.case = TRUE),
    names_to = c(".value", "cluster"),
    names_pattern = "^(.*)_([Cc][12]|null)$"
  ) %>%
  mutate(cluster = recode(tolower(cluster), c1 = "1", c2 = "2"))

# Checking if the panel names align correctly
# Now check if panel_a and panel_b align correctly
unique_panel_a <- unique(panel_a_long$trait)
unique_panel_b <- unique(panel_b$trait)

# Check which ones from panel_b don't appear in panel_a
setdiff(unique_panel_b, unique_panel_a)

# Set metabolite order by beta in panel B (ascending = smallest beta at bottom)
metabolite_order <- panel_b %>%
  arrange(IVW_b_step2) %>%
  pull(trait)

panel_a_long <- panel_a_long %>%
  mutate(trait = factor(trait, levels = metabolite_order))

panel_b <- panel_b %>%
  mutate(trait = factor(trait, levels = metabolite_order))

# Cluster colours
cluster_colours <- c(
  "1" = "#E69F00",   # orange
  "2" = "#CC79A7",    # pink/purple 
  "null" = "#56B4E9",   # sky blue
  "junk" = "#009E73"   # green
)

# Panel A
# Filter to common significant biomarkers
# Get unique metabolites in their factor order
metabolite_levels <- levels(panel_a_long$trait)

# Create a lookup: metabolite name -> bg_color
stripe_lookup <- tibble(
  trait = factor(metabolite_levels, levels = metabolite_levels),
  row_id          = seq_along(metabolite_levels),
  bg_color        = ifelse(seq_along(metabolite_levels) %% 2 == 0, "grey95", "white")
)

# Join onto both plot dataframes
panel_a_long <- panel_a_long %>% select(-any_of(c("row_id", "bg_color"))) %>% left_join(stripe_lookup, by = "trait")
panel_b <- panel_b %>% select(-any_of(c("row_id", "bg_color"))) %>% left_join(stripe_lookup, by = "trait")


# Stripe lookup
# Stripe lookup: one row per trait, row_id restarts within each trait_type
stripe_lookup <- panel_b %>%
  distinct(trait, trait_type) %>%
  mutate(trait = factor(trait, levels = metabolite_order)) %>%
  arrange(trait_type, trait) %>%
  group_by(trait_type) %>%
  mutate(
    row_id   = row_number(),
    bg_color = ifelse(row_id %% 2 == 0, "grey95", "white")
  ) %>%
  ungroup()

# Join by both trait and trait_type
panel_a_long <- panel_a_long %>%
  select(-any_of(c("row_id", "bg_color"))) %>%
  left_join(stripe_lookup, by = c("trait", "trait_type"))

panel_b <- panel_b %>%
  select(-any_of(c("row_id", "bg_color"))) %>%
  left_join(stripe_lookup, by = c("trait", "trait_type"))

facet_by_type <- facet_col(
  vars(trait_type),
  scales = "free_y",
  space  = "free",     # box height proportional to number of traits
  labeller = labeller(trait_type = c(biomarker = "Biomarkers", protein = "Proteins", metabolite = "Metabolites"))
)

box_theme <- theme(
  panel.grid.major.y = element_blank(),
  panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.4),
  panel.spacing.y    = unit(4, "mm"),
  plot.background    = element_rect(fill = "white", color = NA),
  panel.background   = element_rect(fill = "white", color = NA),
  strip.background   = element_blank(),
  strip.text         = element_text(face = "bold", size = 10, hjust = 0),  # left-aligned title
  plot.title         = element_text(face = "bold", size = 11)
)


plot_a <- ggplot(panel_a_long, aes(x = IVW_b, y = trait, colour = cluster)) +
  geom_rect(
    data = stripe_lookup,
    aes(
      ymin = row_id - 0.5,
      ymax = row_id + 0.5,
      fill = bg_color
    ),
    xmin = -Inf, xmax = Inf,
    inherit.aes = FALSE
  ) +
  scale_fill_identity() +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper),
                 height = 0.25, linewidth = 0.5,
                 position = position_dodge(width = 0.5)) +
  geom_point(size = 2,
             position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = cluster_colours) +
  labs(
    x     = "IVW MR beta estimate BMI to biomarkers with CAD clusters",
    y     = NULL,
    title = "a)"
  ) +
  theme_minimal() +
  theme(
    panel.grid.major.y = element_blank(),
    panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.4),
    plot.background    = element_rect(fill = "white", color = NA),
    panel.background   = element_rect(fill = "white", color = NA),
    legend.position    = "none",
    plot.title         = element_text(face = "bold", size = 11)
  ) +
    facet_by_type +
  labs(x = "IVW MR beta estimate BMI to biomarkers with CAD clusters",
       y = NULL, title = "a)") +
  theme_minimal() +
  box_theme

plot_a

# Panel B
plot_b <- ggplot(panel_b, aes(x = IVW_b_step2, y = trait)) +
  geom_rect(
    data = stripe_lookup,
    aes(
      ymin = row_id - 0.5,
      ymax = row_id + 0.5,
      fill = bg_color
    ),
    xmin = -Inf, xmax = Inf,
    inherit.aes = FALSE
  ) +
  scale_fill_identity() +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper),
                 height = 0.25, linewidth = 0.5,
                 colour = "grey50") +
  geom_point(size = 2, colour = "grey30") +
  labs(
    x     = "IVW MR beta estimate biomarker to CAD",
    y     = NULL,
    title = "b)"
  ) +
  theme_minimal() +
  theme(
    panel.grid.major.y = element_blank(),
    panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.4),
    plot.background    = element_rect(fill = "white", color = NA),
    panel.background   = element_rect(fill = "white", color = NA),
    axis.text.y        = element_blank(),
    plot.title         = element_text(face = "bold", size = 11)
  ) +
  facet_by_type +
  labs(x = "IVW MR beta estimate biomarker to CAD", y = NULL, title = "b)") +
  theme_minimal() +
  box_theme +
  theme(axis.text.y = element_blank(), legend.position = "none")

plot_b


# Shared legend
# Extract legend from plot_a (temporarily turn legend on)
plot_a_with_legend <- plot_a +
  theme(
    legend.position  = "bottom",
    legend.direction = "horizontal",
    legend.title     = element_text(size = 9, face = "bold"),
    legend.text      = element_text(size = 9)
  )

shared_legend <- get_legend(plot_a_with_legend)

# Combine panels
combined <- plot_a + plot_b +
  plot_layout(ncol = 2, widths = c(1.3, 1))

final_figure_cad <- combined + 
  plot_annotation(theme = theme(plot.background = element_rect(fill = "white", color = NA))) &
  theme(
    legend.position  = "bottom",
    legend.direction = "horizontal",
    legend.title     = element_text(size = 12, face = "bold"), 
    legend.text      = element_text(size = 11)                  
  )


# Add legend below using guide_area()
plot_a_legend <- plot_a + 
  theme(
    legend.position  = "bottom",
    legend.direction = "horizontal",
    legend.title     = element_text(size = 13, face = "bold"),
    legend.text      = element_text(size = 13)
  ) +
  scale_fill_identity(guide = "none") +
  scale_colour_manual(
    values = cluster_colours,
    name   = "Cluster"
  )


final_figure_cad <- (plot_a_legend | plot_b) + 
  plot_layout(ncol = 2, widths = c(1.3, 1), guides = "collect") &
  theme(
    legend.position  = "bottom",
    legend.direction = "horizontal",
    legend.title     = element_text(size = 13, face = "bold"),
    legend.text      = element_text(size = 13),
    plot.margin      = margin(5, 10, 5, 5, "mm")  
  )

final_figure_cad


# Save the figures 
ggsave(
  "~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/forest_plot_CAD_categories_with_representative_metabolites.pdf",
  plot   = final_figure_cad,
  width  = 44,
  height = 35,
  units  = "cm"
)

ggsave(
  "~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/forest_plot_CAD_categories_with_representative_metabolites.png",
  plot   = final_figure_cad,
  width  = 44,
  height = 35,
  units  = "cm",
  dpi    = 300
)

ggsave(
  "~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/forest_plot_CAD_categories_with_representative_metabolites.svg",
  plot   = final_figure_cad,
  width  = 44,
  height = 35,
  units  = "cm"
)