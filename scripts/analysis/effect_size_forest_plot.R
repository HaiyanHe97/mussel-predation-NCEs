# ============================================================
# Effect-size forest plot (Hedges' g) across all metrics
# Purpose (Reviewer 2): integrate all behavioural and physiological
#   metrics in one figure. For each metric, infection status and
#   predator cue, Hedges' g compares the cue treatment with the
#   control water of the same infection status.
#   g > 0: higher value than in control water; g < 0: lower value.
#
# Experimental unit used for each metric:
#   - aggregation and movement metrics, byssus: arena (one value per arena)
#   - valve gape, CV of valve gape, heart rate: individual mussel
#     (mean of its 5-min bins over the recording)
#
# Inputs : data/processed/merged_movement.csv
#          data/processed/gap_5min_activity.csv
#          data/processed/gap_5min_CV.csv
#          data/processed/heartrate_merged_final.csv
# Outputs: outputs/tables/effect_sizes_hedges_g.csv
#          outputs/figures/Figure_effect_sizes.pdf / .png
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)

# ---- 1. Hedges' g with 95% CI (cue vs control) ----------------
hedges_g <- function(x_cue, x_ctl) {
  x_cue <- x_cue[!is.na(x_cue)]
  x_ctl <- x_ctl[!is.na(x_ctl)]
  n1 <- length(x_cue)
  n2 <- length(x_ctl)
  sp <- sqrt(((n1 - 1) * var(x_cue) + (n2 - 1) * var(x_ctl)) / (n1 + n2 - 2))
  d  <- (mean(x_cue) - mean(x_ctl)) / sp
  J  <- 1 - 3 / (4 * (n1 + n2) - 9)          # small-sample correction
  g  <- J * d
  se <- sqrt((n1 + n2) / (n1 * n2) + g^2 / (2 * (n1 + n2)))
  data.frame(g = g, lower = g - 1.96 * se, upper = g + 1.96 * se,
             n_cue = n1, n_control = n2)
}

# ---- 2. Unit-level values for every metric --------------------

# 2a. Aggregation and movement (one row per arena)
move <- read.csv("data/processed/merged_movement.csv",
                 header = TRUE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")

move_long <- bind_rows(
  move %>%
    select(Group, Status, mean_A, Amax, total_time_agg,
           mean_gross_mm, mean_net_mm, mean_CI, Byssus) %>%
    pivot_longer(-c(Group, Status), names_to = "var", values_to = "value"),
  # time to first aggregation: only arenas where aggregation occurred
  move %>%
    filter(Aggregated == "yes") %>%
    transmute(Group, Status, var = "Start_Time", value = Start_Time)
) %>%
  mutate(Assay = "Aggregation and movement")

# 2b. Valve gape: mean fraction open per mussel
gape <- read.csv("data/processed/gap_5min_activity.csv",
                 header = TRUE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
gape_long <- gape %>%
  mutate(VC_5min_avg = as.numeric(VC_5min_avg)) %>%
  group_by(Mussel_ID, Group, Status) %>%
  summarise(value = mean(VC_5min_avg, na.rm = TRUE), .groups = "drop") %>%
  transmute(Group, Status, var = "valve_gape", value,
            Assay = "Valve gape")

# 2c. CV of valve gape: mean log(CV + 0.01) per mussel (same scale as the LMM)
cv <- read.csv("data/processed/gap_5min_CV.csv",
               header = TRUE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
cv_long <- cv %>%
  mutate(logCV = log(as.numeric(VC_5min_CV) + 0.01)) %>%
  group_by(Mussel_ID, Group, Status) %>%
  summarise(value = mean(logCV, na.rm = TRUE), .groups = "drop") %>%
  transmute(Group, Status, var = "valve_gape_CV", value,
            Assay = "Valve gape")

# 2d. Heart rate: mean bpm per mussel, bins 1-5, same exclusions as the analysis
hr <- read.csv("data/processed/heartrate_merged_final.csv",
               header = TRUE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
remove_mussels <- c(
  "Mussel_5","Mussel_11","Mussel_33","Mussel_45","Mussel_48",
  "Mussel_73","Mussel_88","Mussel_115","Mussel_127","Mussel_143",
  "Mussel_148","Mussel_153","Mussel_166","Mussel_167","Mussel_193",
  "Mussel_194","Mussel_203","Mussel_213","Mussel_224","Mussel_243",
  "Mussel_246","Mussel_283","Mussel_285")
hr_long <- hr %>%
  filter(!(id %in% remove_mussels)) %>%
  mutate(i = as.numeric(as.character(i))) %>%
  filter(i %in% 1:5) %>%
  group_by(id, Group, Status) %>%
  summarise(value = mean(bpm, na.rm = TRUE), .groups = "drop") %>%
  transmute(Group, Status, var = "heart_rate", value,
            Assay = "Heart rate")

all_long <- bind_rows(move_long, gape_long, cv_long, hr_long)

# ---- 3. Hedges' g per metric x infection status x cue ---------
es <- all_long %>%
  group_by(Assay, var, Status) %>%
  group_modify(function(df, key) {
    ctl <- df$value[df$Group == "Control"]
    bind_rows(lapply(c("CM", "HT", "HS"), function(cue) {
      cbind(Group = cue, hedges_g(df$value[df$Group == cue], ctl))
    }))
  }) %>%
  ungroup()

# Metric labels and order (as in Table 1)
metric_labels <- c(
  mean_A         = "Mean aggregation proportion",
  Amax           = "Maximum aggregation proportion",
  total_time_agg = "Total aggregation time",
  Start_Time     = "Time to first aggregation",
  mean_gross_mm  = "Mean total distance",
  mean_net_mm    = "Mean net displacement",
  mean_CI        = "Mean confinement index",
  Byssus         = "Byssus thread count",
  valve_gape     = "Valve gape",
  valve_gape_CV  = "CV of valve gape (log)",
  heart_rate     = "Heart rate"
)

es <- es %>%
  mutate(
    Metric = factor(metric_labels[var], levels = rev(metric_labels)),
    Assay  = factor(Assay, levels = c("Aggregation and movement",
                                      "Valve gape", "Heart rate")),
    Status = factor(Status, levels = c("uninfected", "infected")),
    Cue    = factor(Group, levels = c("CM", "HT", "HS"),
                    labels = c("italic('C. maenas')~'(native)'",
                               "italic('H. takanoi')~'(invasive)'",
                               "italic('H. sanguineus')~'(invasive)'"))
  )

# Table for the Supporting Information and the response letter
dir.create("outputs/tables", showWarnings = FALSE, recursive = TRUE)
es %>%
  transmute(Assay, Metric = metric_labels[var], Cue = Group, Status,
            g = round(g, 2), lower = round(lower, 2), upper = round(upper, 2),
            n_cue, n_control) %>%
  arrange(Assay, match(Metric, metric_labels),
          match(Cue, c("CM", "HT", "HS")), Status) %>%
  write.csv("outputs/tables/effect_sizes_hedges_g.csv", row.names = FALSE)

# ---- 4. Forest plot --------------------------------------------
col_status <- c("uninfected" = "#00BFC4", "infected" = "#F8766D")

base_theme <- theme_bw() +
  theme(
    strip.text      = element_text(face = "bold", size = 14, color = "black"),
    axis.text       = element_text(face = "bold", size = 13, color = "black"),
    axis.title      = element_text(face = "bold", size = 14, color = "black"),
    legend.title    = element_text(face = "bold", size = 14, color = "black"),
    legend.text     = element_text(face = "bold", size = 13, color = "black"),
    legend.position = "top",
    strip.text.y    = element_text(face = "bold", size = 13, color = "black", angle = 0),
    panel.grid.minor = element_blank(),
    panel.spacing.x = unit(1.5, "lines"),   # keeps the axis labels of neighbouring panels apart
    panel.grid.major.y = element_blank()
  )

# Uninfected and infected are drawn as two layers nudged apart,
# which works in every ggplot2 version (no horizontal dodging needed)
nudge <- 0.17
fig_es <- ggplot(es, aes(x = g, y = Metric, colour = Status)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_linerange(data = filter(es, Status == "uninfected"),
                 aes(xmin = lower, xmax = upper),
                 position = position_nudge(y = nudge), linewidth = 0.8) +
  geom_point(data = filter(es, Status == "uninfected"),
             position = position_nudge(y = nudge), size = 2.6) +
  geom_linerange(data = filter(es, Status == "infected"),
                 aes(xmin = lower, xmax = upper),
                 position = position_nudge(y = -nudge), linewidth = 0.8) +
  geom_point(data = filter(es, Status == "infected"),
             position = position_nudge(y = -nudge), size = 2.6) +
  facet_grid(Assay ~ Cue, scales = "free_y", space = "free_y",
             labeller = labeller(Cue = label_parsed,
                                 Assay = label_wrap_gen(width = 11))) +
  scale_colour_manual(values = col_status, name = "Infection status") +
  labs(x = "Hedges' g (cue vs control water, 95% CI)", y = NULL) +
  base_theme

fig_es
dir.create("outputs/figures", showWarnings = FALSE, recursive = TRUE)
ggsave("outputs/figures/Figure_effect_sizes.pdf", fig_es, width = 14, height = 8)
ggsave("outputs/figures/Figure_effect_sizes.png", fig_es, width = 14, height = 8, dpi = 300)

