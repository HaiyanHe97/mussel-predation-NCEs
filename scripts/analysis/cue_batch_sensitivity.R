# ============================================================
# Sensitivity analysis: cue water batch (Reviewer 1, R1.4)
#
# Cue water was prepared freshly on each experimental day, and all blocks
# run on the same day used the same batch. One batch = one crab species
# (or control water) on one day. Here every model is refitted with
# batch (date x cue) as an additional random effect. The same comparisons
# as in the main analysis are then repeated:
#   - all pairwise comparisons among the four cue treatments within each
#     infection status (Tukey; ART: ART-C contrasts with Holm adjustment)
#   - infected vs uninfected within each cue treatment
# For valve gape, CV and heart rate, comparisons are averaged over the
# time bins, as in the main analysis.
#
# Run from the repository root. Self-contained: reads and formats all data.
# ============================================================
rm(list = ls())
library(dplyr)
library(lme4)
library(lmerTest)
library(glmmTMB)
library(emmeans)
has_art <- requireNamespace("ARTool", quietly = TRUE)

# Print batch variance and the comparisons of a model
show <- function(label, model) {
  cat("\n==========", label, "==========\n")
  print(VarCorr(model))
  g <- as.data.frame(pairs(emmeans(model, ~ Group | Status)))
  s <- as.data.frame(pairs(emmeans(model, ~ Status | Group)))
  cat("-- Cue treatments within infection status (Tukey) --\n")
  print(data.frame(Status = g$Status, contrast = g$contrast,
                   estimate = round(g$estimate, 3), p.value = round(g$p.value, 4)),
        row.names = FALSE)
  cat("-- Infected vs uninfected within cue treatment --\n")
  print(data.frame(Group = s$Group, contrast = s$contrast,
                   estimate = round(s$estimate, 3), p.value = round(s$p.value, 4)),
        row.names = FALSE)
}

# ---- 1. Aggregation and movement ----------------------------------------
move <- read.csv("data/processed/merged_movement.csv",
                 stringsAsFactors = FALSE, fileEncoding = "UTF-8")
move$Group  <- factor(move$Group,  levels = c("Control", "CM", "HT", "HS"))
move$Status <- factor(move$Status, levels = c("uninfected", "infected"))
agg_dates   <- c("1" = "2025-07-01", "2" = "2025-07-03", "3" = "2025-07-08",
                 "4" = "2025-07-08", "5" = "2025-07-08", "6" = "2025-07-08")
move$Date   <- factor(agg_dates[as.character(move$Rep)])
move$Rep    <- factor(move$Rep)
move$Batch  <- interaction(move$Date, move$Group, drop = TRUE)
for (v in c("Start_Time", "mean_gross_mm", "mean_net_mm", "mean_CI", "Byssus",
            "mean_A", "Amax", "total_time_agg")) move[[v]] <- as.numeric(move[[v]])
cat("Aggregation: number of cue batches per cue\n")
print(table(unique(move[, c("Date", "Group")])$Group))

show("Time to first aggregation (log)",
     lmer(log(Start_Time + 1) ~ Status * Group + (1 | Batch) + (1 | Rep),
          data = filter(move, !is.na(Start_Time))))
show("Mean total distance",
     lmer(mean_gross_mm ~ Group * Status + (1 | Batch) + (1 | Rep), data = move))
show("Mean net displacement (log)",
     lmer(log(mean_net_mm + 1) ~ Group * Status + (1 | Batch) + (1 | Rep), data = move))
show("Mean confinement index",
     lmer(mean_CI ~ Group * Status + (1 | Batch) + (1 | Rep), data = move))
show("Byssus thread count (negative binomial, log scale)",
     glmmTMB(Byssus ~ Group * Status + (1 | Batch) + (1 | Rep),
             family = nbinom2, data = move))

# ART metrics: aligned rank transform with batch and block as random effects.
# Within-status pairs are taken from all ART-C contrasts, as in the main analysis.
if (has_art) {
  for (v in c("total_time_agg", "mean_A", "Amax")) {
    cat("\n==========", v, "(ART with batch and block) ==========\n")
    res <- tryCatch({
      m <- ARTool::art(as.formula(paste(v, "~ Group * Status + (1 | Batch) + (1 | Rep)")),
                       data = move)
      print(anova(m))
      con   <- as.data.frame(ARTool::art.con(m, "Group:Status", adjust = "none"))
      uninf <- con[grepl(",uninfected - .*,uninfected$", con$contrast), ]
      inf   <- con[grepl(",infected - .*,infected$",     con$contrast), ]
      uninf$p.holm <- round(p.adjust(uninf$p.value, "holm"), 4)
      inf$p.holm   <- round(p.adjust(inf$p.value,   "holm"), 4)
      print(rbind(uninf, inf)[, c("contrast", "t.ratio", "p.holm")], row.names = FALSE)
    }, error = function(e) cat("ART model failed:", conditionMessage(e), "\n"))
  }
}

# ---- 2. Valve gape ------------------------------------------------------
gape <- read.csv("data/processed/gap_5min_activity.csv",
                 stringsAsFactors = FALSE, fileEncoding = "UTF-8")
gape_dates <- gape %>%
  mutate(Date = sprintf("%s-%s-%s", Year, Month, Day)) %>%
  distinct(Rep, Date) %>%
  mutate(Rep = as.character(Rep))
gape <- gape %>%
  mutate(Rep = as.character(Rep)) %>%
  left_join(gape_dates, by = "Rep") %>%
  mutate(Group       = factor(Group,  levels = c("Control", "CM", "HT", "HS")),
         Status      = factor(Status, levels = c("uninfected", "infected")),
         Rep         = factor(Rep),
         Beaker_ID   = factor(Beaker_ID),
         time_bin    = factor(time_bin),
         VC_5min_avg = as.numeric(VC_5min_avg),
         Date        = factor(Date),
         Batch       = interaction(Date, Group, drop = TRUE))
cat("\nValve gape: number of cue batches per cue\n")
print(table(unique(gape[, c("Date", "Group")])$Group))

show("Valve gape (beta GLMM, logit scale, averaged over time bins)",
     glmmTMB(VC_5min_avg ~ Status * Group * time_bin + (1 | Batch) + (1 | Rep/Beaker_ID),
             family = beta_family(link = "logit"), data = gape))

# ---- 3. CV of valve gape -------------------------------------------------
cv <- read.csv("data/processed/gap_5min_CV.csv",
               stringsAsFactors = FALSE, fileEncoding = "UTF-8")
cv <- cv %>%
  mutate(Rep = as.character(Rep)) %>%
  left_join(gape_dates, by = "Rep") %>%
  mutate(Group         = factor(Group,  levels = c("Control", "CM", "HT", "HS")),
         Status        = factor(Status, levels = c("uninfected", "infected")),
         Rep           = factor(Rep),
         Beaker_ID     = factor(Beaker_ID),
         time_bin      = factor(time_bin),
         VC_5min_logCV = log(as.numeric(VC_5min_CV) + 0.01),
         Date          = factor(Date),
         Batch         = interaction(Date, Group, drop = TRUE))

show("CV of valve gape (log, averaged over time bins)",
     lmer(VC_5min_logCV ~ Status * Group * time_bin + (1 | Batch) + (1 | Rep/Beaker_ID),
          data = cv))

# ---- 4. Heart rate --------------------------------------------------------
hr <- read.csv("data/processed/heartrate_merged_final.csv",
               stringsAsFactors = FALSE, fileEncoding = "UTF-8")
remove_mussels <- c(
  "Mussel_5", "Mussel_11", "Mussel_33", "Mussel_45", "Mussel_48",
  "Mussel_73", "Mussel_88", "Mussel_115", "Mussel_127", "Mussel_143",
  "Mussel_148", "Mussel_153", "Mussel_166", "Mussel_167", "Mussel_193",
  "Mussel_194", "Mussel_203", "Mussel_213", "Mussel_224", "Mussel_243",
  "Mussel_246", "Mussel_283", "Mussel_285")
hr <- hr %>%
  filter(!(id %in% remove_mussels)) %>%
  mutate(i = as.numeric(as.character(i))) %>%
  filter(i %in% 1:5) %>%
  mutate(Group     = factor(Group,  levels = c("Control", "CM", "HT", "HS")),
         Status    = factor(Status, levels = c("uninfected", "infected")),
         Rep       = factor(Rep),
         Beaker_ID = factor(Beaker_ID),
         time_bin  = factor(i),
         bpm       = as.numeric(bpm),
         Date      = factor(substr(time, 1, 10)),
         Batch     = interaction(Date, Group, drop = TRUE))
cat("\nHeart rate: number of cue batches per cue\n")
print(table(unique(hr[, c("Date", "Group")])$Group))

show("Heart rate (bpm, averaged over time bins)",
     lmer(bpm ~ Status * Group * time_bin + (1 | Batch) + (1 | Rep/Beaker_ID), data = hr))
