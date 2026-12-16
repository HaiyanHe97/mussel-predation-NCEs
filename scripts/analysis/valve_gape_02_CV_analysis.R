# CV of Valve Gape Analysis
# Description:
#   Response variable: coefficient of variation (CV) of valve gape per 5-min interval
#   CV is log-transformed (log(CV + 0.01)) to meet normality assumptions
#   Fixed effects: Status (infected/uninfected) * Group (Control/CM/HT/HS) * time
#   Random effects: Rep / Beaker_ID (nested)
#   Rep: experimental block
#   Beaker_ID nested within Rep: one mussel per beaker, so this is a random
#   intercept for each mussel. It accounts for the repeated 5-min
#   measurements of the same mussel and for differences between individual
#   mussels.
#   Two approaches for time:
#     - Model A: time as continuous variable (to assess trends over time)
#     - Model B: time as categorical variable (to assess differences at
#       each time point)
#   Note: LMM used instead of GLMM (Beta) because response is log-transformed
#   CV, not a bounded proportion. In Model A, time is centred (not
#   standardised), so slopes stay in units per minute.

# 1. Load libraries

library(dplyr)
library(lubridate)
library(ggplot2)
library(lme4)
library(lmerTest)
library(emmeans)
library(performance)
library(DHARMa)
library(ggeffects)
library(car)

# 2. Load and format data

total <- read.csv(
  "data/processed/gap_5min_CV.csv",
  header = TRUE,
  sep = ",",
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8"
)
View(total)

# Format shared variables
total$Group      <- factor(total$Group,      levels = c("Control", "CM", "HT", "HS"))  # predation risk cue treatment
total$Status     <- factor(total$Status,     levels = c("uninfected", "infected"))      # infection status
total$Mussel_ID  <- factor(total$Mussel_ID)                                             # individual mussel ID
total$Rep        <- factor(total$Rep)                                                   # experimental replicate (block)
total$Beaker_ID  <- factor(total$Beaker_ID)                                            # beaker ID (one mussel per beaker)
total$VC_5min_CV    <- as.numeric(total$VC_5min_CV)                                    # response: CV of valve gape
total$Length.mm.    <- as.numeric(gsub(",", ".", total$Length.mm.))                    # shell length (mm)
total$Intensity     <- as.numeric(total$Intensity)                                     # infection intensity (parasite count)

# Log-transform CV to meet normality assumptions
# Adding 0.01 to avoid log(0) for cases where CV = 0
total <- total %>%
  mutate(VC_5min_logCV = log(VC_5min_CV + 0.01))

# Check distribution
hist(total$VC_5min_CV,    main = "Original CV",        xlab = "CV")
hist(total$VC_5min_logCV, main = "Log-transformed CV", xlab = "log(CV + 0.01)")

# Check sample sizes
table(total$Group, total$Status)

# 3. MODEL A: Time as continuous variable
#    Purpose: assess whether CV of valve gape changes over time (trends)
#    and whether these trends differ by Group and/or infection Status

# Prepare continuous time variable
total$time_min <- as.numeric(total$time_mid_min)  # midpoint of each 5-min bin (minutes)
# Centre time so that the Status and Group effects (and their interaction)
# in the Type III table are tested at the mean time of the recording, not at
# time = 0. Slopes (per minute) are unchanged.
total$time_min_c <- total$time_min - mean(total$time_min)

# Fit Model A
mod_continuous <- lmer(
  VC_5min_logCV ~ Status * Group * time_min_c + (1 | Rep/Beaker_ID),
  data = total
)

summary(mod_continuous)

# Type III ANOVA
anova(mod_continuous)

# Likelihood ratio tests
drop1(mod_continuous, test = "Chisq")

# Model diagnostics
plot(mod_continuous)                                    # residuals vs fitted
qqnorm(resid(mod_continuous)); qqline(resid(mod_continuous))  # normality check
check_model(mod_continuous)                             # visual diagnostics (performance)

# Post-hoc: compare time slopes across Group * Status combinations
# emtrends compares the slope of time (per minute) for each combination
# Negative slope = CV decreases over time (valve gape becomes less variable)
emtrends(mod_continuous,
         ~ Group * Status,
         var = "time_min_c")

# Pairwise slope comparisons between Groups, within each Status level
emtrends(mod_continuous,
         pairwise ~ Group | Status,
         var = "time_min_c")

# Pairwise slope comparisons between Status levels, within each Group
emtrends(mod_continuous,
         pairwise ~ Status | Group,
         var = "time_min_c")

# Pairwise slope comparisons between Groups, averaged over infection status
# (follow-up of the Group x time interaction)
emtrends(mod_continuous,
         pairwise ~ Group,
         var = "time_min_c")


# 4. MODEL B: Time as categorical variable
#    Purpose: assess CV differences at each specific time point
#    and identify which time points show significant group/status differences

# Prepare categorical time variable
total$time_bin <- factor(total$time_bin)  # 5-min bins as categories (1-6)

# Fit Model B
mod_categorical <- lmer(
  VC_5min_logCV ~ Status * Group * time_bin + (1 | Rep/Beaker_ID),
  data = total
)

summary(mod_categorical)

# Type III ANOVA
anova(mod_categorical)

# Model diagnostics
plot(mod_categorical)
qqnorm(resid(mod_categorical)); qqline(resid(mod_categorical))
check_model(mod_categorical)

# Post-hoc comparisons
# Group differences within each Status x time_bin combination
emm_group <- emmeans(mod_categorical, ~ Group | Status * time_bin)
pairs(emm_group)

# Status differences within each Group x time_bin combination
emm_status <- emmeans(mod_categorical, ~ Status | Group * time_bin)
pairs(emm_status)

# Comparisons averaged over the six time bins (follow-up of Status x Group)
# Cue type effect within each infection status
emm_group_avg <- emmeans(mod_categorical, ~ Group | Status)
emm_group_avg                                # estimated log(CV + 0.01)
pairs(emm_group_avg)                         # Tukey
# Infected vs uninfected within each cue type
emm_status_avg <- emmeans(mod_categorical, ~ Status | Group)
pairs(emm_status_avg)

# Get model predictions for plotting
emm_pred <- emmeans(mod_categorical, ~ Status | Group * time_bin)
emm_df   <- as.data.frame(emm_pred)
emm_df$time_bin <- factor(emm_df$time_bin)


# 5. Supplementary: Shell length and infection intensity
#    Neither had a significant effect on CV of valve gape

# Model A versions (time continuous)
mod_cv_length_cont <- lmer(
  VC_5min_logCV ~ Status * Group * time_min_c + Length.mm. + (1 | Rep/Beaker_ID),
  data = total
)
summary(mod_cv_length_cont)
anova(mod_cv_length_cont)

mod_cv_intensity_cont <- lmer(
  VC_5min_logCV ~ Status * Group * time_min_c + Intensity + (1 | Rep/Beaker_ID),
  data = total
)
summary(mod_cv_intensity_cont)
anova(mod_cv_intensity_cont)

# Model B versions (time categorical)
mod_cv_length_cat <- lmer(
  VC_5min_logCV ~ Status * Group * time_bin + Length.mm. + (1 | Rep/Beaker_ID),
  data = total
)
summary(mod_cv_length_cat)
anova(mod_cv_length_cat)

mod_cv_intensity_cat <- lmer(
  VC_5min_logCV ~ Status * Group * time_bin + Intensity + (1 | Rep/Beaker_ID),
  data = total
)
summary(mod_cv_intensity_cat)
anova(mod_cv_intensity_cat)

# Result: neither shell length nor infection intensity was significant;
# final models therefore exclude these covariates.
