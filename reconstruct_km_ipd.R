# =============================================================================
# Reconstructing Individual Patient Data (IPD) from Published Kaplan-Meier Curves
# =============================================================================
# Purpose
#   Turn digitized survival curves from a published trial into pseudo-IPD that
#   can be re-analyzed, pooled across studies, or used in IPD meta-analysis.
#
# Method and Reference:
#   Guyot P, Ades AE, Ouwens MJNM, Welton NJ. Enhanced secondary analysis of
#   survival data: reconstructing the data from published Kaplan-Meier
#   survival curves. BMC Med Res Methodol. 2012;12:9.
#
# How to do!
#   1. Digitize the published KM curve with WebPlotDigitizer
#      (https://automeris.io/wpd) using Automatic Extraction, one CSV per arm.
#   2. Transcribe the number-at-risk table from the paper.
#   3. put both into preprocess() + getIPD() functions in IPDfromKM Package
#   4. Combine arms, fit survfit(), plot, and test.
# -----------------------------------------------------------------------------

# ---- 0. Packages ------------------------------------------------------------
library(survival)
library(survminer)
library(IPDfromKM)
library(readr)
library(dplyr)
library(ggplot2)


# ---- 1. Digitized KM and Data paths -------------------------------------------------------
# Each CSV must have two columns exported from WebPlotDigitizer:
#   col 1: time  (x-axis, e.g. months)
#   col 2: survival probability (y-axis; 0-100 if maxy = 100, or 0-1 if maxy = 1)
#
# In WebPlotDigitizer:
#   - Load image -> 2D (X-Y) Plot -> calibrate 2 X points and 2 Y points.
#   - Use "Automatic Extraction" -> pick the curve colour -> Run.
#   - Make sure every step/drop is captured; densify if needed.
#   - View Data -> Download CSV.
arm1 <- read.csv("arm1_file path in the drive")
arm2 <- read.csv("arm2_file path in the drive")


# ---- 2. Number-at-risk information (read from the paper) -------------------
# trisk   = time points where the paper reports numbers at risk
# nrisk_* = numbers at risk for each arm at those time points
# These must be the SAME LENGTH and in the SAME ORDER.
trisk   <- c(0, 3, 6, 9, 12, 15, 18, 21, 24, 27, 30, 33, 36)
nrisk_1 <- c(238, 238, 238, 238, 237, 237, 237, 235, 235, 234, 234, 234, 233)
nrisk_2 <- c(237, 236, 236, 232, 232, 230, 230, 229, 229, 229, 229, 229, 229)

# Total patients enrolled per arm (from the paper)
total_1 <- 238
total_2 <- 237

# Total events per arm (from the paper). Optional, but supplying this noticeably
# improves reconstruction accuracy.
events_1 <- 5
events_2 <- 8


# ---- 3. Reconstruct IPD with IPDfromKM --------------------------------------
# preprocess() aligns the digitized curve with the risk table.
# getIPD()    samples pseudo-patient time-to-event records consistent with it.
prep_1 <- preprocess(dat      = arm1,
                     trisk    = trisk,
                     nrisk    = nrisk_1,
                     totalpts = total_1,
                     maxy     = 100)       # set to 1 if your y-axis is 0-1

ipd_1  <- getIPD(prep       = prep_1,
                 armID      = 1,
                 tot.events = events_1)

prep_2 <- preprocess(dat      = arm2,
                     trisk    = trisk,
                     nrisk    = nrisk_2,
                     totalpts = total_2,
                     maxy     = 100)

ipd_2  <- getIPD(prep       = prep_2,
                 armID      = 2,
                 tot.events = events_2)

# compare reconstructed vs. reported event counts / survival
summary(ipd_1)
summary(ipd_2)

# Save the reconstructed IPD (handy for later pooling / meta-analysis)
write.csv(ipd_1$IPD, file.path("arm1_IPD.csv"))
write.csv(ipd_2$IPD, file.path("arm2_IPD.csv"))


# ---- 4. Combine arms and fit Kaplan-Meier -----------------------------------
# Each IPD data frame has columns: time, status, treat (= armID).
df <- bind_rows(ipd_1$IPD, ipd_2$IPD) |>
  mutate(treat = factor(treat, levels = c(1, 2),
                        labels = c("Arm 1", "Arm 2")))

fit <- survfit(Surv(time, status) ~ treat, data = df)


# ---- 4. Plot the combined KM curve ------------------------------------------
km_plot <- ggsurvplot(
  fit,
  data              = df,
  fun               = "cumhaz",     # "surv" survival, "event" 1 - S(t)
  size              = 1.2,
  palette           = c("#0072B2", "#D55E00"),
  conf.int          = TRUE,
  conf.int.style    = "ribbon",
  conf.int.alpha    = 0.20,
  censor            = FALSE,
  risk.table        = TRUE,
  risk.table.height = 0.22,
  risk.table.y.text = FALSE,
  xlim              = c(0, max(trisk)),
  break.time.by     = 6,
  xlab              = "Time (months)",
  ylab              = "Cumulative hazard",
  pval              = TRUE,
  pval.coord        = c(max(trisk) * 0.75, 0.03),
  title             = "Reconstructed Kaplan-Meier: Arm 1 vs Arm 2",
  legend.title      = "Group",
  legend.labs       = levels(df$treat),
  ggtheme = theme_minimal(base_size = 14) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      plot.title         = element_text(face = "bold", hjust = 0.5),
      legend.position    = "top"
    )
)

print(km_plot)


# -----------------------------------------------------------------------------
# End of script
# -----------------------------------------------------------------------------
