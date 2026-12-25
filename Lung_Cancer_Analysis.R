install.packages(c(
  "survival",
  "survminer",
  "tidyverse",
  "broom",
  "gtsummary",
  "gt",
  "naniar",
  "corrplot",
  "car",
  "timeROC",
  "riskRegression",
  "prodlim"
))
library(survival)
library(survminer)
library(tidyverse)
library(broom)
library(gtsummary)
library(gt)
library(naniar)
library(corrplot)
library(car)
library(splines)
library(timeROC)
library(riskRegression)
library(prodlim)
dir.create("data", showWarnings = FALSE)

dir.create("results/figures",
           recursive = TRUE,
           showWarnings = FALSE)

dir.create("results/tables",
           recursive = TRUE,
           showWarnings = FALSE)
lung <- as.data.frame(survival::lung)

head(lung)
dim(lung)
str(lung)
summary(lung)
lung$event <- ifelse(lung$status == 2, 1, 0)

lung$sex_group <- factor(
  lung$sex,
  levels = c(1, 2),
  labels = c("Male", "Female")
)

table(lung$event)
table(lung$sex_group)

write.csv(lung, "data/lung_clinical.csv",
          row.names = FALSE)
km_model <- survfit(
  Surv(time, event) ~ 1,
  data = lung
)

print(km_model)

summary(km_model, times = c(90, 180, 365, 730))
km_plot <- ggsurvplot(
  km_model,
  data = lung,
  conf.int = TRUE,
  risk.table = TRUE,
  xlab = "Time (Days)",
  ylab = "Survival Probability",
  title = "Overall Survival of Lung Cancer Patients",
  ggtheme = theme_minimal()
)

km_plot
km_sex <- survfit(
  Surv(time, event) ~ sex_group,
  data = lung
)

print(km_sex)
km_sex_plot <- ggsurvplot(
  km_sex,
  data = lung,
  pval = TRUE,
  conf.int = TRUE,
  risk.table = TRUE,
  surv.median.line = "hv",
  xlab = "Time (Days)",
  ylab = "Survival Probability",
  title = "Survival Analysis by Sex",
  legend.title = "Sex",
  legend.labs = c("Male", "Female"),
  palette = c("#3498DB", "#E74C3C"),
  ggtheme = theme_minimal()
)

km_sex_plot
logrank_test <- survdiff(
  Surv(time, event) ~ sex_group,
  data = lung
)

print(logrank_test)

p_value <- pchisq(
  logrank_test$chisq,
  df = length(logrank_test$n) - 1,
  lower.tail = FALSE
)

p_value
cox_sex <- coxph(
  Surv(time, event) ~ sex_group,
  data = lung
)

summary(cox_sex)
cox_multi <- coxph(
  Surv(time, event) ~ sex_group + age + ph.ecog,
  data = lung
)

summary(cox_multi)
ph_test <- cox.zph(cox_multi)

print(ph_test)

par(mfrow = c(1, 3))
plot(ph_test)
par(mfrow = c(1, 1))
ph_test <- cox.zph(cox_multi)

print(ph_test)

par(mfrow = c(1, 3))
plot(ph_test)
par(mfrow = c(1, 1))
write.csv(
  broom::tidy(cox_multi,
              exponentiate = TRUE,
              conf.int = TRUE),
  "results/tables/Multivariable_Cox.csv",
  row.names = FALSE
)
colSums(is.na(lung))

missing_summary <- data.frame(
  Variable = names(lung),
  Missing = colSums(is.na(lung)),
  Percentage = round(colMeans(is.na(lung)) * 100, 2)
)

print(missing_summary)
missing_plot <- gg_miss_var(
  lung,
  show_pct = TRUE
) +
  theme_minimal() +
  labs(title = "Missing Data in Lung Cancer Cohort")

missing_plot
vis_miss(lung) +
  theme_minimal() +
  labs(title = "Clinical Data Missingness Pattern")
lung_core <- lung %>%
  dplyr::select(
    time, event, age, sex_group,
    ph.ecog, ph.karno, pat.karno
  )

colSums(is.na(lung_core))

lung_core_complete <- lung_core %>%
  drop_na()

dim(lung_core_complete)

table(lung_core_complete$event)

retention <- nrow(lung_core_complete) /
  nrow(lung) * 100

retention
lung_table <- lung %>%
  dplyr::select(
    age, sex_group, ph.ecog,
    ph.karno, pat.karno, meal.cal, wt.loss
  ) %>%
  tbl_summary(
    type = list(
      ph.ecog ~ "categorical",
      ph.karno ~ "continuous",
      pat.karno ~ "continuous"
    ),
    statistic = list(
      all_continuous() ~ "{median} ({p25}, {p75})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    label = list(
      age ~ "Age (years)",
      sex_group ~ "Sex",
      ph.ecog ~ "ECOG Performance Status",
      ph.karno ~ "Physician Karnofsky Score",
      pat.karno ~ "Patient Karnofsky Score",
      meal.cal ~ "Meal Calorie Intake",
      wt.loss ~ "Weight Loss"
    ),
    missing = "ifany"
  ) %>%
  bold_labels() %>%
  modify_caption(
    "**Table 1. Baseline Clinical Characteristics**"
  )

lung_table
lung_table %>%
  as_gt() %>%
  gt::gtsave("results/tables/Table1.html")
lung_comparison <- lung %>%
  dplyr::select(
    sex_group, age, ph.ecog,
    ph.karno, pat.karno, meal.cal, wt.loss
  ) %>%
  tbl_summary(
    by = sex_group,
    type = list(
      ph.ecog ~ "categorical",
      ph.karno ~ "continuous",
      pat.karno ~ "continuous"
    ),
    statistic = list(
      all_continuous() ~ "{median} ({p25}, {p75})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    missing = "ifany"
  ) %>%
  add_overall() %>%
  add_p() %>%
  bold_labels()

lung_comparison
ggplot(lung, aes(x = age)) +
  geom_histogram(
    bins = 20,
    fill = "steelblue",
    color = "white"
  ) +
  theme_minimal() +
  labs(
    title = "Age Distribution",
    x = "Age (years)",
    y = "Number of Patients"
  )
performance_scores <- lung_core_complete %>%
  dplyr::select(
    ph.ecog,
    ph.karno,
    pat.karno
  )

cor_matrix <- cor(
  performance_scores,
  method = "spearman"
)

round(cor_matrix, 3)
corrplot(
  cor_matrix,
  method = "color",
  type = "upper",
  addCoef.col = "black",
  tl.col = "black",
  tl.srt = 45,
  diag = FALSE,
  title = "Correlation of Performance Scores",
  mar = c(0, 0, 2, 0)
)
cor.test(
  lung_core_complete$ph.karno,
  lung_core_complete$pat.karno,
  method = "spearman",
  exact = FALSE
)
lung_agreement <- lung_core_complete %>%
  mutate(
    mean_karnofsky =
      (ph.karno + pat.karno) / 2,
    
    diff_karnofsky =
      ph.karno - pat.karno
  )

bias <- mean(lung_agreement$diff_karnofsky)

sd_diff <- sd(lung_agreement$diff_karnofsky)

upper_loa <- bias + 1.96 * sd_diff

lower_loa <- bias - 1.96 * sd_diff

bias
upper_loa
lower_loa
ba_plot <- ggplot(
  lung_agreement,
  aes(mean_karnofsky, diff_karnofsky)
) +
  geom_point(
    alpha = 0.5,
    color = "steelblue",
    size = 2.5
  ) +
  geom_hline(
    yintercept = bias,
    color = "blue",
    linewidth = 1
  ) +
  geom_hline(
    yintercept = c(lower_loa, upper_loa),
    linetype = "dashed",
    color = "red"
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dotted"
  ) +
  theme_minimal() +
  labs(
    title = "Bland-Altman Agreement Analysis",
    subtitle = "Physician vs Patient Karnofsky Scores",
    x = "Mean Karnofsky Score",
    y = "Physician - Patient Score"
  )

ba_plot
lung_model <- lung_core_complete %>%
  mutate(
    physician_kps10 = ph.karno / 10,
    patient_kps10 = pat.karno / 10
  )

dim(lung_model)

write.csv(
  lung_model,
  "data/lung_model.csv",
  row.names = FALSE
)
# Model 0: Baseline

m0 <- coxph(
  Surv(time, event) ~ age + sex_group,
  data = lung_model
)

# Model 1: ECOG

m1 <- coxph(
  Surv(time, event) ~ age + sex_group + ph.ecog,
  data = lung_model
)

# Model 2: Physician Karnofsky

m2 <- coxph(
  Surv(time, event) ~ age + sex_group +
    physician_kps10,
  data = lung_model
)

# Model 3: Patient Karnofsky

m3 <- coxph(
  Surv(time, event) ~ age + sex_group +
    patient_kps10,
  data = lung_model
)

# Model 4: Combined Karnofsky

m4 <- coxph(
  Surv(time, event) ~ age + sex_group +
    physician_kps10 + patient_kps10,
  data = lung_model
)
summary(m0)
summary(m1)
summary(m2)
summary(m3)
summary(m4)
models <- list(
  M0_Baseline = m0,
  M1_ECOG = m1,
  M2_Physician = m2,
  M3_Patient = m3,
  M4_Combined = m4
)

model_comparison <- data.frame(
  Model = names(models),
  
  Patients = sapply(
    models, function(x) x$n
  ),
  
  Events = sapply(
    models, function(x) x$nevent
  ),
  
  AIC = sapply(models, AIC),
  
  BIC = sapply(models, BIC),
  
  C_index = sapply(
    models,
    function(x) summary(x)$concordance[1]
  )
)

model_comparison <- model_comparison %>%
  mutate(
    across(c(AIC, BIC, C_index), ~round(.x, 4)),
    Delta_AIC = AIC - min(AIC)
  )

print(model_comparison)
anova(m0, m1, test = "Chisq")
anova(m0, m2, test = "Chisq")
anova(m0, m3, test = "Chisq")

anova(m2, m4, test = "Chisq")
anova(m3, m4, test = "Chisq")
vif_values <- car::vif(m4)

vif_values

vif_results <- data.frame(
  Variable = names(vif_values),
  VIF = as.numeric(vif_values)
)

write.csv(
  vif_results,
  "results/tables/VIF_Results.csv",
  row.names = FALSE
)
ph_results <- lapply(models, cox.zph)

ph_results
par(mfrow = c(2, 2))

plot(ph_results$M4_Combined)

par(mfrow = c(1, 1))
aic_plot <- ggplot(
  model_comparison,
  aes(
    x = reorder(Model, Delta_AIC),
    y = Delta_AIC,
    fill = Model
  )
) +
  geom_col(show.legend = FALSE) +
  geom_text(
    aes(label = round(Delta_AIC, 2)),
    hjust = -0.1
  ) +
  coord_flip() +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +
  theme_minimal() +
  labs(
    title = "Prognostic Model Comparison",
    x = "Model",
    y = "Delta AIC"
  )

aic_plot
cindex_plot <- ggplot(
  model_comparison,
  aes(
    x = reorder(Model, C_index),
    y = C_index,
    fill = Model
  )
) +
  geom_col(show.legend = FALSE) +
  geom_text(
    aes(label = round(C_index, 3)),
    hjust = -0.1
  ) +
  coord_flip() +
  scale_y_continuous(limits = c(0, 1)) +
  theme_minimal() +
  labs(
    title = "Prognostic Model Discrimination",
    x = "Model",
    y = "C-index"
  )

cindex_plot
ggforest(
  m4,
  data = lung_model,
  main = "Combined Clinical Prognostic Model"
)
all_cox_results <- purrr::imap_dfr(
  models,
  function(model, name) {
    broom::tidy(
      model,
      exponentiate = TRUE,
      conf.int = TRUE
    ) %>%
      mutate(Model = name)
  }
)

write.csv(
  model_comparison,
  "results/tables/Model_Comparison.csv",
  row.names = FALSE
)

write.csv(
  all_cox_results,
  "results/tables/All_Cox_Results.csv",
  row.names = FALSE
)
ph_m4 <- cox.zph(m4)

print(ph_m4)

par(mfrow = c(2, 2))
plot(ph_m4)
par(mfrow = c(1, 1))
m4_time <- coxph(
  Surv(time, event) ~
    age +
    sex_group +
    physician_kps10 +
    patient_kps10 +
    tt(physician_kps10) +
    tt(patient_kps10),
  
  data = lung_model,
  
  tt = function(x, t, ...) {
    x * log(pmax(t, 1) / 180)
  }
)

summary(m4_time)

AIC(m4, m4_time)
lr_stat <- 2 * (
  as.numeric(logLik(m4_time)) -
    as.numeric(logLik(m4))
)

df_diff <- length(coef(m4_time)) -
  length(coef(m4))

lr_pvalue <- pchisq(
  lr_stat,
  df = df_diff,
  lower.tail = FALSE
)

lr_pvalue
calculate_time_hr <- function(model, variable, times) {
  
  b <- coef(model)
  V <- vcov(model)
  
  interaction_term <- paste0(
    "tt(", variable, ")"
  )
  
  results <- lapply(times, function(t) {
    
    log_t <- log(pmax(t, 1) / 180)
    
    L <- setNames(
      rep(0, length(b)),
      names(b)
    )
    
    L[variable] <- 1
    L[interaction_term] <- log_t
    
    log_hr <- sum(L * b)
    
    se <- sqrt(
      as.numeric(t(L) %*% V %*% L)
    )
    
    data.frame(
      Time = t,
      HR = exp(log_hr),
      Lower_CI = exp(log_hr - 1.96 * se),
      Upper_CI = exp(log_hr + 1.96 * se)
    )
  })
  
  bind_rows(results)
}
physician_hr <- calculate_time_hr(
  m4_time,
  "physician_kps10",
  c(90, 180, 365, 730)
)

patient_hr <- calculate_time_hr(
  m4_time,
  "patient_kps10",
  c(90, 180, 365, 730)
)

physician_hr
patient_hrtime_points <- seq(30, 730, by = 5)

physician_curve <- calculate_time_hr(
  m4_time,
  "physician_kps10",
  time_points
) %>%
  mutate(Assessment = "Physician KPS")

patient_curve <- calculate_time_hr(
  m4_time,
  "patient_kps10",
  time_points
) %>%
  mutate(Assessment = "Patient KPS")

time_hr_data <- bind_rows(
  physician_curve,
  patient_curve
)

time_hr_plot <- ggplot(
  time_hr_data,
  aes(
    x = Time,
    y = HR,
    color = Assessment,
    fill = Assessment
  )
) +
  geom_ribbon(
    aes(
      ymin = Lower_CI,
      ymax = Upper_CI
    ),
    alpha = 0.15,
    colour = NA
  ) +
  geom_line(linewidth = 1) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed"
  ) +
  scale_y_log10() +
  theme_minimal() +
  labs(
    title = "Time-Varying Prognostic Effects",
    subtitle = "Physician vs Patient Karnofsky Scores",
    x = "Follow-up Time (Days)",
    y = "Hazard Ratio per 10-point Increase"
  )

time_hr_plot
time_points <- seq(30, 730, by = 5)
physician_curve <- calculate_time_hr(
  m4_time,
  "physician_kps10",
  time_points
) %>%
  mutate(Assessment = "Physician KPS")

patient_curve <- calculate_time_hr(
  m4_time,
  "patient_kps10",
  time_points
) %>%
  mutate(Assessment = "Patient KPS")
time_hr_data <- bind_rows(
  physician_curve,
  patient_curve
)

head(time_hr_data)

dim(time_hr_data)
m4_spline <- coxph(
  Surv(time, event) ~
    ns(age, df = 3) +
    sex_group +
    physician_kps10 +
    patient_kps10,
  data = lung_model
)

summary(m4_spline)

anova(m4, m4_spline, test = "Chisq")
m4_interaction <- coxph(
  Surv(time, event) ~
    age +
    sex_group * patient_kps10 +
    physician_kps10,
  data = lung_model
)

summary(m4_interaction)

anova(m4, m4_interaction, test = "Chisq")
extended_aic <- AIC(
  m4,
  m4_time,
  m4_spline,
  m4_interaction
)

extended_aic
calculate_cindex <- function(model, dataset) {
  
  risk_score <- predict(
    model,
    newdata = dataset,
    type = "lp"
  )
  
  concordance(
    Surv(time, event) ~ risk_score,
    data = dataset,
    reverse = TRUE
  )$concordance
}
bootstrap_validation <- function(
    model, dataset, indices) {
  
  boot_data <- dataset[indices, , drop = FALSE]
  
  boot_model <- coxph(
    formula(model),
    data = boot_data,
    ties = model$method
  )
  
  if (any(!is.finite(coef(boot_model)))) {
    stop("Invalid bootstrap coefficients")
  }
  
  c_train <- calculate_cindex(
    boot_model,
    boot_data
  )
  
  c_test <- calculate_cindex(
    boot_model,
    dataset
  )
  
  return(c_train - c_test)
}
set.seed(123)

B <- 1000

n <- nrow(lung_model)

bootstrap_indices <- replicate(
  B,
  sample.int(n, n, replace = TRUE),
  simplify = FALSE
)

bootstrap_results <- matrix(
  NA_real_,
  nrow = B,
  ncol = length(models)
)

colnames(bootstrap_results) <- names(models)
for (i in seq_len(B)) {
  
  for (j in seq_along(models)) {
    
    bootstrap_results[i, j] <- tryCatch(
      
      bootstrap_validation(
        models[[j]],
        lung_model,
        bootstrap_indices[[i]]
      ),
      
      error = function(e) NA_real_
    )
  }
  
  if (i %% 100 == 0) {
    cat("Completed:", i, "of", B, "\n")
  }
}
colSums(!is.finite(bootstrap_results))

valid_iterations <- apply(
  is.finite(bootstrap_results),
  1,
  all
)

sum(valid_iterations)
mean_optimism <- colMeans(
  bootstrap_results[
    valid_iterations, ,
    drop = FALSE
  ]
)

apparent_cindex <- sapply(
  models,
  calculate_cindex,
  dataset = lung_model
)

validation_results <- data.frame(
  Model = names(models),
  
  Apparent_Cindex = apparent_cindex,
  
  Mean_Optimism = mean_optimism,
  
  Corrected_Cindex =
    apparent_cindex - mean_optimism,
  
  Valid_Iterations = sum(valid_iterations)
)

validation_results
corrected <- setNames(
  validation_results$Corrected_Cindex,
  validation_results$Model
)

incremental_results <- data.frame(
  
  Comparison = c(
    "Adding Patient KPS",
    "Adding Physician KPS",
    "Patient vs Physician KPS",
    "Combined vs ECOG"
  ),
  
  Delta_Cindex = c(
    
    corrected["M4_Combined"] -
      corrected["M2_Physician"],
    
    corrected["M4_Combined"] -
      corrected["M3_Patient"],
    
    corrected["M3_Patient"] -
      corrected["M2_Physician"],
    
    corrected["M4_Combined"] -
      corrected["M1_ECOG"]
  )
)

incremental_results
validation_long <- validation_results %>%
  dplyr::select(
    Model,
    Apparent_Cindex,
    Corrected_Cindex
  ) %>%
  pivot_longer(
    cols = -Model,
    names_to = "Metric",
    values_to = "Cindex"
  )

validation_plot <- ggplot(
  validation_long,
  aes(
    x = Model,
    y = Cindex,
    fill = Metric
  )
) +
  geom_col(
    position = position_dodge(0.8),
    width = 0.7
  ) +
  geom_text(
    aes(label = round(Cindex, 3)),
    position = position_dodge(0.8),
    vjust = -0.5,
    size = 3
  ) +
  scale_fill_manual(
    values = c(
      Apparent_Cindex = "steelblue",
      Corrected_Cindex = "darkorange"
    )
  ) +
  scale_y_continuous(limits = c(0, 1)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(
      angle = 30,
      hjust = 1
    ),
    legend.position = "bottom"
  ) +
  labs(
    title = "Bootstrap Internal Validation",
    x = "Model",
    y = "Concordance Index"
  )

validation_plot
write.csv(
  validation_results,
  "results/tables/Bootstrap_Validation.csv",
  row.names = FALSE
)

write.csv(
  incremental_results,
  "results/tables/Incremental_Cindex.csv",
  row.names = FALSE
)

saveRDS(
  bootstrap_results,
  "data/bootstrap_results.rds"
)
eval_times <- c(90, 180, 365)

risk_scores <- lapply(
  models,
  function(model) {
    predict(
      model,
      newdata = lung_model,
      type = "lp"
    )
  }
)
roc_results <- lapply(
  risk_scores,
  function(score) {
    
    timeROC(
      T = lung_model$time,
      delta = lung_model$event,
      marker = score,
      cause = 1,
      weighting = "marginal",
      times = eval_times,
      iid = TRUE
    )
    
  }
)
auc_table <- purrr::imap_dfr(
  roc_results,
  function(result, model_name) {
    
    data.frame(
      Model = model_name,
      Time = result$times,
      AUC = result$AUC
    )
    
  }
)

auc_wide <- auc_table %>%
  pivot_wider(
    names_from = Time,
    values_from = AUC,
    names_prefix = "Day_"
  )

auc_wide
model_colors <- c(
  "grey40",
  "steelblue",
  "darkorange",
  "darkgreen",
  "purple"
)

plot(
  roc_results[[1]],
  time = 365,
  col = model_colors[1],
  lwd = 2,
  title = FALSE
)

for (i in 2:length(roc_results)) {
  
  plot(
    roc_results[[i]],
    time = 365,
    add = TRUE,
    col = model_colors[i],
    lwd = 2
  )
}

abline(
  a = 0,
  b = 1,
  lty = 2,
  col = "grey"
)

legend(
  "bottomright",
  legend = names(roc_results),
  col = model_colors,
  lwd = 2,
  cex = 0.8
)

title("Time-Dependent ROC Curves at 365 Days")
auc_plot <- ggplot(
  auc_table,
  aes(
    x = Time,
    y = AUC,
    color = Model
  )
) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed"
  ) +
  scale_x_continuous(breaks = eval_times) +
  coord_cartesian(ylim = c(0.5, 1)) +
  theme_minimal() +
  labs(
    title = "Time-Dependent Discrimination",
    x = "Follow-up Time (Days)",
    y = "Time-dependent AUC"
  )

auc_plot
prediction_models <- lapply(
  models,
  function(model) {
    
    coxph(
      formula(model),
      data = lung_model,
      x = TRUE,
      y = TRUE,
      model = TRUE
    )
    
  }
)
performance <- riskRegression::Score(
  object = prediction_models,
  formula = Surv(time, event) ~ 1,
  data = lung_model,
  times = eval_times,
  metrics = c("AUC", "Brier"),
  plots = "calibration",
  conf.int = FALSE,
  cens.method = "ipcw",
  cens.model = "km",
  null.model = TRUE
)
brier_results <- as.data.frame(
  performance$Brier$score
)

brier_results

score_auc <- as.data.frame(
  performance$AUC$score
)

score_auc
riskRegression::plotCalibration(
  performance,
  models = "M1_ECOG",
  times = 365
)
riskRegression::plotCalibration(
  performance,
  models = c(
    "M1_ECOG",
    "M3_Patient",
    "M4_Combined"
  ),
  times = 365
)
write.csv(
  auc_wide,
  "results/tables/Time_Dependent_AUC.csv",
  row.names = FALSE
)

write.csv(
  brier_results,
  "results/tables/Brier_Scores.csv",
  row.names = FALSE
)
final_model <- m1

lung_risk <- lung_model %>%
  mutate(
    risk_score = predict(
      final_model,
      newdata = lung_model,
      type = "lp"
    )
  )

summary(lung_risk$risk_score)
risk_cutoffs <- quantile(
  lung_risk$risk_score,
  probs = c(1/3, 2/3)
)

risk_cutoffs

lung_risk <- lung_risk %>%
  mutate(
    risk_group = cut(
      risk_score,
      breaks = c(
        -Inf,
        risk_cutoffs[1],
        risk_cutoffs[2],
        Inf
      ),
      labels = c(
        "Low Risk",
        "Intermediate Risk",
        "High Risk"
      ),
      include.lowest = TRUE
    )
  )

table(lung_risk$risk_group)
km_risk <- survfit(
  Surv(time, event) ~ risk_group,
  data = lung_risk
)

print(km_risk)

risk_km_plot <- ggsurvplot(
  km_risk,
  data = lung_risk,
  risk.table = TRUE,
  pval = TRUE,
  conf.int = TRUE,
  palette = c(
    "#2E8B57",
    "#E69F00",
    "#D55E00"
  ),
  title = "Survival by Prognostic Risk Group",
  xlab = "Follow-up Time (Days)",
  ylab = "Overall Survival Probability",
  legend.title = "Risk Group",
  ggtheme = theme_minimal()
)

risk_km_plot
risk_logrank <- survdiff(
  Surv(time, event) ~ risk_group,
  data = lung_risk
)

risk_pvalue <- pchisq(
  risk_logrank$chisq,
  df = length(risk_logrank$n) - 1,
  lower.tail = FALSE
)

risk_pvalue
median_survival <- surv_median(km_risk)

median_survival

risk_survival <- summary(
  km_risk,
  times = c(90, 180, 365)
)

risk_survival_table <- data.frame(
  Group = risk_survival$strata,
  Time = risk_survival$time,
  At_Risk = risk_survival$n.risk,
  Survival = risk_survival$surv,
  Lower_CI = risk_survival$lower,
  Upper_CI = risk_survival$upper
)

risk_survival_table
new_patients <- data.frame(
  age = c(50, 63, 75),
  
  sex_group = factor(
    c("Female", "Male", "Male"),
    levels = levels(lung_model$sex_group)
  ),
  
  ph.ecog = c(0, 1, 2)
)

individual_survival <- survfit(
  final_model,
  newdata = new_patients
)

predicted_survival <- summary(
  individual_survival,
  times = c(90, 180, 365)
)

prediction_table <- data.frame(
  Time = predicted_survival$time,
  Patient_A = predicted_survival$surv[, 1],
  Patient_B = predicted_survival$surv[, 2],
  Patient_C = predicted_survival$surv[, 3]
)

prediction_table
profile_surv <- as.matrix(
  individual_survival$surv
)

colnames(profile_surv) <- c(
  "Patient A",
  "Patient B",
  "Patient C"
)

profile_data <- data.frame(
  Time = c(0, individual_survival$time),
  rbind(rep(1, 3), profile_surv),
  check.names = FALSE
) %>%
  pivot_longer(
    -Time,
    names_to = "Patient",
    values_to = "Survival"
  )

individual_plot <- ggplot(
  profile_data,
  aes(Time, Survival, color = Patient)
) +
  geom_step(linewidth = 1) +
  theme_minimal() +
  labs(
    title = "Individual Predicted Survival Curves",
    x = "Follow-up Time (Days)",
    y = "Predicted Survival Probability"
  )

individual_plot
save(
  lung,
  lung_model,
  models,
  model_comparison,
  bootstrap_results,
  validation_results,
  auc_wide,
  brier_results,
  file = "Lung_Biostats_Workspace.RData"
)
table(lung_risk$risk_group)

risk_pvalue

median_survival

risk_survival_table

prediction_table
write.csv(
  median_survival,
  "results/tables/Risk_Group_Median_Survival.csv",
  row.names = FALSE
)

write.csv(
  risk_survival_table,
  "results/tables/Risk_Group_Survival.csv",
  row.names = FALSE
)

write.csv(
  prediction_table,
  "results/tables/Individual_Predictions.csv",
  row.names = FALSE
)
png(
  "results/figures/Risk_Stratification_KM.png",
  width = 2700,
  height = 2400,
  res = 300
)

print(risk_km_plot)

dev.off()
ggsave(
  "results/figures/Individual_Survival.png",
  plot = individual_plot,
  width = 9,
  height = 6,
  dpi = 300
)
save.image(
  file = "Lung_Biostats_Final.RData"
)
backup_folder <- path.expand("~/Lung_Biostats_Backup")

dir.create(
  backup_folder,
  showWarnings = FALSE
)

script_code <- rstudioapi::getSourceEditorContext()$contents

writeLines(
  script_code,
  file.path(backup_folder, "Lung_Cancer_Analysis.R")
)

