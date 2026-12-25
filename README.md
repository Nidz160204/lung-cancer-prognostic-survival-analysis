# Lung Cancer Prognostic Survival Analysis

## Comparative Prognostic Value of Physician- and Patient-Rated Performance Status in Lung Cancer

**Author:** Nidhi Shah  
**Domain:** Biostatistics | Clinical Data Science | Survival Analysis  
**Programming Language:** R  
**Project Type:** Independent Research Portfolio

---

## 1. Project Overview

This project investigates the prognostic significance of demographic and clinical performance measures in patients with advanced lung cancer.

The primary objective is to determine whether patient-rated Karnofsky Performance Status (KPS) provides additional prognostic information beyond physician-rated assessments.

Five Cox proportional hazards regression models were developed and compared using statistical model fit, discrimination, bootstrap internal validation, time-dependent ROC analysis, calibration and Brier scores.

An exploratory risk stratification framework was developed using the selected prognostic model.

---

## 2. Research Objectives

- Investigate survival differences between male and female lung cancer patients.
- Evaluate the prognostic significance of clinical performance scores.
- Assess correlation and agreement between physician- and patient-rated KPS.
- Compare five clinical prognostic models.
- Investigate time-varying effects and nonlinear associations.
- Assess model optimism using bootstrap internal validation.
- Evaluate time-dependent predictive performance.
- Develop an exploratory patient risk stratification framework.

---

## 3. Dataset Description

The analysis uses the publicly available `lung` dataset from the R `survival` package, containing clinical survival information from the North Central Cancer Treatment Group.

| Parameter | Value |
|---|---:|
| Original cohort | 228 patients |
| Observed deaths | 165 |
| Censored observations | 63 |
| Male patients | 138 |
| Female patients | 90 |
| Median age | 63 years |
| Age IQR | 56–69 years |
| Complete-case cohort | 223 patients |
| Complete-case deaths | 160 |
| Cohort retention | 97.81% |

### Clinical Variables

| Variable | Description |
|---|---|
| time | Survival or follow-up time in days |
| event | Death = 1; censored = 0 |
| age | Patient age |
| sex_group | Male or female |
| ph.ecog | Physician-rated ECOG performance status |
| ph.karno | Physician-rated Karnofsky score |
| pat.karno | Patient-rated Karnofsky score |
| meal.cal | Meal calorie intake |
| wt.loss | Weight loss |

Dataset documentation: [R survival package](https://cran.r-project.org/package=survival)

The original dataset can be accessed using:

```r
library(survival)
lung <- survival::lung
```

---

## 4. Analytical Workflow

```mermaid
flowchart TD
    A["Clinical Dataset: 228 Patients"] --> B["Data Cleaning and Missing Data Analysis"]
    B --> C["Baseline Clinical Characteristics"]
    C --> D["Kaplan-Meier and Log-Rank Analysis"]
    D --> E["Correlation and Bland-Altman Analysis"]
    E --> F["Common Modelling Cohort: 223 Patients"]
    F --> G["Five Comparative Cox Regression Models"]
    G --> H["PH Assumptions and Multicollinearity"]
    H --> I["Time-Varying Effects and Interaction Analysis"]
    I --> J["Bootstrap Internal Validation: 1,000 Iterations"]
    J --> K["Time-Dependent AUC, Brier Scores and Calibration"]
    K --> L["Model Selection and Risk Stratification"]
```

---

## 5. Statistical Methodology

### Exploratory Data Analysis

- Descriptive statistics
- Missing data assessment
- Complete-case cohort preparation
- Baseline clinical characteristics

### Survival Analysis

- Kaplan–Meier survival estimation
- Log-rank hypothesis testing
- Univariate Cox regression
- Multivariable Cox regression
- Hazard ratios and 95% confidence intervals

### Advanced Biostatistical Analysis

- Spearman rank correlation
- Bland–Altman agreement analysis
- Variance Inflation Factor (VIF)
- Schoenfeld residual diagnostics
- Time-varying Cox regression
- Natural cubic splines
- Statistical interaction analysis

### Model Validation and Evaluation

- Akaike Information Criterion (AIC)
- Bayesian Information Criterion (BIC)
- Likelihood ratio tests
- Concordance index
- Bootstrap optimism correction
- Time-dependent ROC and AUC
- IPCW Brier scores
- Calibration curves
- Prognostic risk stratification

---

## 6. Results

### 6.1 Missing Data Analysis

Missing values were assessed before model development. A common complete-case cohort was established to ensure fair comparisons across all five prognostic models.

![Missing data analysis](results/figures/Missing_Data_Plot.png)

### 6.2 Survival Analysis by Sex

Kaplan–Meier analysis demonstrated a statistically significant difference in survival between male and female patients.

**Log-rank p-value: 0.001311**

In the initial multivariable Cox model, female sex was associated with a lower mortality hazard after adjustment for age and ECOG performance status.

| Variable | Hazard Ratio | 95% CI | P-value |
|---|---:|---|---:|
| Female sex | 0.575 | 0.414–0.799 | 0.000986 |
| Age | 1.011 | 0.993–1.030 | 0.232 |
| ECOG | 1.590 | 1.273–1.986 | 0.0000445 |

This initial adjusted analysis included 227 complete observations.

![Kaplan-Meier survival analysis by sex](results/figures/Kaplan_Meier_by_Sex.png)

---

### 6.3 Performance Score Correlation and Agreement

| Clinical Comparison | Spearman Correlation |
|---|---:|
| ECOG vs Physician KPS | -0.81 |
| ECOG vs Patient KPS | -0.49 |
| Physician KPS vs Patient KPS | +0.49 |

Physician-rated ECOG and Karnofsky scores demonstrated a strong negative correlation, consistent with their opposite scoring directions.

Physician- and patient-rated Karnofsky scores showed moderate positive correlation. Bland–Altman analysis revealed relatively small average bias but wide limits of agreement, suggesting substantial differences between individual assessments.

![Performance score correlation](results/figures/Performance_Correlation.png)

![Bland-Altman agreement analysis](results/figures/Bland_Altman_Karnofsky.png)

---

### 6.4 Comparative Prognostic Models

All five models were constructed using the same 223 patients and 160 observed deaths.

| Model | Predictors |
|---|---|
| M0 | Age + Sex |
| M1 | Age + Sex + ECOG |
| M2 | Age + Sex + Physician KPS |
| M3 | Age + Sex + Patient KPS |
| M4 | Age + Sex + Physician KPS + Patient KPS |

Karnofsky scores were rescaled to estimate hazard ratios per 10-point increase.

### Model Comparison

| Model | AIC | BIC | Apparent C-index |
|---|---:|---:|---:|
| M0 Baseline | 1437.069 | 1443.219 | 0.5983 |
| M1 ECOG | **1423.198** | **1432.424** | 0.6354 |
| M2 Physician | 1434.924 | 1444.149 | 0.6309 |
| M3 Patient | 1428.639 | 1437.865 | 0.6366 |
| M4 Combined | 1430.349 | 1442.650 | **0.6417** |

![AIC comparison](results/figures/AIC_Comparison.png)

![Concordance comparison](results/figures/Cindex_Comparison.png)

Adding patient-rated KPS to the physician-rated KPS model improved model fit (likelihood ratio test p = 0.01035).

Conversely, adding physician-rated KPS to the patient-rated model did not demonstrate a statistically significant improvement (p = 0.5904).

These comparisons suggest that patient-rated functional status may contain complementary prognostic information, although proportional hazards concerns warrant cautious interpretation.

---

### 6.5 Model Diagnostics and Advanced Cox Regression

Variance Inflation Factors ranged from 1.003 to 1.412, indicating no substantial multicollinearity among the included predictors.

Proportional hazards testing identified potential violations for Karnofsky performance scores. An extended Cox model incorporating log-time interactions was therefore investigated.

| Extended Analysis | Likelihood Ratio P-value |
|---|---:|
| Time-varying coefficients | 0.2144 |
| Nonlinear age effect | 0.5073 |
| Sex × Patient KPS interaction | 0.9239 |

The extended model specifications did not demonstrate clear improvements in model fit.

The original proportional hazards concerns in the KPS models remain a limitation.

![Time-varying prognostic effects](results/figures/Time_Varying_HR.png)

---

### 6.6 Bootstrap Internal Validation

Internal validation was performed using 1,000 bootstrap samples for each model, resulting in 5,000 bootstrap model fits with no recorded failed iterations.

| Model | Apparent C-index | Mean Optimism | Corrected C-index |
|---|---:|---:|---:|
| M0 Baseline | 0.5983 | 0.0049 | 0.5934 |
| M1 ECOG | 0.6354 | 0.0096 | 0.6258 |
| M2 Physician | 0.6309 | 0.0106 | 0.6203 |
| M3 Patient | 0.6366 | 0.0087 | 0.6278 |
| M4 Combined | 0.6417 | 0.0138 | 0.6279 |

![Bootstrap validation](results/figures/Bootstrap_Validation.png)

After optimism correction, the patient-rated and combined Karnofsky models demonstrated almost identical discrimination.

All performance-status models demonstrated modest validated discrimination.

---

### 6.7 Time-Dependent Predictive Performance

| Model | 90-Day AUC | 180-Day AUC | 365-Day AUC |
|---|---:|---:|---:|
| M0 Baseline | 0.668 | 0.635 | 0.597 |
| M1 ECOG | 0.655 | 0.688 | 0.642 |
| M2 Physician | 0.665 | 0.686 | 0.629 |
| M3 Patient | 0.633 | 0.688 | 0.630 |
| M4 Combined | 0.635 | 0.695 | 0.636 |

![Time-dependent AUC](results/figures/Time_Dependent_AUC.png)

### Brier Score Comparison

| Model | Day 90 | Day 180 | Day 365 |
|---|---:|---:|---:|
| Null model | 0.0995 | 0.1955 | 0.2434 |
| M0 Baseline | 0.0970 | 0.1878 | 0.2380 |
| M1 ECOG | **0.0956** | **0.1764** | **0.2277** |
| M2 Physician | 0.0966 | 0.1821 | 0.2331 |
| M3 Patient | 0.0970 | 0.1795 | 0.2314 |
| M4 Combined | 0.0969 | 0.1786 | 0.2306 |

The ECOG model achieved the lowest apparent Brier score across all three follow-up times.

AUC, Brier scores and calibration were evaluated on the development cohort and should be interpreted as apparent performance estimates.

---

### 6.8 Final Model Selection

The ECOG-based model (M1) was selected as the leading candidate for exploratory survival prediction because of:

- Lowest AIC and BIC.
- Lowest apparent Brier scores at all evaluated time points.
- Favourable proportional hazards diagnostics.
- Parsimonious model structure.
- Comparable optimism-corrected discrimination.

---

### 6.9 Prognostic Risk Stratification

Patients were classified into three exploratory risk groups using tertiles of the ECOG model linear predictor.

| Risk Group | Patients |
|---|---:|
| Low risk | 77 |
| Intermediate risk | 76 |
| High risk | 70 |

**Log-rank p-value < 0.0001**

![Survival by prognostic risk group](results/figures/Risk_Stratification_KM.png)

These survival differences were evaluated in the same cohort used for model development and do not constitute independent validation.

---

### 6.10 Individual Survival Predictions

Survival probabilities were estimated for three hypothetical patient profiles differing in age, sex and ECOG performance status.

![Individual survival predictions](results/figures/Individual_Survival.png)

These predictions demonstrate the functionality of the fitted model and are not intended for clinical use.

---

## 7. Key Findings

- Patient-rated KPS provided additional prognostic information beyond physician-rated KPS in the fitted model comparison.
- The improvement in validated discrimination from combining both Karnofsky scores was small.
- The ECOG model demonstrated the most favourable overall balance of model fit, predictive performance and simplicity.
- Bootstrap validation revealed modest discrimination and some degree of optimism.
- Exploratory risk stratification demonstrated differences in survival across the three risk groups.

---

## 8. Technologies and R Packages

- R and RStudio
- survival
- survminer
- tidyverse
- ggplot2
- broom
- gtsummary
- gt
- naniar
- corrplot
- car
- splines
- timeROC
- riskRegression
- prodlim

---

## 9. Repository Structure

```text
lung-cancer-prognostic-survival-analysis/
├── data/
│   ├── lung_clinical.csv
│   └── lung_model.csv
├── results/
│   ├── figures/
│   └── tables/
├── Lung_Cancer_Analysis.R
├── README.md
├── LICENSE
└── .gitignore
```

---

## 10. Reproducing the Analysis

1. Clone or download this repository.
2. Open the repository directory in RStudio.
3. Install the required R packages.
4. Open `Lung_Cancer_Analysis.R`.
5. Run the analytical sections sequentially.
6. Review the generated statistical tables and figures.

The bootstrap procedure uses a fixed random seed of 123 to support reproducibility.

---

## 11. Limitations

- Relatively small historical clinical dataset.
- Limited demographic and clinical predictors.
- Potential selection bias associated with complete-case analysis.
- Unresolved proportional hazards concerns in the Karnofsky models.
- Modest optimism-corrected predictive discrimination.
- Bootstrap validation of fixed model specifications rather than the entire model-selection procedure.
- Absence of independent external validation.
- Apparent AUC, Brier score and calibration estimates.
- Exploratory, data-derived risk group thresholds.

---

## 12. Conclusion

This study demonstrates the application of advanced biostatistical techniques to clinical survival data. Patient-rated performance status showed complementary prognostic information beyond physician-rated Karnofsky assessments, although the incremental predictive improvement was limited.

The ECOG-based model provided a favourable balance of parsimony, statistical fit and apparent predictive accuracy.

The project provides a research-oriented framework for clinical prognostic modelling, model diagnostics, internal validation and survival risk stratification.

---

## 13. References and Data Attribution

- R `survival` package — NCCTG Lung Cancer Dataset.
- Kaplan–Meier survival estimation.
- Cox proportional hazards regression methodology.
- R package documentation for `survminer`, `timeROC` and `riskRegression`.

---

## Author

**Nidhi Shah**

B.Tech Biotechnology (Genetic Engineering)

Research interests: Bioinformatics, Biostatistics, Computational Biology and Precision Medicine.

---

## License and Disclaimer

The project code is distributed under the MIT License.

The source dataset retains its original attribution and applicable terms.

This project is intended for educational and research portfolio purposes. The developed models have not been externally or clinically validated and should not be used for patient management.
