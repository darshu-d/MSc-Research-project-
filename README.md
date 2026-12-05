# Methods for Handling Multiple Outcomes in Health Data

MSc Health Data Science research project, School of Mathematical and Statistical Sciences, University of Galway.

**Authors:** Sivakamakshi Muthu Kumarasamy and Shivadarshini Sreekanth

Clinical trials often measure several outcomes, such as death and disease progression. They are usually analysed one at a time or merged into a composite endpoint. This project compares those standard approaches with three methods that use the outcomes together:

- the **win ratio**, which ranks outcomes by clinical importance;
- **net benefit** (generalised pairwise comparisons);
- **multi-state models**, which follow patients from stable disease to progression to death.

📄 [Full report (PDF)](Report.pdf) · 🖼️ [Poster (PDF)](MSc_poster_template.pdf)

## Data: the SECOMBIT trial

The data come from SECOMBIT, a randomised phase II trial in **209 patients with metastatic BRAF V600-mutated melanoma** (69 / 71 / 69 per arm). All three arms used the same two treatments in a different order:

| Arm | First | Then |
|---|---|---|
| A | Encorafenib + binimetinib (targeted therapy) | Ipilimumab + nivolumab (immunotherapy) after progression |
| B | Ipilimumab + nivolumab | Encorafenib + binimetinib after progression |
| C | Encorafenib + binimetinib for 8 weeks ("sandwich") | Ipilimumab + nivolumab until progression, then encorafenib + binimetinib |

- **Endpoints:** overall survival (OS) and progression-free survival (PFS).
- **Covariates:** number of metastatic sites, LDH, tumour mutational burden (TMB) and JAK mutation.
- **Missing data:** TMB and JAK are missing for about 60% of patients, so adjusted models use complete cases.

## Key results

| Method | Result |
|---|---|
| Kaplan-Meier, log-rank | PFS differs between arms (**p = 0.021**). OS does not (p ≈ 0.25). |
| Cox model, PFS (adjusted) | Arm B vs A HR 0.73 (0.30–1.77). JAK mutation HR 0.41 (0.16–1.03, p = 0.057). The crude arm effects (B: HR 0.58, p = 0.019) disappear after adjustment. |
| Proportional hazards check | Schoenfeld residuals show the assumption is violated for PFS, so a single hazard ratio is misleading. |
| **Win ratio** (OS first, then PFS) | C vs A **1.59 (1.00–2.52), p = 0.050**. B vs A 1.49 (0.93–2.40), p = 0.100. C vs B 1.06 (0.61–1.84). |
| **Net benefit** (BuyseTest) | B vs A **+0.22, p = 0.031**. C vs A +0.20, p = 0.050. |
| **Multi-state model** (msm) | Stable → progression: Arm B HR **0.56 (0.35–0.88)**, Arm C HR **0.59 (0.38–0.92)** vs Arm A. Progression → death: no clear difference. |

**Main findings:**

- Starting with immunotherapy (Arm B), or switching to it early (Arm C), delays progression.
- That benefit only shows up clearly in the methods that use both outcomes together, or that separate the transitions.
- The composite endpoint added nothing over PFS, because no patient died before progressing.

| Progression-free survival | Win ratio |
|---|---|
| ![KM PFS](readme_figures/km_pfs.png) | ![Win ratio forest plot](readme_figures/win_ratio_forest.png) |

| Overall survival | Multi-state model |
|---|---|
| ![KM OS](readme_figures/km_os.png) | ![MSM state occupation](readme_figures/msm_state_occupation.png) |

## Files

| File | What it is |
|---|---|
| `Secombit data.csv` | Trial data (209 patients) |
| `Report.Rmd` / `Report.pdf` | Full report: data preparation, logistic regression, Kaplan-Meier, Cox, win ratio, net benefit, multi-state model |
| `SECOMBIT.Rmd` | Data exploration |
| `SECOMBIT_Advanced.Rmd` | Advanced analysis notebook |
| `secombit.R`, `tables.R` | Data cleaning, survival analysis and baseline tables |
| `wr_msm.R` | Win ratio, net benefit and multi-state model |
| `MSc_poster_template.Rmd` / `.pdf` | Conference-style poster (posterdown) |
| `references.bib`, `vancouver.csl` | References and citation style |

## How to run

Open `MSc-Research-project-.Rproj` in RStudio, install the packages and knit `Report.Rmd` (needs LaTeX, e.g. `tinytex::install_tinytex()`):

```r
install.packages(c("tidyverse", "survival", "survminer", "msm", "WinRatio", "BuyseTest",
                   "tableone", "table1", "kableExtra", "broom", "posterdown"))
rmarkdown::render("Report.Rmd")
```

## Reference

Ascierto PA et al. Sequencing of ipilimumab plus nivolumab and encorafenib plus binimetinib for untreated BRAF-mutated metastatic melanoma (SECOMBIT): a randomized, three-arm, open-label phase II trial. *J Clin Oncol* 2023; 41(2): 212–221.

## Tools

R · survival · survminer · WinRatio · BuyseTest · msm · tidyverse · tableone · kableExtra · R Markdown (LaTeX) · posterdown
