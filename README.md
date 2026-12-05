# Methods for Handling Multiple Outcomes in Health Data

This is our MSc Health Data Science research project at the University of Galway, by Sivakamakshi Muthu Kumarasamy and Shivadarshini Sreekanth. Clinical trials usually look at one outcome at a time. We compared that with methods that look at survival and disease progression together.

## What we did

- Used data from the SECOMBIT trial: 209 patients with advanced melanoma in 3 treatment arms. The arms got the same two treatments in a different order.
- Compared overall survival and progression-free survival with Kaplan-Meier curves, log-rank tests and Cox models.
- Applied the win ratio, which compares patients on death first and progression second.
- Applied net benefit (BuyseTest) and a multi-state model that follows patients from stable disease to progression to death.
- Wrote the report in R Markdown.

## Results

- Progression-free survival differed between the arms (log-rank p = 0.021). Overall survival did not.
- The win ratio for arm C vs arm A was 1.59 (95% CI 1.00 to 2.52, p = 0.050).
- In the multi-state model, arms B and C both had a lower rate of moving from stable disease to progression (HR 0.56 and 0.59).
- No patient died before progressing, so the combined endpoint gave the same answer as progression-free survival.

![Progression-free survival](readme_figures/km_pfs.png)
![Win ratio](readme_figures/win_ratio_forest.png)

## Tools

R, survival, survminer, WinRatio, BuyseTest, msm, tidyverse, R Markdown

## How to run

Open `MSc-Research-project-.Rproj` in RStudio, install the packages above, and knit `Report.Rmd`. You need LaTeX installed, for example with `tinytex::install_tinytex()`.

## Notes

- The sample is small and the JAK and TMB data are missing for about 60% of patients, so the adjusted models use fewer patients.
- None of the win ratio results were clearly significant, so they show trends rather than proof.
