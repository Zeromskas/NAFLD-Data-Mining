# Baseline clinical information and the benefit of model complexity in NAFLD mortality prediction

Code for the Data Mining course project by **Albert Kušlevič**, **Pranas Žeromskas**, **Gabrielė Skirmantaitė** and **Vygintas Bartusevičius**.

The project asks whether more complex survival models, such as a Cox model with splines and a random survival forest, predict five-year mortality better than a linear Cox model in patients with non-alcoholic fatty liver disease (NAFLD). It also examines whether their advantage grows when more baseline clinical information is available.

## Data

The data are the `nafld1`, `nafld2` and `nafld3` tables from the R package [`survival`](https://CRAN.R-project.org/package=survival): a 90% random sample of the Olmsted County NAFLD cohort (Allen et al., *Hepatology* 2018). They are loaded with `data(nafld, package = "survival")`, so nothing has to be downloaded. The tables are also described on [Kaggle](https://www.kaggle.com/datasets/utkarshx27/non-alcohol-fatty-liver-disease/data).

## Code

`eda.R` contains the exploratory data analysis (Section 2 of the paper):

- builds the analysis sample (3,015 NAFLD cases with recorded BMI);
- summarises baseline characteristics, follow-up and censoring;
- counts how many patients have `nafld2` measurements before study entry (to justify not using them as predictors);
- estimates five-year mortality by age, sex, BMI and number of metabolic conditions and saves Figure 1 as `figures/mortality.pdf`.

`models.R` contains the models (Sections 3 and 4 of the paper):

- fits a linear Cox model, a Cox model with splines and a random survival forest with three predictor sets (age and sex; + BMI; + diabetes, hypertension and dyslipidaemia);
- evaluates all nine combinations on the same 10 × 5-fold cross-validation splits, with all tuning done inside the training folds;
