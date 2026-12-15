# Carbon and Nitrogen Stable Isotope Analysis

This repository contains R scripts for visualizing and comparing carbon and nitrogen stable isotope values (δ¹³C and δ¹⁵N) across sex, age, and social-status groups in an archaeological population.

The scripts use boxplots and jittered individual data points, with group-specific colors and faceted panels for carbon and nitrogen isotope values. Depending on the comparison, statistical tests include the Wilcoxon rank-sum test and the Kruskal–Wallis test.

## Repository Contents

```text
CN_Isotope_Analysis/
├── README.md
├── 02_sex_differences_CN_isotopes.R
├── 03_age_group_differences_CN_isotopes.R
├── 04_commoner_sex_differences_CN_isotopes.R
├── 05_noble_sex_differences_CN_isotopes.R
├── 06_noble_vs_commoner_CN_isotopes.R
├── 02_CN_male_female.xlsx
├── 03_CN_age_groups.xlsx
├── 04_CN_commoner_male_female.xlsx
├── 05_CN_noble_male_female.xlsx
└── 06_CN_nobles_vs_commoners.xlsx
```

The Excel workbooks are input data and are not included in this code package. Place them in the repository root directory, or edit the file paths in the scripts if you store them elsewhere.

## Requirements

- R (recommended: R 4.0 or later)
- `ggplot2`
- `ggpubr`
- `tidyr`
- `dplyr`
- `readxl`

Install the required packages in R:

```r
install.packages(c(
  "ggplot2",
  "ggpubr",
  "tidyr",
  "dplyr",
  "readxl"
))
```

## Input Data Format

Each Excel workbook should contain a data table with at least the following columns:

| Column | Description |
|---|---|
| `group` | Group assignment used for plotting and statistical comparisons |
| `C` | Carbon stable isotope values (δ¹³C) |
| `N` | Nitrogen stable isotope values (δ¹⁵N) |

The `group` values must match the group labels used in the corresponding script.

### Expected group labels

| Script | Expected values in `group` |
|---|---|
| `02_sex_differences_CN_isotopes.R` | `Male`, `Female` |
| `03_age_group_differences_CN_isotopes.R` | `adolescent`, `young adults`, `middle adults`, `old adults` |
| `04_commoner_sex_differences_CN_isotopes.R` | `Commoner_Male`, `Commoner_Female` |
| `05_noble_sex_differences_CN_isotopes.R` | `Noble_Male`, `Noble_Female` |
| `06_noble_vs_commoner_CN_isotopes.R` | `Commoners`, `Nobles` |

The column names are case-sensitive. Ensure that the Excel workbooks contain `group`, `C`, and `N` with these exact names.

## Scripts and Analyses

### 1. Sex differences

**Script:** `02_sex_differences_CN_isotopes.R`  
**Input:** `02_CN_male_female.xlsx`

Compares δ¹³C and δ¹⁵N values between male and female individuals. The script performs separate Wilcoxon rank-sum tests for carbon and nitrogen isotope values and generates faceted boxplots with individual observations.

### 2. Age-group differences

**Script:** `03_age_group_differences_CN_isotopes.R`  
**Input:** `03_CN_age_groups.xlsx`

Compares isotope values among four age groups: adolescents, young adults, middle adults, and old adults. The script performs separate Kruskal–Wallis tests for δ¹³C and δ¹⁵N and generates faceted boxplots.

The pairwise comparison code is retained in the script as a commented-out plotting option; it is not activated in the current analysis.

### 3. Sex differences among commoners

**Script:** `04_commoner_sex_differences_CN_isotopes.R`  
**Input:** `04_CN_commoner_male_female.xlsx`

Compares δ¹³C and δ¹⁵N values between male and female commoners using Wilcoxon rank-sum tests and visualizes the distributions with boxplots and individual data points.

### 4. Sex differences among nobles

**Script:** `05_noble_sex_differences_CN_isotopes.R`  
**Input:** `05_CN_noble_male_female.xlsx`

Compares δ¹³C and δ¹⁵N values between male and female nobles using Wilcoxon rank-sum tests and visualizes the distributions with boxplots and individual data points.

### 5. Comparison between nobles and commoners

**Script:** `06_noble_vs_commoner_CN_isotopes.R`  
**Input:** `06_CN_nobles_vs_commoners.xlsx`

Compares carbon and nitrogen stable isotope values between nobles and commoners. The plot includes group-specific boxplots, jittered individual observations, and Wilcoxon rank-sum significance annotations.

## Usage

1. Install R and the required packages.
2. Clone or download this repository.
3. Place the corresponding Excel input files in the repository root directory.
4. Open the relevant `.R` script in RStudio or run it from the repository root.

For example, run an individual script from a terminal:

```bash
Rscript 02_sex_differences_CN_isotopes.R
```

Run the other scripts in the same way:

```bash
Rscript 03_age_group_differences_CN_isotopes.R
Rscript 04_commoner_sex_differences_CN_isotopes.R
Rscript 05_noble_sex_differences_CN_isotopes.R
Rscript 06_noble_vs_commoner_CN_isotopes.R
```

The scripts read the Excel files from the current working directory. Run them from the repository root, or update the input paths if your files are stored in another directory.

## Statistical Notes

- The Wilcoxon rank-sum test is used for the two-group comparisons in scripts 02, 04, and 05.
- The Kruskal–Wallis test is used for the overall comparison among age groups in script 03.
- Script 06 uses `stat_compare_means()` with the Wilcoxon test to annotate the noble–commoner comparison.
- The p-values displayed in the facet labels are explicitly entered in the scripts and are not recalculated automatically when the input data change. Update these label values manually if the underlying statistical results change.
- The scripts retain the statistical procedures, group definitions, p-values, colors, and plotting settings from the supplied source code.

## Reproducibility and Scope

These scripts are intended for the analysis and visualization of archaeological carbon and nitrogen stable isotope data. They do not perform data cleaning, outlier removal, collagen quality assessment, or correction for dietary baselines. Such procedures should be completed and documented separately where required by the research design.

## Author

Jiashuo Zhang

## License

No license is currently specified. Add an appropriate open-source license before permitting reuse, modification, or redistribution of this code.
