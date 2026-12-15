# DHK Genetic Sex Determination

## Overview

This repository contains an R script for visualizing genetic sex
determination based on the relative representation of sequencing reads
mapped to the X and Y chromosomes.

The script uses the ratios of observed to expected sequencing reads on
the X and Y chromosomes (`Kx` and `Ky`) to distinguish genetically
female and male individuals.

The scatter plot provides a visual representation of genetic sex
assignments, sequencing depth, and the distribution of individuals
within each genetic sex group.

## Requirements

-   R (version 4.0 or later recommended)
-   [ggplot2](https://ggplot2.tidyverse.org/)

Install the required R package:

``` r
install.packages("ggplot2")
```

## Input Data

The input file is a CSV file named `DHK-Sex.csv`.

The dataset must contain the following columns:

  -----------------------------------------------------------------------
  Column                              Description
  ----------------------------------- -----------------------------------
  `Kx`                                Observed-to-expected ratio of
                                      sequencing reads mapped to the X
                                      chromosome

  `Ky`                                Observed-to-expected ratio of
                                      sequencing reads mapped to the Y
                                      chromosome

  `Genetic_Sex`                       Genetically inferred sex (`Female`,
                                      `Male`, or `Male?`)

  `size`                              Variable used to represent total
                                      sequencing read counts
  -----------------------------------------------------------------------

### Genetic Sex Categories

-   `Female`: Genetically female individuals.
-   `Male`: Genetically male individuals.
-   `Male?`: Individuals with uncertain or tentative genetic sex
    assignments.

## Visualization

The script generates a scatter plot with the following features:

1.  **Scatter plot:** `Kx` and `Ky` values are used to visualize the
    genetic sex distribution of individuals.
2.  **Point shapes:** Different shapes represent genetically female and
    male individuals.
3.  **Point colors:** Female individuals are shown in red, male
    individuals in blue, and individuals with uncertain sex assignments
    in grey.
4.  **95% confidence ellipses:** Normal distribution-based confidence
    ellipses are calculated separately for female and male individuals.
5.  **Point sizes:** Point sizes represent total sequencing read counts.
6.  **Plot styling:** A minimal theme with a black panel border,
    customized axis ticks, and an internal legend is applied.

## Usage

1.  Clone or download this repository.
2.  Place `DHK-Sex.csv` in the working directory.
3.  Open `DHK_Genetic_Sex_Plot.R` in R or RStudio.
4.  Set the working directory to the directory containing the input CSV
    file.
5.  Run the script to generate the scatter plot.

``` r
setwd("/path/to/your/project")
source("DHK_Genetic_Sex_Plot.R")
```

## Output

The script generates a scatter plot displaying the distribution of
individuals according to their X- and Y-chromosome sequencing read
ratios.

The plot is displayed in the R graphics device. No output image file is
automatically saved by the current script.

## Software

-   R
-   ggplot2

## Repository Structure

``` text
DHK-Genetic-Sex/
├── DHK_Genetic_Sex_Plot.R
├── DHK-Sex.csv
└── README.md
```

## Citation

If you use this script in your research, please cite the associated
research publication:

\[Insert the relevant publication citation here.\]

## License

Please contact the repository owner for permission before redistributing
or reusing the code in other projects.
