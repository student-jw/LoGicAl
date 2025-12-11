
# LoGicAl

## Local ancestry and genotype calling uncertainty-aware ancestry-specific allele frequency estimation from admixed samples

![](man/figures/logical-schematic.png)

Implementing the LoGicAl algorithm for estimating ancestry-specific
allele frequencies from admixed samples using a squared iterative method
for accelerating EM algorithm (SQUAREM), simultaneously adjusting for
uncertainty from upstream local ancestry calling and genotype calling.
Alternative implementations further leverage phasing information.

## Installation

You can install the development version of `LoGicAl` from GitHub

``` r
# install.packages("devtools")
devtools::install_github("student-jw/LoGicAl")
```

## Citation

> Wang, Jiongming and Zöllner, Sebastian (2025). *LoGicAl: Local
> ancestry and genotype calling uncertainty-aware ancestry-specific
> allele frequency estimation from admixed samples*. Preprint available
> at: <https://doi.org/10.1101/2025.07.01.662683>
