# Oomycete stratification analysis

This repository contains R scripts and input data used to analyze oomycete metabarcoding data from a stratified freshwater lake.

The analyses examine how water-column structure, depth, habitat type, environmental conditions, and particle-related variables are associated with oomycete diversity and community composition.

## Repository structure

```text
.
├── scripts/
│   ├── alpha_diversity.R
│   ├── beta_diversity.R
│   ├── gradient_rinko.R
│   ├── gradient_uvp6.R
│   ├── iNEXT.R
│   ├── relative_abundance.R
│   ├── seq_reads.R
│   ├── spearman_correlation.R
│   └── taxonomic_composition.R
├── data/
│   ├── otu_table.tsv
│   ├── otu_taxonomy.tsv
│   ├── sample_metadata.tsv
│   ├── sample_metadata - Copy.tsv
│   ├── rinko data for all dates.xlsx
│   └── UVP6_metadata_revised_wide.csv
└── README.md
```

## Data files

The `data/` folder contains the input files required to run the analyses.

| File |
|---|
| `otu_table.tsv` |
| `otu_taxonomy.tsv` |
| `sample_metadata.tsv` |
| `sample_metadata - Copy.tsv` |
| `rinko data for all dates.xlsx` |
| `UVP6_metadata_revised_wide.csv` |

## Scripts

The `scripts/` folder contains the R scripts used for the analyses.

| Script |
|---|
| `alpha_diversity.R` |
| `beta_diversity.R` |
| `gradient_rinko.R` |
| `gradient_uvp6.R` |
| `iNEXT.R` |
| `relative_abundance.R` |
| `seq_reads.R` |
| `spearman_correlation.R` |
| `taxonomic_composition.R` |

## Software

Analyses were conducted in R.

Main R packages used include:

- `tidyverse`
- `vegan`
- `ggplot2`
- `patchwork`
- `iNEXT`
- `readxl`
- `readr`
- `lubridate`
- `multcompView`
- `PerformanceAnalytics`
- `pairwiseAdonis`
- `ggnewscale`
- `ggrepel`
- `ggtext`
- `colorspace`

## Notes on file paths

The scripts should be run from the main repository folder.

Recommended relative paths are:

```r
otu_path   <- "data/otu_table.tsv"
tax_path   <- "data/otu_taxonomy.tsv"
meta_path  <- "data/sample_metadata.tsv"
meta_path2 <- "data/sample_metadata - Copy.tsv"
rinko_path <- "data/rinko data for all dates.xlsx"
uvp_path   <- "data/UVP6_metadata_revised_wide.csv"
```

## Contact

Hossein Masigol  
Bermuda Institute of Ocean Sciences  
hmasigol@asu.edu