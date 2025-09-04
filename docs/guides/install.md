
# Installation

## Script mode (quick)
- Requires **R >= 4.1**
- Install packages (example):
```r
install.packages("data.table")
if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
BiocManager::install(c("GenomicRanges","rtracklayer","Biostrings","Rsamtools"))
```

## Package mode (recommended later)
- Install `devtools` and then:
```r
devtools::install_github("<your-username>/BioCircKit")
```
(Once the package repo is ready)
