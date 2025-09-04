
# Quickstart

## CAT (Annotate)
```bash
Rscript bin/cat.R input.ciri ref/annot.gtf --genome_fa ref/genome.fa --out out/prefix
```

## ACT (Common Targets)
```bash
Rscript bin/act.R input_circs.tsv ref/miRNA_targets.tsv --out out/act
```

## circORFfinder
```bash
Rscript bin/circORFfinder.R input_circs.tsv --min_orf 30 --out out/orfs
```

## circVIS
```bash
Rscript bin/circVIS.R input_annotations.tsv --mode exonmap --out figs/
```
