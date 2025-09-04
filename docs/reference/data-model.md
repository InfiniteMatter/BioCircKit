
# Data model

## Common circRNA key
`ChrPos = "<chr> <start>-<end>"`, `Strand = +|-`

## CAT `.GTab` columns (core)
`ChrPos, ENST, ENSG, GeneSymbol, ExonN, ExonM, Gene_M_N, CCDS, ExonLength, ENSE, Strand, ExonBgn, ExonEnd, up_offset, dn_offset, rankJCTOffset, rankCCDS, rankExonNum, Sum-of-Rank`

Standardize these across modules to enable clean joins.
