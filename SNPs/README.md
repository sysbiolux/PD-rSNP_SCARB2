## PD SNPs

Comparison of our SNPs to:

Fine-mapping of Parkinson’s disease susceptibility loci identifies putative causal variants. Brian M Schilder, Towfique Raj. https://doi.org/10.1093/hmg/ddab294 


Using their SuppData `tables1_ddab294.xlsx`. Check overlap based on rsID:

``` r
libraty(tidyverse)

Schilder_snps <- readxl::read_xlsx(
  "Schilder_tables1_ddab294.xlsx"
)
sneep_254_gwas_p_rsid <- read_tsv(
  "sneep_254_gwas_p_rsid.tsv",
  show_col_types = FALSE
)

Schilder_snps |>
  separate_longer_delim(Consensus.RSID, delim = ',') |>
  # watch out! whitespaces are still around
  mutate(Consensus.RSID = trimws(Consensus.RSID, which = "both")) |>
  inner_join(
    sneep_254_gwas_p_rsid,
    by = join_by(Consensus.RSID == name)
  ) -> Schilder_common_snps

semi_join(
  sneep_254_gwas_p_rsid,
  Schilder_common_snps,
  by = join_by(name == Consensus.RSID)
) |>
  arrange(chr, start) |>
  write_tsv(
    "sneep_254_gwas_p_rsid_5_common_Schilder.tsv"
  )
```

Based on Consensus.RSID, 5 are common