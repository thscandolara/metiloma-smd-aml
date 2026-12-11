# Região gênica de cada sítio do EPICv2 segundo o manifesto re-anotado de Mallabar-Rimmer et al.
# (bioRxiv 2025, doi:10.1101/2025.03.12.642895; Zenodo doi:10.5281/zenodo.20704849, versão 3.0, GENCODE v49, CC-BY-4.0).
# Arquivo baixado em 03/12/2026: EPICv2_reannotated_manifest_v3.0.rds.zip (md5 30513eed2ea38c4477648a563930cf73).
# Guarda só o necessário: sítio (prefixo do CpG) e as categorias de região (sem repetição), para o qmd não depender do arquivo de 430 MB.
# Uso: Rscript extrair_anotacao_zenodo.R <caminho do EPICv2_reannotated_manifest_v3.0.rds>
library(tidyverse)

readRDS(commandArgs(TRUE)[1]) |>
  as_tibble() |>
  transmute(CpG = Name, GENCODE = GENCODEv49_Feature_Type) |>
  distinct(CpG, .keep_all = TRUE) |>                                      # réplicas do mesmo sítio têm a mesma posição
  mutate(GENCODE = map_chr(str_split(GENCODE, ";"), \(x) str_c(unique(x), collapse = ";"))) |>
  saveRDS("anotacao_regiao_EPICv2_GENCODEv49_zenodo_v3.0.rds")
