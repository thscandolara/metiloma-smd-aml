# Roda SÓ o chunk "ngs-metilacao" do qmd (metilação × painel NGS), a partir do ponto de retomada da rodada v4,
# sem repetir o pré-processamento. Executa os chunks "setup" e "ngs-metilacao" do PRÓPRIO .qmd.
# Precisa, na pasta do .qmd: analise_metiloma_v4.qmd (com o chunk novo), cohort.maf, pdata_pronon_REDCap_PT.csv
# e intermediarios/01_matriz_filtrada.rds (gerado pela rodada em português).
# Uso:  Rscript retomar_ngs_metilacao.R          (pt e en)
#       Rscript retomar_ngs_metilacao.R pt       (só um idioma)
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))
args <- commandArgs(trailingOnly = TRUE)
idiomas <- if (length(args)) args else c("pt", "en")
qmd <- "analise_metiloma_v4.qmd"
for (f in c(qmd, "cohort.maf", "intermediarios/01_matriz_filtrada.rds"))
  if (!file.exists(f)) stop("Arquivo não encontrado: ", f)

linhas <- readLines(qmd, encoding = "UTF-8")
chunk <- function(rotulo) {   # o mesmo leitor de chunk do retomar_caracterizacao
  i <- which(linhas == paste0("```{r ", rotulo, "}"))
  if (length(i) != 1) stop("Chunk não encontrado: ", rotulo)
  j <- i + which(linhas[(i + 1):length(linhas)] == "```")[1]
  paste(linhas[(i + 1):(j - 1)], collapse = "\n")
}
ck1 <- readRDS("intermediarios/01_matriz_filtrada.rds")

for (idioma in idiomas) {
  message("\n===== Metilação × painel NGS: ", idioma, " =====")
  env <- new.env()
  env$params <- modifyList(rmarkdown::yaml_front_matter(qmd)$params, list(idioma = idioma))
  eval(parse(text = chunk("setup"), encoding = "UTF-8"), envir = env)
  env$betas_dmp <- ck1$betas_dmp; env$targetsFlt <- ck1$targetsFlt; env$anot <- ck1$anot
  eval(parse(text = chunk("ngs-metilacao"), encoding = "UTF-8"), envir = env)
}
message("\nPronto. Arquivos 14_* em saida_pt/ e saida_en/ (tabelas e figuras).")
