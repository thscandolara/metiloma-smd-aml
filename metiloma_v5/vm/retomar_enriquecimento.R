# Roda SÓ o chunk "enriquecimento" do qmd (GO, KEGG e KnowYourCG das listas dos clusters), sem repetir as etapas anteriores.
# Executa os chunks "setup", "enriquecimento" e "sessao" do PRÓPRIO .qmd.
# Precisa, nesta pasta: analise_metiloma_v4.qmd (com GO/KEGG em série), kegg_hsa_2026-11-29.rds,
# intermediarios/01_matriz_filtrada.rds e as listas 12_*_sitios_CpG*.csv em saida_pt/tabelas (geradas pela caracterização).
# Uso:  Rscript retomar_enriquecimento.R        (português)
#       Rscript retomar_enriquecimento.R en     (inglês; precisa das listas em saida_en/tabelas)
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))
args <- commandArgs(trailingOnly = TRUE)
idioma <- if (length(args)) args[1] else "pt"
qmd <- "analise_metiloma_v4.qmd"
for (f in c(qmd, "kegg_hsa_2026-11-29.rds", "intermediarios/01_matriz_filtrada.rds"))
  if (!file.exists(f)) stop("Arquivo não encontrado: ", f)

linhas <- readLines(qmd, encoding = "UTF-8")
fim_chunk <- which(linhas == "```")
ini_setup <- which(linhas == "```{r setup}")
ini_enr   <- which(linhas == "```{r enriquecimento}")
ini_sess  <- which(linhas == "```{r sessao}")
codigo_setup <- linhas[(ini_setup + 1):(min(fim_chunk[fim_chunk > ini_setup]) - 1)]
codigo_enr   <- linhas[(ini_enr + 1):(min(fim_chunk[fim_chunk > ini_enr]) - 1)]
codigo_sess  <- linhas[(ini_sess + 1):(min(fim_chunk[fim_chunk > ini_sess]) - 1)]
if (!any(grepl("map(sondas", codigo_enr, fixed = TRUE)))
  stop("Este qmd ainda roda GO/KEGG com bplapply: use a versão corrigida de 14/12/2026")

message("===== Enriquecimento: ", idioma, " (início ", format(Sys.time()), ") =====")
params <- modifyList(rmarkdown::yaml_front_matter(qmd)$params, list(idioma = idioma))
eval(parse(text = codigo_setup, encoding = "UTF-8"))

listas_cpg <- list.files(file.path(out, "tabelas"), pattern = "^12_.*(_sitios_CpG|_CpG_sites)(_db20)?\\.csv$")
if (!length(listas_cpg)) stop("Nenhuma lista 12_*_sitios_CpG*.csv em ", file.path(out, "tabelas"))
message(length(listas_cpg), " listas de sítios encontradas em ", file.path(out, "tabelas"))

# o que o chunk usa das etapas anteriores: a anotação dos sítios e o universo (mesma linha do chunk "sondas")
anot <- readRDS("intermediarios/01_matriz_filtrada.rds")$anot
universo_sondas <- anot |> filter(!is.na(Sonda)) |> pull(Sonda)

eval(parse(text = codigo_enr, encoding = "UTF-8"))
eval(parse(text = codigo_sess, encoding = "UTF-8"))
message("\nPronto (", format(Sys.time()), "). Arquivos 13_* em ", out, "/tabelas, ", out, "/figuras e ", out, "/figuras/kycg.")
