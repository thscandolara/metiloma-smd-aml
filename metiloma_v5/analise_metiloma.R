params <-
list(idioma = "pt", rds = "../01_dados/sdfs_betas.rds", pdata = "../01_dados/pdata_pronon_REDCap_PT.csv", 
    idat_dir = "~/Documents/Metiloma_PRONON/arquivos_idats", 
    kegg = "kegg_hsa_2026-11-29.rds", regioes = "anotacao_regioes/anotacao_regiao_EPICv2_GENCODEv49_zenodo_v3.0.rds", 
    maf = "../../04_Painel_NGS_MAF/cohort.maf")

## ----setup--------------------------------------------------------------------
suppressPackageStartupMessages({
  library(sesame); library(limma); library(DMRcate)
  library(IlluminaHumanMethylationEPICv2manifest)
  library(IlluminaHumanMethylationEPICv2anno.20a1.hg38)
  library(pheatmap); library(EpiDISH); library(ConsensusClusterPlus); library(missMethyl); library(knowYourCG)
  library(tidyverse)   # por último: senão select() e rename() do Bioconductor tomam o lugar das do dplyr
})
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))
# paralelização (BiocParallel, o mesmo do sesame): todos os núcleos menos 2; usada nos laços pesados
# (leitura dos IDATs, KnowYourCG, DMRcate, enriquecimento). Não muda resultado, só o tempo.
# NUCLEOS vem do rodar_vm.sh (as rodadas pt e en rodam ao mesmo tempo, metade dos núcleos para cada);
# sem a variável (ex.: no RStudio), usa todos os núcleos menos 2
paralelo <- BiocParallel::MulticoreParam(as.integer(Sys.getenv("NUCLEOS", max(1, parallel::detectCores() - 2))))

# rodando chunk a chunk no RStudio, params pode não existir: lê do cabeçalho deste arquivo
# (para a versão do artigo, rode depois: params$idioma <- "en")
# (o S4Vectors tem uma função chamada params: por isso o teste é "não é lista", e não "não existe")
if (!is.list(params)) params <- rmarkdown::yaml_front_matter("analise_metiloma.qmd")$params
idioma <- match.arg(params$idioma, c("pt", "en"))
PT <- idioma == "pt"
tr <- function(pt, en) if (PT) pt else en          # escolhe o texto do idioma
options(OutDec = tr(",", "."))                      # vírgula decimal na tese

out <- paste0("saida_", idioma)
for (d in c("figuras", "tabelas", "figuras/consenso", "figuras/kycg")) dir.create(file.path(out, d), recursive = TRUE, showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)
dir.create("intermediarios", showWarnings = FALSE)   # pontos de retomada (iguais em pt e en; salvos só na rodada pt)

# ---- Rótulos dos grupos e contrastes (códigos internos ficam iguais nos dois idiomas) ----
rot_grupo <- c(MDS_LOW = tr("SMD baixo risco", "Lower-risk MDS"),
               MDS_HIGH = tr("SMD alto risco", "Higher-risk MDS"),
               AML = tr("LMA-s", "sAML"), MDS = tr("SMD", "MDS"))
rot_contraste <- c(AMLvsMDS  = tr("LMA-s vs. SMD", "sAML vs. MDS"),
                   AMLvsHIGH = tr("LMA-s vs. SMD alto risco", "sAML vs. higher-risk MDS"),
                   AMLvsLOW  = tr("LMA-s vs. SMD baixo risco", "sAML vs. lower-risk MDS"),
                   LOWvsHIGH = tr("SMD baixo vs. alto risco", "Lower- vs. higher-risk MDS"))
arq_contraste <- c(AMLvsMDS  = tr("LMAs_vs_SMD", "sAML_vs_MDS"),
                   AMLvsHIGH = tr("LMAs_vs_SMDalto", "sAML_vs_HRMDS"),
                   AMLvsLOW  = tr("LMAs_vs_SMDbaixo", "sAML_vs_LRMDS"),
                   LOWvsHIGH = tr("SMDbaixo_vs_SMDalto", "LRMDS_vs_HRMDS"))
pal <- c(MDS_LOW = "#3E7CB1", MDS_HIGH = "#2E9E4F", AML = "#E4572E")
pal_rot <- setNames(pal, rot_grupo[names(pal)])
pal_doenca <- setNames(c("#2E7DA1", "#E4572E"), rot_grupo[c("MDS", "AML")])
dir_lbl <- c(tr("hiper", "hyper"), tr("hipo", "hypo"))

# bancos do KnowYourCG para o EPICv2 (estados de cromatina, sítios de ligação de fatores de transcrição, marcas de histona)
bancos_kycg <- c("KYCG.EPICv2.ChromHMM.20220303", "KYCG.EPICv2.TFBS.20220921", "KYCG.EPICv2.HM.20221013")

# valores clínicos: o pdata está em português; no artigo são traduzidos só para exibição
val_en <- c("Sim" = "Yes", "Não" = "No", "Ausente" = "Absent", "Presente" = "Present",
            "Normal" = "Normal", "Alterado" = "Abnormal", "Hipercelular" = "Hypercellular",
            "Hipocelular" = "Hypocellular", "Normocelular" = "Normocellular",
            "Masculino" = "Male", "Feminino" = "Female", "Não se aplica" = "Not applicable")
val <- function(x) { x <- as.character(x); if (PT) x else ifelse(x %in% names(val_en), val_en[x], x) }

salvar_fig <- function(plot, nome, w = 9, h = 6) {
  ggsave(file.path(out, "figuras", paste0(nome, ".png")), plot, width = w, height = h, dpi = 300,
         device = grDevices::png)
  ggsave(file.path(out, "figuras", paste0(nome, ".pdf")), plot, width = w, height = h,
         device = grDevices::cairo_pdf)
  print(plot)
}
salvar_tab <- function(df, nome)
  write.csv(df, file.path(out, "tabelas", paste0(nome, ".csv")), row.names = FALSE, fileEncoding = "UTF-8")


## ----read-sdf-----------------------------------------------------------------
if (file.exists(params$rds)) {
  obj <- readRDS(params$rds)
} else {
  sesameDataCache()
  sdfs <- openSesame(params$idat_dir, prep = "QCDPB", func = NULL, BPPARAM = paralelo)
  obj  <- list(sdfs = sdfs, betas_norm = do.call(cbind, lapply(sdfs, getBetas)),
               betas_raw = openSesame(params$idat_dir, prep = "", func = getBetas, BPPARAM = paralelo),
               qcs = lapply(sdfs, sesameQC_calcStats))
  saveRDS(obj, "results/sdfs_betas.rds")
}
betas_norm <- obj$betas_norm; betas_raw <- obj$betas_raw; rm(obj); invisible(gc())


## ----metadados----------------------------------------------------------------
codigo <- c("SMD baixo risco" = "MDS_LOW", "SMD alto risco" = "MDS_HIGH", "LMA-s" = "AML")
targets <- read_csv(params$pdata, show_col_types = FALSE) |>
  transmute(Barcode, Sample_ID = ID_amostra, Sentrix_ID = factor(Chip), Array = factor(Posicao_chip),
            Group = factor(codigo[Grupo], levels = c("AML", "MDS_HIGH", "MDS_LOW")),
            Doenca = factor(if_else(Group == "AML", "AML", "MDS"), levels = c("AML", "MDS")),
            Sex = factor(Sexo), Age = Idade, Blast_pct = Blastos_pct, Hemoglobin = Hemoglobina,
            Platelets = Plaquetas, Segmented_neutrophils = Segmentados, Cellularity = Celularidade,
            Karyotype_status = Cariotipo, Karyotype_Complex = Cariotipo_complexo, Loss_of_Y = Perda_Y,
            Transfusion_dependence = Dependencia_transfusional,
            Death = na_if(Obito, "Perda de seguimento"))                       # perda de seguimento = desfecho desconhecido
stopifnot(!anyNA(targets$Group))
targets <- targets[match(colnames(betas_norm), targets$Barcode), ]           # mesma ordem das colunas da matriz
stopifnot(identical(targets$Barcode, colnames(betas_norm)))
count(targets, Grupo = rot_grupo[as.character(Group)])

# nomes de exibição das variáveis clínicas
rot_var <- c(Blast_pct = tr("Blastos (%)", "Blasts (%)"), Age = tr("Idade", "Age"),
  Hemoglobin = tr("Hemoglobina", "Hemoglobin"), Platelets = tr("Plaquetas", "Platelets"),
  Segmented_neutrophils = tr("Neutrófilos segmentados", "Segmented neutrophils"),
  Group = tr("Grupo diagnóstico", "Diagnostic group"), Sex = tr("Sexo", "Sex"),
  Karyotype_status = tr("Cariótipo", "Karyotype"), Karyotype_Complex = tr("Cariótipo complexo", "Complex karyotype"),
  Cellularity = tr("Celularidade medular", "Marrow cellularity"),
  Transfusion_dependence = tr("Dependência transfusional", "Transfusion dependence"),
  Death = tr("Óbito", "Death"), Loss_of_Y = tr("Perda do cromossomo Y", "Loss of chromosome Y"),
  Sentrix_ID = "BeadChip", Array = tr("Posição no chip", "Chip position"))


## ----qc-sesame----------------------------------------------------------------
sdfs_brutos <- openSesame(params$idat_dir, prep = "", func = NULL, BPPARAM = paralelo)
qcs <- openSesame(sdfs_brutos, prep = "", func = sesameQC_calcStats, BPPARAM = paralelo)

# tabela com todas as métricas (frac_dt = fração de sondas detectadas, a métrica principal segundo o sesame)
qc_sesame <- tibble(Barcode = names(qcs), do.call(rbind, lapply(qcs, as.data.frame))) |>
  left_join(select(targets, Barcode, ID = Sample_ID), by = "Barcode") |>
  relocate(ID, .after = Barcode)
salvar_tab(arrange(qc_sesame, frac_dt), tr("01_qc_sesame", "01_sesame_qc"))

# barras de detecção por amostra
png(file.path(out, "figuras", tr("01_qc_sesame_deteccao.png", "01_sesame_qc_detection.png")), width = 4000, height = 1600, res = 300)
print(sesameQC_plotBar(lapply(sdfs_brutos, sesameQC_calcStats, "detection")))
invisible(dev.off())

# viés de corante (QQ vermelho x verde) e intensidade x beta: uma página por amostra
pdf(file.path(out, "figuras", tr("01_qc_sesame_por_amostra.pdf", "01_sesame_qc_per_sample.pdf")), width = 10, height = 5)
for (s in names(sdfs_brutos)) {
  par(mfrow = c(1, 2))
  sesameQC_plotRedGrnQQ(sdfs_brutos[[s]], main = s)
  sesameQC_plotIntensVsBetas(sdfs_brutos[[s]], main = s)
}
invisible(dev.off())

# SNPs: amostras da mesma pessoa aparecem com o mesmo padrão (troca ou duplicata de tubo)
png(file.path(out, "figuras", tr("01_qc_sesame_SNPs.png", "01_sesame_qc_SNPs.png")), width = 2400, height = 2400, res = 300)
print(sesameQC_plotHeatSNPs(sdfs_brutos))
invisible(dev.off())

# sexo inferido pelo DNA (betas normalizados) x sexo do prontuário: só registra, não altera o pdata
sexo <- tibble(ID = targets$Sample_ID, Sexo_prontuario = targets$Sex,
               Sexo_DNA = apply(betas_norm[, targets$Barcode], 2, inferSex, platform = "EPICv2"))
salvar_tab(sexo, tr("01_sexo_inferido", "01_inferred_sex"))
sexo

rm(sdfs_brutos, qcs); invisible(gc())


## ----qc-amostra---------------------------------------------------------------
#| fig-cap: "Fração de sondas detectadas por amostra (pOOBAH) / Fraction of detected probes per sample."
corte_amostra <- 0.80

sampleqc <- tibble(Barcode = colnames(betas_norm), ID = targets$Sample_ID,
                   Grupo = rot_grupo[as.character(targets$Group)],
                   Deteccao = 1 - colMeans(is.na(betas_norm)))
salvar_tab(arrange(sampleqc, Deteccao), tr("01_deteccao_por_amostra", "01_detection_per_sample"))
g <- ggplot(sampleqc, aes(reorder(factor(ID), Deteccao), Deteccao, fill = Grupo)) +
  geom_col() + geom_hline(yintercept = corte_amostra, linetype = "dashed", colour = "red") +
  scale_fill_manual(values = pal_rot) + coord_flip() +
  labs(x = tr("Amostra", "Sample"), y = tr("Fração de sondas detectadas", "Fraction of detected probes"),
       fill = tr("Grupo", "Group")) + theme_minimal(base_size = 9)
salvar_fig(g, tr("01_deteccao_por_amostra", "01_detection_per_sample"), h = 7)

boas <- sampleqc |> filter(Deteccao >= corte_amostra) |> pull(Barcode)        # passam no QC (ordem da matriz)
salvar_tab(filter(sampleqc, !Barcode %in% boas), tr("01_amostras_excluidas", "01_excluded_samples"))

targetsFlt <- targets |>
  filter(Barcode %in% boas) |>
  mutate(Sentrix_ID = droplevels(Sentrix_ID), Sex = droplevels(Sex))
manter <- targetsFlt$Barcode
betas_qc <- betas_norm[, manter]; raw_qc <- betas_raw[, manter]
count(targetsFlt, Grupo = rot_grupo[as.character(Group)])


## ----densidade----------------------------------------------------------------
#| fig-cap: "Distribuição de beta por amostra, antes e depois da normalização / Beta density before and after normalization."
grupo_qc <- factor(rot_grupo[as.character(targetsFlt$Group)], levels = names(pal_rot))
arq <- file.path(out, "figuras", paste0(tr("02_densidade_antes_depois", "02_density_before_after"), ".png"))
png(arq, width = 3000, height = 1300, res = 300)
par(mfrow = c(1, 2))
minfi::densityPlot(raw_qc, sampGroups = grupo_qc, pal = pal_rot, main = tr("Sem normalização", "Raw"), xlab = tr("Valor β", "β value"))
minfi::densityPlot(betas_qc, sampGroups = grupo_qc, pal = pal_rot, main = tr("Normalizado (sesame)", "Normalized (sesame)"), xlab = tr("Valor β", "β value"))
invisible(dev.off())
knitr::include_graphics(arq)
rm(raw_qc, betas_raw); invisible(gc())


## ----sondas-------------------------------------------------------------------
#| fig-cap: "Fração de amostras em que cada sonda falha / Fraction of samples in which each probe fails."
annEPIC <- getAnnotation(IlluminaHumanMethylationEPICv2anno.20a1.hg38)
frac_na <- rowMeans(is.na(betas_qc))
g <- ggplot(tibble(f = frac_na), aes(f)) + geom_histogram(bins = 60, fill = "grey40") +
  geom_vline(xintercept = 0.05, linetype = "dashed", colour = "red") +
  labs(x = tr("Fração de amostras com falha de detecção", "Fraction of samples with failed detection"),
       y = tr("Nº de sondas", "No. of probes")) + theme_minimal()
salvar_fig(g, tr("03_falha_por_sonda", "03_failure_per_probe"))

betas_det <- betas_qc[frac_na <= 0.05, ]
M_noSNP <- rmSNPandCH(minfi::logit2(betas_det), rmcrosshyb = TRUE)
M_auto <- rmSNPandCH(M_noSNP, rmcrosshyb = TRUE, rmXY = TRUE)   # já sem SNP/CH: aqui saem só as sondas de X e Y
betas_col <- betasCollapseToPfx(betas_det[rownames(M_auto), ])
M_col <- minfi::logit2(betas_col); M_col <- M_col[is.finite(rowSums(M_col)), ]
betas_dmp <- betas_col[rownames(M_col), ]
stopifnot(identical(colnames(M_col), targetsFlt$Barcode))

contagem_sondas <- tibble(
  Etapa = c(tr("Total no array (EPICv2)", "Total on array (EPICv2)"),
            tr("Detecção em ≥ 95% das amostras", "Detected in ≥ 95% of samples"),
            tr("Sem SNP e hibridização cruzada", "SNP and cross-reactive removed"),
            tr("Sem cromossomos X e Y", "chrX and chrY removed"),
            tr("Réplicas agregadas (análise final)", "Replicates collapsed (final set)")),
  N = c(nrow(betas_norm), nrow(betas_det), nrow(M_noSNP), nrow(M_auto), nrow(M_col)))
salvar_tab(contagem_sondas, tr("03_contagem_sondas", "03_probe_counts"))
g <- ggplot(contagem_sondas, aes(factor(Etapa, levels = Etapa), N)) + geom_col(fill = "#3E7CB1") +
  geom_text(aes(label = format(N, big.mark = tr(".", ","))), vjust = -0.4, size = 3) +
  labs(x = NULL, y = tr("Nº de sondas", "No. of probes")) + theme_minimal() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))
salvar_fig(g, tr("03_contagem_sondas", "03_probe_counts"))

# anot: anotação de cada sítio usada em todo o relatório (Illumina; 1ª réplica do prefixo; genes e regiões sem repetição)
anot <- tibble(CpG = rownames(M_col)) |>
  left_join(tibble(Sonda = rownames(annEPIC), CpG = sub("_.*$", "", rownames(annEPIC)), Gene = annEPIC$UCSC_RefGene_Name,
                   Regiao_gene = annEPIC$UCSC_RefGene_Group, Ilha_CpG = annEPIC$Relation_to_Island,
                   chr = annEPIC$chr, pos = annEPIC$pos) |>
              distinct(CpG, .keep_all = TRUE),
            by = "CpG") |>
  mutate(Gene        = map_chr(str_split(replace_na(Gene, ""), ";"),        \(g) str_flatten(unique(g[g != ""]), ";")),
         Regiao_gene = map_chr(str_split(replace_na(Regiao_gene, ""), ";"), \(g) str_flatten(unique(g[g != ""]), ";")))
universo_sondas <- anot |> filter(!is.na(Sonda)) |> pull(Sonda)   # universo do KnowYourCG e do gometh (nome completo da sonda)

if (PT) saveRDS(list(M_col = M_col, betas_dmp = betas_dmp, targetsFlt = targetsFlt, anot = anot,
                     contagem_sondas = contagem_sondas), "intermediarios/01_matriz_filtrada.rds")
contagem_sondas


## ----variacao-----------------------------------------------------------------
#| fig-cap: "MDS dos valores M / MDS of M values."
mds <- plotMDS(M_col, top = 1000, plot = FALSE)   # gene.selection padrão do limma ("pairwise")
dfm <- tibble(x = mds$x, y = mds$y, Grupo = rot_grupo[as.character(targetsFlt$Group)], Chip = targetsFlt$Sentrix_ID)
g <- ggplot(dfm, aes(x, y, colour = Grupo)) + geom_point(size = 3) +
  scale_colour_manual(values = pal_rot) +
  labs(x = tr("Dimensão 1", "Dimension 1"), y = tr("Dimensão 2", "Dimension 2"), colour = tr("Grupo", "Group")) +
  theme_minimal()
salvar_fig(g, tr("04_MDS_grupo", "04_MDS_group"))
g <- ggplot(dfm, aes(x, y, colour = Grupo, shape = Chip)) + geom_point(size = 3) +
  scale_colour_manual(values = pal_rot) + scale_shape_manual(values = 1:nlevels(dfm$Chip)) +
  labs(x = tr("Dimensão 1", "Dimension 1"), y = tr("Dimensão 2", "Dimension 2"),
       colour = tr("Grupo", "Group"), shape = "BeadChip") + theme_minimal()
salvar_fig(g, tr("04_MDS_grupo_e_chip", "04_MDS_group_and_chip"))

# R² de cada variável em cada componente principal (o lm descarta os NA e trata texto como fator)
pcs <- prcomp(t(M_col))$x[, 1:5]
vars_pc <- c("Age", "Blast_pct", "Hemoglobin", "Platelets", "Group", "Sex", "Cellularity", "Sentrix_ID")
r2tab <- t(sapply(vars_pc, \(v) sapply(1:5, \(k) summary(lm(pcs[, k] ~ targetsFlt[[v]]))$r.squared)))
r2tab <- tibble(Variavel = rot_var[vars_pc], as_tibble(round(r2tab, 3), .name_repair = \(x) paste0("PC", 1:5)))
names(r2tab)[1] <- tr("Variável", "Variable")
salvar_tab(r2tab, tr("04_R2_componentes", "04_R2_components")); r2tab

# SVD como no champ.SVD (ChAMP): β centrado por sítio; nº de componentes pela teoria de matrizes aleatórias
# (isva::EstDimRMT, a mesma estimativa do ChAMP, máximo 20); cada componente x variável: Kruskal-Wallis (categórica)
# ou regressão linear (numérica); amostras com NA na variável ficam fora só daquele teste
vars_svd <- c(vars_pc, "Array")
b_centro <- betas_dmp - rowMeans(betas_dmp)
n_comp <- min(20, isva::EstDimRMT(b_centro, plot = FALSE)$dim)
svd_b <- svd(b_centro, nu = 0, nv = n_comp)
svd_p <- expand_grid(Componente = 1:n_comp, Variavel = vars_svd) |>
  mutate(p = map2_dbl(Componente, Variavel, \(k, v) if (is.numeric(targetsFlt[[v]]))
    summary(lm(svd_b$v[, k] ~ targetsFlt[[v]]))$coefficients[2, 4] else kruskal.test(svd_b$v[, k], factor(targetsFlt[[v]]))$p.value),
    Faixa = cut(p, c(0, 1e-10, 1e-5, 0.01, 0.05, 1), include.lowest = TRUE,
                labels = c("p < 1e-10", "p < 1e-5", "p < 0,01", "p < 0,05", "p ≥ 0,05")))
salvar_tab(svd_p |> mutate(Variavel = rot_var[Variavel], p = signif(p, 3)), tr("04_SVD_p_valores", "04_SVD_p_values"))
g <- ggplot(svd_p, aes(factor(Componente), factor(rot_var[Variavel], rev(rot_var[vars_svd])), fill = Faixa)) +
  geom_tile(colour = "grey80", show.legend = TRUE) +
  scale_fill_manual(values = c("darkred", "red", "orange", "pink", "white"), drop = FALSE) +
  labs(x = tr("Componente (SVD)", "Component (SVD)"), y = NULL, fill = "p",
       title = tr("Associação das componentes da metilação com variáveis técnicas e clínicas",
                  "Association of methylation components with technical and clinical variables")) +
  theme_minimal()
salvar_fig(g, tr("04_SVD_lote_e_clinica", "04_SVD_batch_and_clinical"), w = 9, h = 5)
g <- tibble(Componente = 1:n_comp, Var = 100 * svd_b$d[1:n_comp]^2 / sum(svd_b$d^2)) |>
  ggplot(aes(factor(Componente), Var)) + geom_col(fill = "grey50") +
  labs(x = tr("Componente (SVD)", "Component (SVD)"), y = tr("% da variância", "% of variance")) + theme_minimal()
salvar_fig(g, tr("04_SVD_variancia", "04_SVD_variance"), w = 8, h = 4)

# confundimento entre grupo e chip (o chip entra como covariável no limma)
tb <- table(targetsFlt$Group, targetsFlt$Sentrix_ID)
salvar_tab(tibble(Grupo = rot_grupo[rownames(tb)], as_tibble(as.data.frame.matrix(tb))), tr("04_grupo_x_chip", "04_group_x_chip"))
set.seed(1234)
p_chip <- fisher.test(tb, simulate.p.value = TRUE, B = 1e5)$p.value   # mesmo teste usado para as variáveis clínicas
salvar_tab(tibble(Teste = "Fisher (Monte Carlo)", p = signif(p_chip, 3)), tr("04_confundimento_grupo_chip", "04_confounding_group_chip"))
cat("Grupo x chip, Fisher / Group x chip, Fisher: p =", signif(p_chip, 3), "\n")


## ----limma--------------------------------------------------------------------
design_AML_MDS <- model.matrix(~ 0 + Doenca + Sex + Sentrix_ID, data = targetsFlt)
colnames(design_AML_MDS) <- make.names(colnames(design_AML_MDS))
design_3groups <- model.matrix(~ 0 + Group + Sex + Sentrix_ID, data = targetsFlt)
colnames(design_3groups) <- make.names(colnames(design_3groups))
cont_AML_MDS <- makeContrasts(AMLvsMDS = DoencaAML - DoencaMDS, levels = design_AML_MDS)
cont_3groups <- makeContrasts(AMLvsHIGH = GroupAML - GroupMDS_HIGH, AMLvsLOW = GroupAML - GroupMDS_LOW,
                              LOWvsHIGH = GroupMDS_LOW - GroupMDS_HIGH, levels = design_3groups)
fit2_AML_MDS <- eBayes(contrasts.fit(lmFit(M_col, design_AML_MDS), cont_AML_MDS))
fit2_3groups <- eBayes(contrasts.fit(lmFit(M_col, design_3groups), cont_3groups))

# Δβ: o mesmo contraste aplicado ao β (médias dos grupos, sem covariáveis)
des_db2 <- model.matrix(~ 0 + Doenca, data = targetsFlt)
db_AML_MDS <- contrasts.fit(lmFit(betas_dmp, des_db2), makeContrasts(AMLvsMDS = DoencaAML - DoencaMDS, levels = des_db2))$coefficients
des_db3 <- model.matrix(~ 0 + Group, data = targetsFlt)
db_3groups <- contrasts.fit(lmFit(betas_dmp, des_db3),
                            makeContrasts(AMLvsHIGH = GroupAML - GroupMDS_HIGH, AMLvsLOW = GroupAML - GroupMDS_LOW,
                                          LOWvsHIGH = GroupMDS_LOW - GroupMDS_HIGH, levels = des_db3))$coefficients

# dmps: uma linha por sítio x contraste
dmps <- bind_rows(
  topTable(fit2_AML_MDS, coef = "AMLvsMDS",  number = Inf, sort.by = "P") |> rownames_to_column("CpG") |>
    mutate(Contraste = "AMLvsMDS",  deltaBeta = db_AML_MDS[CpG, "AMLvsMDS"]),
  topTable(fit2_3groups, coef = "AMLvsHIGH", number = Inf, sort.by = "P") |> rownames_to_column("CpG") |>
    mutate(Contraste = "AMLvsHIGH", deltaBeta = db_3groups[CpG, "AMLvsHIGH"]),
  topTable(fit2_3groups, coef = "AMLvsLOW",  number = Inf, sort.by = "P") |> rownames_to_column("CpG") |>
    mutate(Contraste = "AMLvsLOW",  deltaBeta = db_3groups[CpG, "AMLvsLOW"]),
  topTable(fit2_3groups, coef = "LOWvsHIGH", number = Inf, sort.by = "P") |> rownames_to_column("CpG") |>
    mutate(Contraste = "LOWvsHIGH", deltaBeta = db_3groups[CpG, "LOWvsHIGH"])) |>
  as_tibble() |>
  mutate(Direcao = if_else(logFC > 0, dir_lbl[1], dir_lbl[2]),
         Candidato = P.Value < 0.001 & abs(deltaBeta) >= 0.10) |>
  left_join(anot, by = "CpG")

resumo_dmps <- dmps |>
  summarise(FDR_hipo = sum(adj.P.Val < 0.05 & logFC < 0), FDR_hiper = sum(adj.P.Val < 0.05 & logFC > 0),
            Candidatos_exploratorios = sum(Candidato), .by = Contraste) |>
  mutate(Contraste = rot_contraste[Contraste]) |>
  set_names(tr(c("Contraste", "Hipometilados_FDR05", "Hipermetilados_FDR05", "Candidatos_exploratorios_P0001_dB010"),
               c("Contrast", "Hypomethylated_FDR05", "Hypermethylated_FDR05", "Exploratory_candidates_P0001_dB010")))
salvar_tab(resumo_dmps, tr("05_resumo_DMPs", "05_DMP_summary")); resumo_dmps
salvar_fig(dmps |>
  filter(Candidato) |>
  count(Contraste = rot_contraste[Contraste], Direcao) |>
  ggplot(aes(Contraste, n, fill = Direcao)) + geom_col(position = "dodge") + coord_flip() +
  labs(x = NULL, y = tr("Candidatos exploratórios (P < 0,001 e |Δβ| ≥ 0,10)", "Exploratory candidates (P < 0.001 and |Δβ| ≥ 0.10)"),
       fill = tr("Direção", "Direction")) + theme_minimal(),
  tr("05_candidatos_por_contraste", "05_candidates_per_contrast"), w = 8, h = 4)

# arquivos: todos os sítios de cada contraste e os candidatos exploratórios
colunas_dmp <- c("CpG", "logFC", "deltaBeta", "P.Value", "adj.P.Val", "Gene", "Regiao_gene", "Ilha_CpG", "chr", "pos")
dmps |>
  mutate(Arquivo = str_c("05_DMPs_", arq_contraste[Contraste])) |>
  select(Arquivo, all_of(colunas_dmp)) |>
  group_by(Arquivo) |>
  group_walk(\(tab, arq) salvar_tab(tab, arq$Arquivo))
dmps |>
  filter(Candidato) |>
  mutate(Arquivo = str_c(tr("05_candidatos_", "05_candidates_"), arq_contraste[Contraste]),
         Achado = tr("Exploratório: P < 0,001 e |Δβ| ≥ 0,10, sem correção por FDR",
                     "Exploratory: P < 0.001 and |Δβ| ≥ 0.10, not FDR-adjusted")) |>
  select(Arquivo, all_of(colunas_dmp), Achado) |>
  group_by(Arquivo) |>
  group_walk(\(tab, arq) salvar_tab(tab, arq$Arquivo))


## ----diagnosticos-------------------------------------------------------------
#| fig-cap: "Diagnósticos por contraste: histograma de p, QQ, |Δβ| e volcano / Per-contrast diagnostics."
diag <- dmps |>
  mutate(Contraste = factor(rot_contraste[Contraste], levels = rot_contraste)) |>
  arrange(Contraste, P.Value) |>
  mutate(esperado = -log10(ppoints(n())), observado = -log10(P.Value), .by = Contraste)

salvar_fig(ggplot(diag, aes(P.Value)) + geom_histogram(bins = 50, fill = "grey40") + facet_wrap(~ Contraste) +
  labs(x = tr("Valor de p nominal", "Nominal p value"), y = tr("Nº de sítios CpG", "No. of CpG sites")) + theme_minimal(),
  tr("05_histograma_p", "05_p_histogram"), w = 10, h = 7)
salvar_fig(ggplot(diag, aes(esperado, observado)) + geom_point(size = 0.4, alpha = 0.4) + facet_wrap(~ Contraste) +
  geom_abline(slope = 1, intercept = 0, colour = "red") +
  labs(x = tr("-log10(p) esperado", "Expected -log10(p)"), y = tr("-log10(p) observado", "Observed -log10(p)")) + theme_minimal(),
  "05_QQ", w = 10, h = 7)
salvar_fig(ggplot(diag, aes(abs(deltaBeta))) + geom_histogram(bins = 50, fill = "grey40") + facet_wrap(~ Contraste) +
  geom_vline(xintercept = 0.10, linetype = "dashed", colour = "red") +
  labs(x = "|Δβ|", y = tr("Nº de sítios CpG", "No. of CpG sites")) + theme_minimal(),
  "05_delta_beta", w = 10, h = 7)
salvar_fig(ggplot(diag, aes(deltaBeta, -log10(P.Value), colour = Candidato)) + geom_point(size = 0.5, alpha = 0.5) +
  facet_wrap(~ Contraste) +
  geom_hline(yintercept = 3, linetype = "dashed") + geom_vline(xintercept = c(-0.10, 0.10), linetype = "dashed") +
  scale_colour_manual(values = c(`TRUE` = "red", `FALSE` = "grey70"),
                      labels = c(`TRUE` = tr("candidato exploratório", "exploratory candidate"), `FALSE` = tr("demais", "other"))) +
  labs(x = "Δβ", y = "-log10(p)", colour = NULL) + theme_minimal(),
  "05_volcano", w = 10, h = 7)


## ----kycg-dmps----------------------------------------------------------------
kycg_dmps <- dmps |>
  filter(Candidato, !is.na(Sonda)) |>
  summarise(Sitios = n(), sondas = list(Sonda), .by = c(Contraste, Direcao)) |>
  filter(Sitios >= 10) |>
  mutate(res = BiocParallel::bplapply(sondas, \(s) testEnrichment(s, databases = bancos_kycg, universe = universo_sondas,
                                                                  platform = "EPICv2", silent = TRUE), BPPARAM = paralelo))

kycg_dmps |>
  select(Contraste, Direcao, Sitios, res) |>
  unnest(res) |>
  filter(FDR < 0.05) |>
  arrange(Contraste, Direcao, FDR) |>
  select(Contraste, Direcao, Sitios, group, dbname, estimate, overlap, nD, FDR) |>
  mutate(Contraste = rot_contraste[Contraste]) |>
  salvar_tab(tr("05_kycg_candidatos", "05_kycg_candidates"))

# figura do próprio KnowYourCG (KYCG_plotDot) para cada lista
kycg_dmps |>
  mutate(Arquivo = str_c("05_kycg_", arq_contraste[Contraste], "_", Direcao, ".png")) |>
  select(Arquivo, res) |>
  group_by(Arquivo) |>
  group_walk(\(tab, arq) ggsave(file.path(out, "figuras", "kycg", arq$Arquivo), KYCG_plotDot(tab$res[[1]]), width = 8, height = 6, dpi = 300))
select(kycg_dmps, Contraste, Direcao, Sitios)


## ----dmrs---------------------------------------------------------------------
M_dmr <- M_auto[is.finite(rowSums(M_auto)), ]
dmrs <- tibble(Contraste = c("AMLvsMDS", "AMLvsHIGH", "AMLvsLOW", "LOWvsHIGH"),
               design = list(design_AML_MDS, design_3groups, design_3groups, design_3groups),
               contrastes = list(cont_AML_MDS, cont_3groups, cont_3groups, cont_3groups)) |>
  mutate(anotacao = BiocParallel::bpmapply(\(d, k, cf)
           cpg.annotate("array", M_dmr, what = "M", arraytype = "EPICv2", epicv2Remap = FALSE, epicv2Filter = "mean",
                        analysis.type = "differential", design = d, contrasts = TRUE, cont.matrix = k, coef = cf),
           design, contrastes, Contraste, SIMPLIFY = FALSE, BPPARAM = paralelo),
         CpGs_FDR05 = map_int(anotacao, \(a) sum(a@ranges$is.sig)),
         regioes = BiocParallel::bpmapply(\(a, n)
           if (n > 0) extractRanges(dmrcate(a, lambda = 1000, C = 2), genome = "hg38") else GenomicRanges::GRanges(),
           anotacao, CpGs_FDR05, SIMPLIFY = FALSE, BPPARAM = paralelo),
         DMRs = map_int(regioes, length))

dmrs |>
  filter(DMRs > 0) |>
  mutate(Arquivo = str_c("07_DMRs_", arq_contraste[Contraste]), tab = map(regioes, as.data.frame)) |>
  select(Arquivo, tab) |>
  unnest(tab) |>
  group_by(Arquivo) |>
  group_walk(\(tab, arq) salvar_tab(tab, arq$Arquivo))

res_dmr <- dmrs |>
  transmute(Contraste = rot_contraste[Contraste], CpGs_FDR05, DMRs) |>
  set_names(tr(c("Contraste", "CpGs_FDR05", "DMRs"), c("Contrast", "CpGs_FDR05", "DMRs")))
salvar_tab(res_dmr, tr("07_resumo_DMRs", "07_DMR_summary")); res_dmr
rm(M_dmr, dmrs); invisible(gc())


## ----regioes------------------------------------------------------------------
#| fig-cap: "Distribuição do β médio por região gênica e ilha CpG, em faixas de 0,1 / Mean β distribution by gene region and CpG island, in 0.1 bins."
# Região gênica de cada sítio (ver DECISOES.md):
#  - base: anotação da Illumina (UCSC_RefGene_Group: TSS1500, TSS200, 5UTR, exon_N, 3UTR);
#  - o manifesto do EPICv2 não anota íntrons: sítios sem anotação da Illumina recebem a de Mallabar-Rimmer et al.
#    (bioRxiv 2025; Zenodo v3.0, GENCODE v49), que inclui íntrons; sem nenhuma das duas = intergênico;
#  - sítio com mais de uma região (transcritos diferentes) fica com uma só, pela hierarquia funcional
#    TSS200 > TSS1500 > 5'UTR > 3'UTR > éxon > íntron (a metilação perto do TSS é a de maior leitura regulatória;
#    as UTRs vêm antes de éxon porque no EPICv2 a Illumina anota a mesma sonda como "exon_N;3UTR").
# Metilação (Lokk et al. 2014): hipometilado = β < 0,1; hipermetilado = β > 0,9; distribuição em faixas de 0,1.
niveis_gene <- c("TSS1500", "TSS200", "5'UTR", tr("Éxon", "Exon"), tr("Íntron", "Intron"), "3'UTR", tr("Intergênico", "Intergenic"))
hierarquia <- niveis_gene[c(2, 1, 3, 6, 4, 5, 7)]                     # ordem de prioridade: TSS200 primeiro
rot_ilha <- c(Island = tr("Ilha CpG", "CpG island"), Shore = "Shore", Shelf = "Shelf", OpenSea = "Open sea")

regiao <- anot |>
  select(CpG, Illumina = Regiao_gene, Ilha_CpG) |>
  left_join(readRDS(params$regioes), by = "CpG") |>
  mutate(Fonte = case_when(Illumina != "" ~ "Illumina", GENCODE != "" ~ "GENCODE v49", .default = tr("nenhuma", "none")),
         Regiao = if_else(Fonte == "Illumina", Illumina, GENCODE)) |>
  separate_longer_delim(Regiao, ";") |>
  mutate(Regiao = case_when(Fonte == tr("nenhuma", "none") ~ niveis_gene[7],
                            str_starts(Regiao, "TSS") ~ Regiao,
                            str_starts(Regiao, "5UTR") ~ "5'UTR",
                            str_starts(Regiao, "3UTR") ~ "3'UTR",
                            Regiao == "intron" ~ niveis_gene[5],
                            .default = niveis_gene[4]),                  # exon_N, CDS/RNA/pseudogene/TEC_exon, códons
         Regiao = factor(Regiao, levels = niveis_gene)) |>
  arrange(CpG, match(Regiao, hierarquia)) |>
  distinct(CpG, .keep_all = TRUE) |>                                  # fica a região de maior prioridade
  select(CpG, Regiao, Fonte, Ilha_CpG)
salvar_tab(count(regiao, Regiao, Fonte), tr("06_sitios_por_regiao_e_fonte", "06_sites_per_region_and_source"))

# β médio de cada sítio em cada grupo
media <- tibble(CpG = rownames(betas_dmp),
                AML = rowMeans(betas_dmp[, targetsFlt$Doenca == "AML"]),
                MDS = rowMeans(betas_dmp[, targetsFlt$Doenca == "MDS"])) |>
  pivot_longer(-CpG, names_to = "Grupo", values_to = "beta") |>
  mutate(Grupo = rot_grupo[Grupo],
         Faixa = cut(beta, seq(0, 1, 0.1), include.lowest = TRUE,
                     labels = str_c(format(seq(0, 0.9, 0.1), nsmall = 1), "–", format(seq(0.1, 1, 0.1), nsmall = 1))))

# região gênica e ilha CpG numa tabela só (a ilha é uma categoria por sítio)
por_regiao <- bind_rows(
  regiao |> mutate(Classe = tr("Região gênica", "Gene region"), Regiao = as.character(Regiao)),
  regiao |> mutate(Classe = tr("Ilha CpG", "CpG island"),
                   Regiao = rot_ilha[if_else(is.na(Ilha_CpG) | Ilha_CpG == "", "OpenSea", Ilha_CpG)])) |>
  select(CpG, Classe, Regiao) |>
  mutate(Regiao = factor(Regiao, levels = c(niveis_gene, rot_ilha))) |>
  inner_join(media, by = "CpG", relationship = "many-to-many")   # cada sítio: 2 classes x 2 grupos

resumo_regiao <- por_regiao |>
  summarise(Sitios = n(), Hipo_pct = 100 * mean(beta < 0.1), Hiper_pct = 100 * mean(beta > 0.9),
            Beta_mediana = median(beta), .by = c(Classe, Regiao, Grupo)) |>
  arrange(Classe, Regiao, Grupo)
salvar_tab(resumo_regiao |> set_names(tr(c("Classe", "Regiao", "Grupo", "Sitios", "Hipometilados_pct_beta_menor_0.1",
                                             "Hipermetilados_pct_beta_maior_0.9", "Beta_mediana"),
                                           c("Class", "Region", "Group", "Sites", "Hypomethylated_pct_beta_below_0.1",
                                             "Hypermethylated_pct_beta_above_0.9", "Beta_median"))),
           tr("06_hipo_hipermetilados_por_regiao", "06_hypo_hypermethylated_by_region"))

dist_regiao <- por_regiao |>
  count(Classe, Regiao, Grupo, Faixa) |>
  mutate(Pct = 100 * n / sum(n), .by = c(Classe, Regiao, Grupo))
salvar_tab(dist_regiao, tr("06_distribuicao_beta_por_regiao", "06_beta_distribution_by_region"))
salvar_fig(ggplot(dist_regiao, aes(Regiao, Pct, fill = Faixa)) + geom_col(width = 0.8) +
  facet_grid(Grupo ~ Classe, scales = "free_x", space = "free_x") +
  scale_fill_viridis_d(option = "C", direction = -1) +
  labs(x = NULL, y = tr("% dos sítios", "% of sites"), fill = tr("β médio", "Mean β")) +
  theme_minimal() + theme(axis.text.x = element_text(angle = 35, hjust = 1)),
  tr("06_distribuicao_beta_por_regiao", "06_beta_distribution_by_region"), w = 11, h = 7)

# onde estão os 1.000 sítios de menor p (LMA-s vs. SMD) em relação ao array
top_cpgs <- dmps |> filter(Contraste == "AMLvsMDS") |> slice_min(P.Value, n = 1000, with_ties = FALSE) |> pull(CpG)
comp <- bind_rows(regiao |> mutate(Conjunto = tr("Array (todos os sítios)", "Array (all sites)")),
                  regiao |> filter(CpG %in% top_cpgs) |> mutate(Conjunto = tr("1.000 sítios de menor p", "Top 1,000 sites"))) |>
  count(Conjunto, Regiao) |>
  mutate(Pct = 100 * n / sum(n), .by = Conjunto)
salvar_tab(comp, tr("06_distribuicao_array_vs_top1000", "06_distribution_array_vs_top1000"))
salvar_fig(ggplot(comp, aes(Regiao, Pct, fill = Conjunto)) + geom_col(position = position_dodge()) +
  labs(x = NULL, y = tr("% dos sítios", "% of sites"), fill = NULL) + theme_minimal(),
  tr("06_distribuicao_array_vs_top1000", "06_distribution_array_vs_top1000"))
resumo_regiao


## ----agrupamentos-------------------------------------------------------------
#| fig-cap: "Agrupamento hierárquico e por consenso (5.000 sítios de maior MAD) / Hierarchical and consensus clustering (top 5,000 MAD sites)."
mads <- apply(M_col, 1, mad)
mat <- M_col[order(mads, decreasing = TRUE)[1:5000], ]
hc <- hclust(dist(t(mat)), method = "ward.D2")
mat_cc <- sweep(mat, 1, apply(mat, 1, median))
set.seed(1234)
cc <- ConsensusClusterPlus(mat_cc, maxK = 6, reps = 1000, pItem = 0.8, pFeature = 1, clusterAlg = "hc",
                           distance = "euclidean", innerLinkage = "ward.D2", finalLinkage = "ward.D2",
                           seed = 1234, plot = "png", title = file.path(out, "figuras", "consenso"), verbose = FALSE)
# plot = "png": o próprio pacote salva em figuras/consenso/ as matrizes de consenso (k = 2 a 6), as curvas CDF,
# a delta area e o tracking plot
icl <- calcICL(cc, title = file.path(out, "figuras", "consenso"), plot = "png")

# critérios para escolher k
escolha_k <- tibble(k = 2:6,
                    PAC = map_dbl(2:6, \(k) { m <- cc[[k]]$consensusMatrix; mean(m[lower.tri(m)] > 0.1 & m[lower.tri(m)] < 0.9) }),
                    Menor_cluster = map_int(2:6, \(k) min(table(cc[[k]]$consensusClass))),
                    Menor_cluster_ok = Menor_cluster >= 5) |>                     # regra do estudo: clusters com ≥ 5 amostras
  left_join(as_tibble(icl$clusterConsensus) |>
              summarise(Consenso_medio = mean(clusterConsensus), Consenso_minimo = min(clusterConsensus), .by = k),
            by = "k")
salvar_tab(escolha_k, tr("08_escolha_de_k", "08_choice_of_k")); escolha_k
salvar_fig(escolha_k |>
  select(k, PAC, Consenso_medio, Menor_cluster) |>
  pivot_longer(-k, names_to = "Criterio", values_to = "valor") |>
  mutate(Criterio = c(PAC = tr("PAC (menor = melhor)", "PAC (lower = better)"),
                      Consenso_medio = tr("Consenso médio (maior = melhor)", "Mean consensus (higher = better)"),
                      Menor_cluster = tr("Menor cluster (nº de amostras)", "Smallest cluster (n samples)"))[Criterio]) |>
  ggplot(aes(k, valor)) + geom_line() + geom_point(size = 2.5) + facet_wrap(~ Criterio, scales = "free_y") +
  labs(x = "k", y = NULL) + theme_minimal(),
  tr("08_escolha_de_k", "08_choice_of_k"), w = 10, h = 3.5)

clusters <- tibble(Barcode = targetsFlt$Barcode, ID = targetsFlt$Sample_ID,
                   Grupo = factor(rot_grupo[as.character(targetsFlt$Group)], levels = rot_grupo[levels(targetsFlt$Group)]),
                   H    = factor(paste0("H", cutree(hc, 3)[Barcode])),
                   C    = factor(paste0("C", cc[[3]]$consensusClass[Barcode])),     # k = 3 (principal)
                   C_k4 = factor(paste0("C", cc[[4]]$consensusClass[Barcode])))     # k = 4 (complementar)
targetsFlt <- targetsFlt |> mutate(Cluster = clusters$H, ClusterCC = clusters$C, ClusterCC4 = clusters$C_k4)
salvar_tab(select(clusters, -Barcode), tr("08_clusters_por_amostra", "08_clusters_per_sample"))

# clusters x grupo diagnóstico
clusters |>
  pivot_longer(c(H, C, C_k4), names_to = "Agrupamento", values_to = "Cluster") |>
  count(Agrupamento, Cluster, Grupo) |>
  pivot_wider(names_from = Grupo, values_from = n, values_fill = 0, names_sort = TRUE) |>
  mutate(Arquivo = c(H = tr("08_cluster_hierarquico_x_grupo", "08_hierarchical_cluster_x_group"),
                     C = tr("08_cluster_consenso_x_grupo", "08_consensus_cluster_x_group"),
                     C_k4 = tr("08_cluster_consenso_k4_x_grupo", "08_consensus_cluster_k4_x_group"))[Agrupamento]) |>
  select(-Agrupamento) |>
  group_by(Arquivo) |>
  group_walk(\(tab, arq) salvar_tab(tab, arq$Arquivo))
salvar_fig(clusters |>
  pivot_longer(c(C, C_k4, H), names_to = "Agrupamento", values_to = "Cluster") |>
  mutate(Agrupamento = c(C = tr("Consenso k = 3", "Consensus k = 3"), C_k4 = tr("Consenso k = 4", "Consensus k = 4"),
                         H = tr("Hierárquico", "Hierarchical"))[Agrupamento]) |>
  ggplot(aes(Cluster, fill = Grupo)) + geom_bar() + facet_wrap(~ Agrupamento, scales = "free_x") +
  scale_fill_manual(values = pal_rot) + labs(y = tr("Amostras", "Samples"), fill = tr("Grupo", "Group")) + theme_minimal(),
  tr("08_clusters_x_grupo", "08_clusters_x_group"), w = 10, h = 4)

# matrizes de consenso k = 3 e k = 4 em alta resolução, com rótulos traduzidos (as do pacote estão em figuras/consenso/)
cores_k4 <- c(C1 = "#8DA0CB", C2 = "#FC8D62", C3 = "#66C2A5", C4 = "#E78AC3")
cm_k3 <- cc[[3]]$consensusMatrix; dimnames(cm_k3) <- list(colnames(mat_cc), colnames(mat_cc)); ord_k3 <- cc[[3]]$consensusTree$order
an_k3 <- data.frame(row.names = colnames(mat_cc), Cluster = paste0("C", cc[[3]]$consensusClass))
names(an_k3) <- tr("Cluster de consenso", "Consensus cluster")
pheatmap(cm_k3[ord_k3, ord_k3], cluster_rows = FALSE, cluster_cols = FALSE, show_rownames = FALSE, show_colnames = FALSE,
         color = colorRampPalette(c("white", "#08306B"))(50), annotation_col = an_k3,
         annotation_colors = setNames(list(cores_k4[1:3]), names(an_k3)),
         main = tr("Matriz de consenso (k = 3)", "Consensus matrix (k = 3)"),
         filename = file.path(out, "figuras", tr("08_consenso_matriz_k3.png", "08_consensus_matrix_k3.png")), width = 7, height = 6)
cm_k4 <- cc[[4]]$consensusMatrix; dimnames(cm_k4) <- list(colnames(mat_cc), colnames(mat_cc)); ord_k4 <- cc[[4]]$consensusTree$order
an_k4 <- data.frame(row.names = colnames(mat_cc), Cluster = paste0("C", cc[[4]]$consensusClass))
names(an_k4) <- tr("Cluster de consenso", "Consensus cluster")
pheatmap(cm_k4[ord_k4, ord_k4], cluster_rows = FALSE, cluster_cols = FALSE, show_rownames = FALSE, show_colnames = FALSE,
         color = colorRampPalette(c("white", "#08306B"))(50), annotation_col = an_k4,
         annotation_colors = setNames(list(cores_k4), names(an_k4)),
         main = tr("Matriz de consenso (k = 4)", "Consensus matrix (k = 4)"),
         filename = file.path(out, "figuras", tr("08_consenso_matriz_k4.png", "08_consensus_matrix_k4.png")), width = 7, height = 6)

# heatmap anotado dos 5.000 sítios (k = 3 e k = 4)
anot_heat <- data.frame(row.names = targetsFlt$Barcode,
  a = rot_grupo[as.character(targetsFlt$Group)], b = targetsFlt$Blast_pct,
  c = val(targetsFlt$Karyotype_status), d = val(targetsFlt$Transfusion_dependence),
  e = val(targetsFlt$Death), f = as.character(targetsFlt$ClusterCC))
names(anot_heat) <- c(tr("Grupo", "Group"), tr("Blastos (%)", "Blasts (%)"), tr("Cariótipo", "Karyotype"),
                      tr("Dependência transfusional", "Transfusion dependence"), tr("Óbito", "Death"),
                      tr("Cluster de consenso", "Consensus cluster"))
cores_heat <- setNames(list(pal_rot,
  colorRampPalette(c("white", "#54278F"))(20),
  setNames(c("#BDD7E7", "#08519C"), val(c("Normal", "Alterado"))),
  setNames(c("#FEE0D2", "#CB181D"), val(c("Não", "Sim"))),
  setNames(c("#D9D9D9", "#252525"), val(c("Não", "Sim"))),
  cores_k4[1:3]), names(anot_heat))
pheatmap(mat[, targetsFlt$Barcode], scale = "row", show_rownames = FALSE, show_colnames = FALSE,
         annotation_col = anot_heat, annotation_colors = cores_heat, clustering_method = "ward.D2",
         main = tr("5.000 sítios CpG de maior MAD (valor M padronizado por sítio)",
                   "Top 5,000 MAD CpG sites (M value, scaled per site)"),
         filename = file.path(out, "figuras", "08_heatmap_top5000.png"), width = 10, height = 7)
anot_heat[[ncol(anot_heat)]] <- as.character(targetsFlt$ClusterCC4)
cores_heat[[length(cores_heat)]] <- cores_k4
pheatmap(mat[, targetsFlt$Barcode], scale = "row", show_rownames = FALSE, show_colnames = FALSE,
         annotation_col = anot_heat, annotation_colors = cores_heat, clustering_method = "ward.D2",
         main = tr("5.000 sítios CpG de maior MAD — consenso k = 4",
                   "Top 5,000 MAD CpG sites — consensus k = 4"),
         filename = file.path(out, "figuras", "08_heatmap_top5000_k4.png"), width = 10, height = 7)

abrev <- c(MDS_LOW = tr("BR", "LR"), MDS_HIGH = tr("AR", "HR"), AML = tr("LMA", "sAML"))
png(file.path(out, "figuras", tr("08_dendrograma.png", "08_dendrogram.png")), width = 2400, height = 1300, res = 220)
plot(hc, labels = paste0(targetsFlt$Sample_ID, "-", abrev[as.character(targetsFlt$Group)]),
     main = tr("Agrupamento hierárquico (Ward)", "Hierarchical clustering (Ward)"), xlab = "", sub = "",
     ylab = tr("Distância", "Distance"))
invisible(dev.off())
if (PT) saveRDS(list(cc = cc, hc = hc, mat = mat, targetsFlt = targetsFlt, escolha_k = escolha_k),
                "intermediarios/02_agrupamentos.rds")
count(clusters, C); count(clusters, C_k4)


## ----clusters-clinica---------------------------------------------------------
num_v <- c("Blast_pct", "Age", "Hemoglobin", "Platelets", "Segmented_neutrophils")
cat_v <- c("Group", "Sex", "Karyotype_status", "Karyotype_Complex", "Cellularity",
           "Transfusion_dependence", "Death", "Loss_of_Y")
clinica <- targetsFlt |>
  select(Barcode, Cluster, ClusterCC, ClusterCC4, all_of(num_v), all_of(cat_v)) |>
  mutate(across(all_of(cat_v), as.character)) |>
  pivot_longer(c(Cluster, ClusterCC, ClusterCC4), names_to = "Agrupamento", values_to = "cl")

testes_num <- clinica |>
  pivot_longer(all_of(num_v), names_to = "Variavel", values_to = "valor") |>
  filter(!is.na(valor)) |>
  summarise(Teste = "Kruskal-Wallis", n = n(), n_menor_cluster = min(table(as.character(cl))),
            p = kruskal.test(valor ~ factor(cl))$p.value, .by = c(Agrupamento, Variavel))
testes_cat <- clinica |>
  pivot_longer(all_of(cat_v), names_to = "Variavel", values_to = "valor") |>
  filter(!is.na(valor)) |>
  summarise(Teste = "Fisher (Monte Carlo)", n = n(), n_menor_cluster = min(table(as.character(cl))),
            p = { set.seed(1234); fisher.test(table(valor, factor(cl)), simulate.p.value = TRUE, B = 1e5)$p.value },
            .by = c(Agrupamento, Variavel))

testes_clinica <- bind_rows(testes_num, testes_cat) |>
  mutate(Variavel = rot_var[Variavel], p = signif(p, 2)) |>
  arrange(Agrupamento, p)
testes_clinica |>
  mutate(Arquivo = c(Cluster = tr("09_cluster_hierarquico_vs_clinica", "09_hierarchical_cluster_vs_clinical"),
                     ClusterCC = tr("09_cluster_consenso_vs_clinica", "09_consensus_cluster_vs_clinical"),
                     ClusterCC4 = tr("09_cluster_consenso_k4_vs_clinica", "09_consensus_cluster_k4_vs_clinical"))[Agrupamento]) |>
  select(-Agrupamento) |>
  set_names(tr(c("Variável", "Teste", "n", "n_menor_cluster", "p", "Arquivo"),
               c("Variable", "Test", "n", "n_smallest_cluster", "p", "Arquivo"))) |>
  group_by(Arquivo) |>
  group_walk(\(tab, arq) salvar_tab(tab, arq$Arquivo))
testes_clinica

# figuras: p-valores de todos os testes; variáveis numéricas e categóricas por cluster (k = 3)
salvar_fig(testes_clinica |>
  mutate(Agrupamento = c(Cluster = tr("Hierárquico", "Hierarchical"), ClusterCC = tr("Consenso k = 3", "Consensus k = 3"),
                         ClusterCC4 = tr("Consenso k = 4", "Consensus k = 4"))[Agrupamento]) |>
  ggplot(aes(Agrupamento, reorder(Variavel, -p), fill = -log10(p))) + geom_tile(colour = "white") +
  geom_text(aes(label = format(p, decimal.mark = tr(",", "."))), size = 3) +
  scale_fill_gradient(low = "white", high = "firebrick", name = "-log10(p)") +
  labs(x = NULL, y = NULL) + theme_minimal(),
  tr("09_clusters_x_clinica_p", "09_clusters_x_clinical_p"), w = 7, h = 5)
salvar_fig(targetsFlt |>
  select(ClusterCC, all_of(num_v)) |>
  pivot_longer(-ClusterCC, names_to = "Variavel", values_to = "valor") |>
  filter(!is.na(valor)) |>
  mutate(Variavel = rot_var[Variavel]) |>
  ggplot(aes(ClusterCC, valor, fill = ClusterCC)) + geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.15, size = 1) +
  facet_wrap(~ Variavel, scales = "free_y") + scale_fill_manual(values = cores_k4[1:3], guide = "none") +
  labs(x = tr("Cluster de consenso (k = 3)", "Consensus cluster (k = 3)"), y = NULL) + theme_minimal(),
  tr("09_clinica_numerica_por_cluster", "09_numeric_clinical_by_cluster"), w = 10, h = 6)
salvar_fig(targetsFlt |>
  select(ClusterCC, all_of(cat_v)) |>
  mutate(Group = rot_grupo[as.character(Group)], across(all_of(cat_v), val)) |>
  pivot_longer(-ClusterCC, names_to = "Variavel", values_to = "valor") |>
  filter(!is.na(valor)) |>
  mutate(Variavel = rot_var[Variavel]) |>
  ggplot(aes(ClusterCC, fill = valor)) + geom_bar(position = "fill") + facet_wrap(~ Variavel) +
  labs(x = tr("Cluster de consenso (k = 3)", "Consensus cluster (k = 3)"), y = tr("Proporção", "Proportion"), fill = NULL) +
  theme_minimal(),
  tr("09_clinica_categorica_por_cluster", "09_categorical_clinical_by_cluster"), w = 11, h = 7)

g <- ggplot(tibble(PC1 = pcs[, 1], PC2 = pcs[, 2], Blastos = targetsFlt$Blast_pct,
                   Grupo = rot_grupo[as.character(targetsFlt$Group)]),
            aes(PC1, PC2, colour = Blastos, shape = Grupo)) + geom_point(size = 3) +
  scale_colour_viridis_c(option = "C", na.value = "grey70") +
  labs(colour = tr("Blastos (%)", "Blasts (%)"), shape = tr("Grupo", "Group")) + theme_minimal()
salvar_fig(g, tr("09_PCA_por_blastos", "09_PCA_by_blasts"))


## ----sensibilidade------------------------------------------------------------
# (1) o chip explica os sítios nominais mais fortes?
top50 <- dmps |> filter(Contraste == "AMLvsLOW") |> slice_min(P.Value, n = 50, with_ties = FALSE) |> pull(CpG)
pc1 <- prcomp(t(betas_dmp[top50, ]))$x[, 1]
r2_top50 <- summary(lm(pc1 ~ targetsFlt$Sentrix_ID))$r.squared

# (2) sem as amostras 12 e 26 (excluídas na versão anterior como outliers da PCA; mesmos sítios da análise)
tg <- targetsFlt |> filter(!Sample_ID %in% c(12, 26)) |> mutate(Sex = droplevels(Sex), Sentrix_ID = droplevels(Sentrix_ID))
Dx <- model.matrix(~ 0 + Doenca + Sex + Sentrix_ID, data = tg); colnames(Dx) <- make.names(colnames(Dx))
fx <- eBayes(contrasts.fit(lmFit(M_col[, tg$Barcode], Dx), makeContrasts(AMLvsMDS = DoencaAML - DoencaMDS, levels = Dx)))
n_out <- sum(decideTests(fx, p.value = 0.05) != 0)

# (3) blastos como covariável (SMD baixo risco vs. LMA-s)
tb_bl <- targetsFlt |> filter(!is.na(Blast_pct)) |> mutate(Sex = droplevels(Sex), Sentrix_ID = droplevels(Sentrix_ID))
Db <- model.matrix(~ 0 + Group + Sex + Sentrix_ID + Blast_pct, data = tb_bl); colnames(Db) <- make.names(colnames(Db))
fb <- eBayes(contrasts.fit(lmFit(M_col[, tb_bl$Barcode], Db), makeContrasts(AMLvsLOW = GroupAML - GroupMDS_LOW, levels = Db)))
n_bl <- sum(decideTests(fb, p.value = 0.05) != 0)

sens <- tibble(
  a = c(tr("Sem as amostras 12 e 26 (LMA-s vs. SMD)", "Without samples 12 and 26 (sAML vs. MDS)"),
        tr("Blastos como covariável (LMA-s vs. SMD baixo risco)", "Blasts as covariate (sAML vs. lower-risk MDS)"),
        tr("PC1 dos 50 sítios de menor p explicado pelo chip (R²)", "PC1 of top-50 sites explained by chip (R²)")),
  n = c(nrow(tg), nrow(tb_bl), ncol(M_col)),
  r = c(n_out, n_bl, round(r2_top50, 2))) |>
  set_names(c(tr("Análise", "Analysis"), "n", tr("Resultado (DMPs FDR < 0,05 ou R²)", "Result (DMPs FDR < 0.05 or R²)")))
salvar_tab(sens, tr("10_sensibilidade", "10_sensitivity")); sens


## ----epidish------------------------------------------------------------------
fr <- epidish(beta.m = betas_dmp, ref.m = centDHSbloodDMC.m, method = "RPC")$estF
ep <- tibble(Barcode = rownames(fr), as_tibble(round(fr, 4))) |>
  left_join(select(clusters, Barcode, ID, Grupo, C, C_k4), by = "Barcode") |>
  left_join(select(targetsFlt, Barcode, Blastos = Blast_pct), by = "Barcode") |>
  relocate(ID, Grupo, Blastos, C, C_k4, .after = Barcode)
salvar_tab(select(ep, -Barcode), tr("11_composicao_celular_EpiDISH", "11_cell_composition_EpiDISH"))

# neutrófilos x grupo e x blastos (como antes)
kw <- kruskal.test(Neutro ~ Grupo, data = ep)$p.value
sp <- cor.test(ep$Neutro, ep$Blastos, method = "spearman", exact = FALSE)
epi <- tibble(Teste = c(tr("Neutrófilos entre grupos (Kruskal-Wallis)", "Neutrophils across groups (Kruskal-Wallis)"),
                        tr("Neutrófilos × blastos (Spearman)", "Neutrophils × blasts (Spearman)")),
              n = c(nrow(ep), sum(!is.na(ep$Blastos))), rho = c(NA, round(unname(sp$estimate), 2)),
              p = signif(c(kw, sp$p.value), 2))
names(epi)[1] <- tr("Teste", "Test")
salvar_tab(epi, tr("11_EpiDISH_testes", "11_EpiDISH_tests")); epi
salvar_fig(ggplot(ep, aes(Blastos, Neutro, colour = Grupo)) + geom_point(size = 3) +
  geom_smooth(aes(group = 1), method = "lm", se = FALSE, colour = "grey40", linetype = "dashed") +
  scale_colour_manual(values = pal_rot) +
  labs(x = tr("Blastos (%)", "Blasts (%)"), y = tr("Fração estimada de neutrófilos", "Estimated neutrophil fraction"),
       colour = tr("Grupo", "Group"),
       subtitle = paste0("Spearman ρ = ", format(round(sp$estimate, 2)), "; p = ", format(signif(sp$p.value, 2)))) +
  theme_minimal(), tr("11_EpiDISH_neutrofilos_vs_blastos", "11_EpiDISH_neutrophils_vs_blasts"))

# coerência: cada tipo celular entre os clusters de consenso (k = 3 e k = 4)
celulas <- colnames(fr)
coerencia <- ep |>
  pivot_longer(all_of(celulas), names_to = "Celula", values_to = "Fracao") |>
  pivot_longer(c(C, C_k4), names_to = "Agrupamento", values_to = "Cluster")
testes_celulas <- coerencia |>
  summarise(n_menor_cluster = min(table(as.character(Cluster))), p = signif(kruskal.test(Fracao ~ factor(as.character(Cluster)))$p.value, 2),
            .by = c(Agrupamento, Celula)) |>
  arrange(Agrupamento, p)
salvar_tab(testes_celulas, tr("11_EpiDISH_x_clusters", "11_EpiDISH_x_clusters")); testes_celulas
salvar_fig(ggplot(filter(coerencia, Agrupamento == "C"), aes(Cluster, Fracao, fill = Cluster)) +
  geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.15, size = 1) + facet_wrap(~ Celula, scales = "free_y") +
  scale_fill_manual(values = cores_k4[1:3]) +
  labs(x = tr("Cluster de consenso (k = 3)", "Consensus cluster (k = 3)"), y = tr("Fração estimada", "Estimated fraction")) +
  theme_minimal() + theme(legend.position = "none"),
  tr("11_EpiDISH_por_cluster", "11_EpiDISH_by_cluster"), w = 10, h = 7)


## ----ngs-metilacao------------------------------------------------------------
genes_painel <- c("ASXL1", "DNMT3A", "FLT3", "IDH1", "IDH2", "KMT2A", "SF3B1", "SRSF2", "TET2", "TP53")
classes_cod <- c("Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del",
                 "In_Frame_Ins", "Splice_Site", "Translation_Start_Site", "Nonstop_Mutation")
mutacoes <- read.delim(params$maf, comment.char = "#", colClasses = "character") |>
  filter(Hugo_Symbol %in% genes_painel, Variant_Classification %in% classes_cod,
         as.numeric(t_vaf) >= 0.02, as.numeric(t_alt_count) >= 10) |>
  distinct(ID_REDCAP = Tumor_Sample_Barcode, Gene = Hugo_Symbol)
amostras <- read_csv(params$pdata, show_col_types = FALSE) |>
  transmute(Barcode, ID_REDCAP = as.character(ID_REDCAP)) |>
  inner_join(select(targetsFlt, Barcode, Group), by = "Barcode") |>
  mutate(Grupo = factor(rot_grupo[as.character(Group)], levels = names(pal_rot)))
stopifnot(nrow(amostras) == ncol(betas_dmp))

# (a) promotor dos 10 genes: sítios anotados ao gene (Illumina) com região TSS200 ou TSS1500
promotor <- anot |>
  filter(str_detect(Regiao_gene, "TSS")) |>
  separate_longer_delim(Gene, ";") |>
  filter(Gene %in% genes_painel) |>
  distinct(CpG, Gene)
beta_promotor <- as_tibble(betas_dmp[unique(promotor$CpG), ], rownames = "CpG") |>
  pivot_longer(-CpG, names_to = "Barcode", values_to = "beta") |>
  inner_join(promotor, by = "CpG", relationship = "many-to-many") |>
  summarise(beta = mean(beta), Sitios = n_distinct(CpG), .by = c(Gene, Barcode)) |>
  left_join(amostras, by = "Barcode") |>
  left_join(mutate(mutacoes, Mutado = TRUE), by = c("ID_REDCAP", "Gene")) |>
  mutate(Mutado = replace_na(Mutado, FALSE))
testes_promotor <- beta_promotor |>
  summarise(Sitios = first(Sitios), Mutados = sum(Mutado), beta_mediano = round(median(beta), 3),
            p = kruskal.test(beta ~ Grupo)$p.value, .by = Gene) |>
  mutate(FDR = p.adjust(p, "BH"), across(c(p, FDR), \(x) signif(x, 2))) |>
  arrange(p)
salvar_tab(testes_promotor, tr("14_promotor_genes_painel_por_grupo", "14_panel_gene_promoter_by_group")); testes_promotor
salvar_fig(ggplot(beta_promotor, aes(Grupo, beta, fill = Grupo)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(aes(shape = Mutado), width = 0.15, size = 1.8) +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), labels = tr(c("não mutado", "mutado no gene"), c("wild-type", "mutated in gene"))) +
  scale_fill_manual(values = pal_rot, guide = "none") + facet_wrap(~ Gene, nrow = 2) +
  labs(x = NULL, y = tr("β médio do promotor (TSS200 + TSS1500)", "Mean promoter β (TSS200 + TSS1500)"), shape = NULL) +
  theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom"),
  tr("14_promotor_genes_painel", "14_panel_gene_promoters"), w = 11, h = 6)

# (b) metilação global por categoria de ilha CpG: mutados × não mutados em TET2, IDH1/2 e DNMT3A
rot_ilha_ngs <- c(Island = tr("Ilha CpG", "CpG island"), Shore = "Shore", Shelf = "Shelf", OpenSea = "Open sea")
ilha <- anot |>
  transmute(CpG, Ilha = factor(rot_ilha_ngs[if_else(is.na(Ilha_CpG) | Ilha_CpG == "", "OpenSea", Ilha_CpG)], levels = rot_ilha_ngs))
beta_global <- ilha |>
  reframe(Barcode = colnames(betas_dmp), beta = colMeans(betas_dmp[CpG, ]), .by = Ilha)
status_reg <- amostras |>
  mutate(TET2 = ID_REDCAP %in% mutacoes$ID_REDCAP[mutacoes$Gene == "TET2"],
         `IDH1/2` = ID_REDCAP %in% mutacoes$ID_REDCAP[mutacoes$Gene %in% c("IDH1", "IDH2")],
         DNMT3A = ID_REDCAP %in% mutacoes$ID_REDCAP[mutacoes$Gene == "DNMT3A"]) |>
  pivot_longer(c(TET2, `IDH1/2`, DNMT3A), names_to = "Regulador", values_to = "Mutado")
global_reg <- inner_join(beta_global, status_reg, by = "Barcode", relationship = "many-to-many")
testes_global <- global_reg |>
  summarise(Mutados = sum(Mutado), beta_mutados = round(median(beta[Mutado]), 3),
            beta_nao_mutados = round(median(beta[!Mutado]), 3),
            p = wilcox.test(beta ~ Mutado, exact = FALSE)$p.value, .by = c(Regulador, Ilha)) |>
  mutate(FDR = p.adjust(p, "BH"), across(c(p, FDR), \(x) signif(x, 2)))
salvar_tab(testes_global, tr("14_metilacao_global_x_reguladores", "14_global_methylation_x_regulators")); testes_global
salvar_fig(ggplot(global_reg, aes(Mutado, beta, fill = Mutado)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) + geom_jitter(aes(colour = Grupo), width = 0.15, size = 1.5) +
  facet_grid(Ilha ~ Regulador, scales = "free_y") +
  scale_x_discrete(labels = tr(c("não mutado", "mutado"), c("wild-type", "mutated"))) +
  scale_fill_manual(values = c(`FALSE` = "grey85", `TRUE` = "grey55"), guide = "none") +
  scale_colour_manual(values = pal_rot) +
  labs(x = NULL, y = tr("β médio da amostra", "Sample mean β"), colour = tr("Grupo", "Group")) + theme_minimal(),
  tr("14_metilacao_global_x_reguladores", "14_global_methylation_x_regulators"), w = 9, h = 8)


## ----caracterizacao-----------------------------------------------------------
# Cada cluster de consenso vs. a média dos demais clusters (limma, todos os sítios). Regras (ver DECISOES.md):
#  1. Sítios do cluster = todos com FDR < 0,05; se forem menos de 20, os 500 de menor p (coluna Selecao diz qual valeu).
#  2. Genes = genes desses mesmos sítios (anotação da Illumina, UCSC_RefGene_Name, sem repetição).
#  3. Direção: logFC > 0 = hipermetilado no cluster; logFC < 0 = hipometilado.
#  4. Universo do enriquecimento = todos os sítios testados (12_universo_sondas) e seus genes (12_universo_genes).
#  5. DeltaBeta = β médio do cluster − média dos β médios dos demais (o mesmo contraste do limma, aplicado ao β).
#  6. Listas "_db20": sítios da regra 1 com |DeltaBeta| ≥ 0,20 e DeltaBeta com o mesmo sinal do logFC.
stopifnot(identical(rownames(betas_dmp), rownames(M_col)), identical(colnames(betas_dmp), colnames(M_col)))
regra_fdr <- tr("FDR < 0,05", "FDR < 0.05")
regra_500 <- tr("500 menores p (FDR < 0,05 em < 20 sondas)", "500 lowest p (FDR < 0.05 in < 20 probes)")
nomes_en  <- c(Gene_region = "Regiao_gene", CpG_island = "Ilha_CpG", Direction = "Direcao", Selection = "Selecao",
               n_samples = "n_amostras", Probes = "Sondas", Probes_hyper = "Sondas_hiper", Probes_hypo = "Sondas_hipo",
               Genes_hyper = "Genes_hiper", Genes_hypo = "Genes_hipo", Probes_db20 = "Sondas_db20",
               Probes_hyper_db20 = "Sondas_hiper_db20", Probes_hypo_db20 = "Sondas_hipo_db20",
               Genes_hyper_db20 = "Genes_hiper_db20", Genes_hypo_db20 = "Genes_hipo_db20")
if (PT) nomes_en <- character()                                       # na tese as colunas ficam em português

# ---- universo: todos os sítios testados, com gene e região ----
anota <- select(anot, CpG, Gene, Regiao_gene, Ilha_CpG, chr, pos)
salvar_tab(rename(anota, any_of(nomes_en)), tr("12_universo_sondas", "12_universe_probes"))
salvar_tab(anota |> separate_longer_delim(Gene, ";") |> filter(Gene != "") |> distinct(Gene) |> arrange(Gene),
           tr("12_universo_genes", "12_universe_genes"))

# ---- limma: um contraste por cluster (cluster − média dos demais), em M (teste) e em β (DeltaBeta) ----
des_k3  <- model.matrix(~ 0 + ClusterCC, data = targetsFlt); colnames(des_k3) <- levels(targetsFlt$ClusterCC)
cont_k3 <- makeContrasts(C1 = C1 - (C2 + C3)/2, C2 = C2 - (C1 + C3)/2, C3 = C3 - (C1 + C2)/2, levels = des_k3)
fit_k3  <- eBayes(contrasts.fit(lmFit(M_col, des_k3), cont_k3))
db_k3   <- contrasts.fit(lmFit(betas_dmp, des_k3), cont_k3)$coefficients          # DeltaBeta: sítios x clusters

des_k4  <- model.matrix(~ 0 + ClusterCC4, data = targetsFlt); colnames(des_k4) <- levels(targetsFlt$ClusterCC4)
cont_k4 <- makeContrasts(C1 = C1 - (C2 + C3 + C4)/3, C2 = C2 - (C1 + C3 + C4)/3,
                         C3 = C3 - (C1 + C2 + C4)/3, C4 = C4 - (C1 + C2 + C3)/3, levels = des_k4)
fit_k4  <- eBayes(contrasts.fit(lmFit(M_col, des_k4), cont_k4))
db_k4   <- contrasts.fit(lmFit(betas_dmp, des_k4), cont_k4)$coefficients

# ---- resultados: uma linha por sítio x cluster (tabela do limma de cada cluster, ordenada por p) ----
resultados <- bind_rows(
  map(colnames(cont_k3), \(cl) topTable(fit_k3, coef = cl, number = Inf, sort.by = "P") |> rownames_to_column("CpG") |>
        mutate(Lista = "12_cluster", Cluster = cl, n_amostras = sum(targetsFlt$ClusterCC == cl), DeltaBeta = db_k3[CpG, cl])),
  map(colnames(cont_k4), \(cl) topTable(fit_k4, coef = cl, number = Inf, sort.by = "P") |> rownames_to_column("CpG") |>
        mutate(Lista = "12_k4_cluster", Cluster = cl, n_amostras = sum(targetsFlt$ClusterCC4 == cl), DeltaBeta = db_k4[CpG, cl])))

# ---- selecionados: sítios de cada cluster pela regra 1, com direção e anotação ----
selecionados <- resultados |>
  group_by(Lista, Cluster) |>
  mutate(Selecao = if_else(sum(adj.P.Val < 0.05) < 20, regra_500, regra_fdr)) |>
  filter(if_else(Selecao == regra_fdr, adj.P.Val < 0.05, row_number() <= 500)) |>
  ungroup() |>
  mutate(Direcao = if_else(logFC > 0, dir_lbl[1], dir_lbl[2])) |>
  left_join(anota, by = "CpG")

# ---- conjuntos: todos os selecionados (Corte "") e os com |DeltaBeta| ≥ 0,20 e mesmo sinal do logFC (Corte "_db20") ----
conjuntos <- bind_rows(selecionados |> mutate(Corte = ""),
                       selecionados |> filter(abs(DeltaBeta) >= 0.20, sign(DeltaBeta) == sign(logFC)) |> mutate(Corte = "_db20"))

# ---- arquivos de sítios (ex.: 12_clusterC1_sitios_CpG_db20.csv) ----
conjuntos |>
  mutate(Arquivo = str_c(Lista, Cluster, tr("_sitios_CpG", "_CpG_sites"), Corte)) |>
  select(Arquivo, CpG, Gene, Regiao_gene, Ilha_CpG, chr, pos, logFC, DeltaBeta, AveExpr, t, P.Value, adj.P.Val, Direcao, Selecao) |>
  rename(any_of(nomes_en)) |>
  group_by(Arquivo) |>
  group_walk(\(tab, arq) salvar_tab(tab, arq$Arquivo))

# ---- arquivos de genes dos mesmos sítios: todos e por direção (ex.: 12_clusterC1_genes.csv, 12_clusterC1_genes_hiper_db20.csv) ----
conjuntos |>
  separate_longer_delim(Gene, ";") |>
  filter(Gene != "") |>
  mutate(Todos = str_c(Lista, Cluster, "_genes", Corte),
         Por_direcao = str_c(Lista, Cluster, "_genes_", Direcao, Corte)) |>
  pivot_longer(c(Todos, Por_direcao), values_to = "Arquivo") |>
  distinct(Arquivo, Gene) |>
  arrange(Arquivo, Gene) |>
  group_by(Arquivo) |>
  group_walk(\(tab, arq) salvar_tab(tab, arq$Arquivo))

# ---- resumo: nº de amostras, sítios e genes por cluster, direção e corte (12_cluster_resumo, 12_k4_cluster_resumo) ----
resumo <- conjuntos |>
  separate_longer_delim(Gene, ";") |>
  summarise(Sondas       = n_distinct(CpG),
            Sondas_hiper = n_distinct(CpG[Direcao == dir_lbl[1]]),
            Sondas_hipo  = n_distinct(CpG[Direcao == dir_lbl[2]]),
            Genes        = n_distinct(Gene[Gene != ""]),
            Genes_hiper  = n_distinct(Gene[Gene != "" & Direcao == dir_lbl[1]]),
            Genes_hipo   = n_distinct(Gene[Gene != "" & Direcao == dir_lbl[2]]),
            .by = c(Lista, Cluster, n_amostras, Selecao, Corte)) |>
  pivot_wider(names_from = Corte, values_from = Sondas:Genes_hipo, names_glue = "{.value}{Corte}",
              names_vary = "slowest", values_fill = 0) |>
  rename(any_of(nomes_en))
resumo |>
  group_by(Lista) |>
  group_walk(\(tab, arq) salvar_tab(tab, str_c(arq$Lista, tr("_resumo", "_summary"))))
resumo
salvar_fig(conjuntos |>
  summarise(Sitios = n_distinct(CpG), .by = c(Lista, Cluster, Direcao, Corte)) |>
  mutate(k = if_else(str_detect(Lista, "k4"), "k = 4", "k = 3"),
         Corte = if_else(Corte == "", tr("FDR < 0,05", "FDR < 0.05"), tr("FDR < 0,05 e |Δβ| ≥ 0,20", "FDR < 0.05 and |Δβ| ≥ 0.20"))) |>
  ggplot(aes(Cluster, Sitios, fill = Direcao)) + geom_col(position = "dodge") +
  facet_grid(Corte ~ k, scales = "free_x") + scale_y_log10() +
  labs(y = tr("Sítios (escala log)", "Sites (log scale)"), fill = tr("Direção", "Direction")) + theme_minimal(),
  tr("12_sitios_por_cluster", "12_sites_per_cluster"), w = 9, h = 6)


## ----enriquecimento-----------------------------------------------------------
# o missMethyl e o KnowYourCG não reconhecem o prefixo do sítio: usa-se o nome da 1ª réplica (cg12523526 -> cg12523526_BC21)
kegg <- readRDS(params$kegg)
col_dir <- tr("Direcao", "Direction")
mapa <- anot |> filter(!is.na(Sonda)) |> select(CpG, Sonda)

listas <- list.files(file.path(out, "tabelas"), pattern = tr("_sitios_CpG(_db20)?\\.csv$", "_CpG_sites(_db20)?\\.csv$"),
                     full.names = TRUE) |>
  set_names(\(f) basename(f) |> str_remove("^12_") |> str_remove(tr("_sitios_CpG", "_CpG_sites")) |> str_remove("\\.csv$")) |>
  map(\(f) read_csv(f, show_col_types = FALSE)) |>
  list_rbind(names_to = "Lista") |>
  inner_join(mapa, by = "CpG") |>
  rename(Direcao = all_of(col_dir)) |>
  summarise(Sondas  = n(),
            Genes   = n_distinct(unlist(str_split(Gene, ";")), na.rm = TRUE),
            sondas  = list(Sonda),
            .by = c(Lista, Direcao))

# GO e KEGG em série (map): em paralelo (bplapply com fork) a rodada de 12/12/2026 morreu neste chunk sem erro;
# o gometh consulta o GO.db/org.Hs.eg.db (SQLite), que não é seguro em processos criados por fork. Mesmo resultado, mais lento.
# O KnowYourCG continua em paralelo, como no chunk kycg-dmps, que rodou sem problema.
resultados_enr <- listas |>
  filter(Genes >= 10) |>
  mutate(GO   = map(sondas, \(s) gometh(s, universo_sondas, collection = "GO", array.type = "EPIC_V2") |>
                                rownames_to_column("ID"), .progress = TRUE),
         KEGG = map(sondas, \(s) gsameth(s, universo_sondas, collection = kegg$idList, array.type = "EPIC_V2") |>
                                rownames_to_column("ID") |>
                                left_join(kegg$idTable, by = c("ID" = "PathwayID")) |>
                                rename(TERM = Description), .progress = TRUE),
         KYCG = BiocParallel::bplapply(sondas, \(s) testEnrichment(s, databases = bancos_kycg, universe = universo_sondas,
                                                platform = "EPICv2", silent = TRUE), BPPARAM = paralelo))

# GO e KEGG: um arquivo por lista (termos com P < 0,05)
go_kegg <- resultados_enr |>
  select(Lista, Direcao, GO, KEGG) |>
  pivot_longer(c(GO, KEGG), names_to = "Colecao", values_to = "res") |>
  unnest(res) |>
  select(Lista, Direcao, Colecao, ID, TERM, N, DE, P.DE, FDR)
go_kegg |>
  filter(P.DE < 0.05) |>
  arrange(P.DE) |>
  mutate(Arquivo = str_c("13_", Lista, "_", Direcao)) |>
  group_by(Arquivo) |>
  group_walk(\(tab, arq) salvar_tab(tab, arq$Arquivo))

# KnowYourCG: uma tabela com os resultados FDR < 0,05 de todas as listas
kycg_clusters <- resultados_enr |>
  select(Lista, Direcao, KYCG) |>
  unnest(KYCG) |>
  select(Lista, Direcao, group, dbname, estimate, overlap, nD, FDR)
salvar_tab(kycg_clusters |> filter(FDR < 0.05) |> arrange(Lista, Direcao, FDR), tr("13_kycg_clusters", "13_kycg_clusters"))

# figuras: os 15 termos GO/KEGG de menor FDR de cada lista (só listas com termo FDR < 0,05) e o KYCG_plotDot de cada lista
go_kegg |>
  filter(FDR < 0.05) |>
  slice_min(FDR, n = 15, with_ties = FALSE, by = c(Lista, Direcao)) |>
  mutate(Arquivo = str_c("13_", Lista, "_", Direcao)) |>
  nest(.by = Arquivo) |>
  pwalk(\(Arquivo, data) salvar_fig(   # pwalk: sem lista com FDR < 0,05, não faz nada (o group_walk dava erro)
    ggplot(data, aes(-log10(FDR), reorder(str_trunc(TERM, 60), -FDR), size = DE, colour = Colecao)) + geom_point() +
      labs(x = "-log10(FDR)", y = NULL, size = tr("Genes na lista", "Genes in list"), colour = NULL) + theme_minimal(),
    Arquivo, w = 9, h = 6))
resultados_enr |>
  filter(map_lgl(KYCG, \(r) any(r$FDR < 0.05, na.rm = TRUE))) |>
  mutate(Arquivo = str_c("13_kycg_", Lista, "_", Direcao, ".png")) |>
  select(Arquivo, KYCG) |>
  pwalk(\(Arquivo, KYCG) ggsave(file.path(out, "figuras", "kycg", Arquivo), KYCG_plotDot(KYCG), width = 8, height = 6, dpi = 300))

# resumo: nº de termos FDR < 0,05 por lista e coleção
resumo_enr <- listas |>
  select(Lista, Direcao, Sondas, Genes) |>
  left_join(go_kegg |> summarise(Termos_GO_KEGG_FDR05 = sum(FDR < 0.05), .by = c(Lista, Direcao)), by = c("Lista", "Direcao")) |>
  left_join(kycg_clusters |> summarise(Termos_KYCG_FDR05 = sum(FDR < 0.05, na.rm = TRUE), .by = c(Lista, Direcao)), by = c("Lista", "Direcao"))
salvar_tab(resumo_enr, tr("13_enriquecimento_resumo", "13_enrichment_summary"))
resumo_enr

# para leitura no relatório: os 5 termos GO/KEGG de menor FDR de cada lista com algum termo FDR < 0,05
go_kegg |>
  filter(FDR < 0.05) |>
  slice_min(FDR, n = 5, with_ties = FALSE, by = c(Lista, Direcao)) |>
  select(Lista, Direcao, Colecao, TERM, DE, FDR) |>
  print(n = Inf)


## ----sessao-------------------------------------------------------------------
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
sessionInfo()

