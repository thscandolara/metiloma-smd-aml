## ----preparacao---------------------------------------------------------------
library(maftools)
library(readxl)
library(tidyverse)

dir.create("resultados_painel_ngs/tabelas", recursive = TRUE, showWarnings = FALSE)

genes_painel <- c("ASXL1", "DNMT3A", "FLT3", "IDH1", "IDH2", "KMT2A", "SF3B1", "SRSF2", "TET2", "TP53")

# nomes das classes de variante em português
classes <- c(Missense_Mutation      = "Missense",
             Nonsense_Mutation      = "Nonsense",
             Frame_Shift_Del        = "Deleção frameshift",
             Frame_Shift_Ins        = "Inserção frameshift",
             In_Frame_Del           = "Deleção in-frame",
             In_Frame_Ins           = "Inserção in-frame",
             Splice_Site            = "Sítio de splicing",
             Translation_Start_Site = "Perda do códon inicial",
             Nonstop_Mutation       = "Perda do códon de parada")

# cores
cores_classes <- c("Missense" = "#33A02C", "Nonsense" = "#E31A1C",
                   "Deleção frameshift" = "#1F78B4", "Inserção frameshift" = "#6A3D9A",
                   "Deleção in-frame" = "#B2DF8A", "Inserção in-frame" = "#CAB2D6",
                   "Sítio de splicing" = "#FF7F00", "Perda do códon inicial" = "#FB9A99",
                   "Perda do códon de parada" = "#A6CEE3", "Multi_Hit" = "black")
cores_grupo <- c("SMD baixo risco" = "#4C72B0", "SMD alto risco" = "#DD8452", "LMA-s" = "#C44E52")
cores_ipssm <- c("Muito baixo" = "#1A9850", "Baixo" = "#91CF60", "Moderado baixo" = "#D9EF8B",
                 "Moderado alto" = "#FEE08B", "Alto" = "#FC8D59", "Muito alto" = "#D73027", "LMA-s" = "#7B3294")


## ----dados-clinicos-----------------------------------------------------------
# o readxl falha em caminhos do OneDrive com acento, por isso lê de uma cópia temporária
copia <- tempfile(fileext = ".xlsx")
file.copy("../02_Dados_clinicos/Banco_Atualizado_REDCAP_19112026.xlsx", copia)

clin <- read_excel(copia) |>
  filter(NGS == "Sim") |>
  transmute(
    Tumor_Sample_Barcode = as.character(ID_REDCAP),   # mesmo ID do MAF
    Grupo = case_when(
      Grupo_de_risco == "LMA" ~ "LMA-s",
      Grupo_de_risco %in% c("Very Low", "Low", "Moderate Low") ~ "SMD baixo risco",
      Grupo_de_risco %in% c("Moderate High", "High", "Very High") ~ "SMD alto risco"),
    IPSS_M = case_when(
      Grupo_de_risco == "Very Low" ~ "Muito baixo",
      Grupo_de_risco == "Low" ~ "Baixo",
      Grupo_de_risco == "Moderate Low" ~ "Moderado baixo",
      Grupo_de_risco == "Moderate High" ~ "Moderado alto",
      Grupo_de_risco == "High" ~ "Alto",
      Grupo_de_risco == "Very High" ~ "Muito alto",
      Grupo_de_risco == "LMA" ~ "LMA-s"),
    Diagnostico = if_else(Grupo_de_risco == "LMA", "LMA-s", "SMD"),
    Cariótipo = if_else(Resultado %in% c("Normal", "Alterado"), Resultado, NA),
    Cariótipo_complexo = case_when(
      str_detect(Kt_complexo, "^Aus") ~ "Ausente",
      str_detect(Kt_complexo, "^Pres") ~ "Presente",
      str_detect(Kt_complexo, "aplica") ~ "Não se aplica"),
    Óbito = if_else(Obito %in% c("Sim", "Não"), Obito, NA)) |>
  mutate(Grupo = factor(Grupo, levels = names(cores_grupo)),
         IPSS_M = factor(IPSS_M, levels = names(cores_ipssm)))

# conferências: 93 pacientes, um por linha, todos com grupo
stopifnot(nrow(clin) == 93, !anyDuplicated(clin$Tumor_Sample_Barcode), !anyNA(clin$Grupo))
count(clin, Grupo)


## ----variantes----------------------------------------------------------------
maf_bruto <- read.delim("cohort.maf", comment.char = "#", check.names = FALSE,
                        colClasses = c(Tumor_Sample_Barcode = "character"))
stopifnot(all(maf_bruto$Tumor_Sample_Barcode %in% clin$Tumor_Sample_Barcode))

maf_filtrado <- maf_bruto |>
  filter(Hugo_Symbol %in% genes_painel) |>
  filter(as.numeric(t_vaf) >= 0.02, t_alt_count >= 10) |>
  mutate(Variant_Classification = coalesce(unname(classes[Variant_Classification]), Variant_Classification))

# o maftools separa as classes de "classes" das demais, que não entram nas contagens
maf <- read.maf(maf_filtrado, clinicalData = as.data.frame(clin), vc_nonSyn = unname(classes), verbose = FALSE)
write.mafSummary(maf, basename = "resultados_painel_ngs/tabelas/T_maf")

mut <- as_tibble(maf@data) |>
  mutate(Tumor_Sample_Barcode = as.character(Tumor_Sample_Barcode),
         Hugo_Symbol = as.character(Hugo_Symbol),
         VAF = 100 * as.numeric(t_vaf)) |>
  left_join(select(clin, Tumor_Sample_Barcode, Grupo, Diagnostico),
            by = "Tumor_Sample_Barcode")

tibble(Etapa = c("Todas as variantes do MAF", "Nos 10 genes", "Com VAF ≥ 2% e ≥ 10 leituras",
                 "Codificantes e sítio de splicing (analisadas)", "Pacientes com ao menos uma"),
       n = c(nrow(maf_bruto), sum(maf_bruto$Hugo_Symbol %in% genes_painel), nrow(maf_filtrado),
             nrow(mut), n_distinct(mut$Tumor_Sample_Barcode)))


## ----F01-resumo, fig.width=10, fig.height=7-----------------------------------
plotmafSummary(maf, color = cores_classes, rmOutlier = FALSE, addStat = "median", dashboard = TRUE, top = 10)


## ----F02-oncoplot-grupo, fig.width=10.7, fig.height=6.7-----------------------
oncoplot(maf, genes = genes_painel, colors = cores_classes, clinicalFeatures = "Grupo",
         annotationColor = list(Grupo = cores_grupo), sortByAnnotation = TRUE,
         cohortSize = nrow(clin), showTitle = FALSE)


## ----F03-oncoplot-clinico, fig.width=12, fig.height=10------------------------
oncoplot(maf, genes = genes_painel, colors = cores_classes,
         clinicalFeatures = c("Grupo", "IPSS_M", "Cariótipo", "Cariótipo_complexo", "Óbito"),
         annotationColor = list(
           Grupo = cores_grupo,
           IPSS_M = cores_ipssm,
           Cariótipo = c(Normal = "#BDBDBD", Alterado = "#E7298A"),
           Cariótipo_complexo = c(Ausente = "#BDBDBD", Presente = "#E7298A", "Não se aplica" = "#F0F0F0"),
           Óbito = c("Não" = "#BDBDBD", Sim = "#252525")),
         anno_height = 3, annotationFontSize = 1.1, legendFontSize = 1.1, legend_height = 5,
         annoBorderCol = "white", sortByAnnotation = TRUE, cohortSize = nrow(clin), showTitle = FALSE)


## ----F04-oncoplot-vaf, fig.width=10.7, fig.height=6.7-------------------------
vaf_mediana <- mut |>
  summarise(VAF = median(VAF / 100), .by = Hugo_Symbol) |>
  as.data.frame()

oncoplot(maf, genes = genes_painel, colors = cores_classes, clinicalFeatures = "Grupo",
         annotationColor = list(Grupo = cores_grupo), sortByAnnotation = TRUE,
         cohortSize = nrow(clin), showTitle = FALSE,
         leftBarData = vaf_mediana, leftBarLims = c(0, 0.5))   # eixo a partir de zero, para nenhum gene sumir


## ----F07-vaf, fig.width=10, fig.height=6.7------------------------------------
plotVaf(maf, vafCol = "t_vaf", top = 10)


## ----F05-lollipop, fig.width=10, fig.height=4.7-------------------------------
for (g in unique(mut$Hugo_Symbol)) {
  lollipopPlot(maf, gene = g, colors = cores_classes, AACol = "HGVSp_Short", showMutationRate = TRUE,
               labelPos = "all", labPosSize = 0.7, cBioPortal = FALSE)
}


## ----F08-interacoes, fig.width=8, fig.height=8--------------------------------
interacoes <- somaticInteractions(maf, genes = genes_painel, pvalue = c(0.05, 0.1), showSum = TRUE)


## ----F09-vias, fig.width=8, fig.height=6--------------------------------------
pathways(maf, pathdb = "smgbp", plotType = "bar")
pathways(maf, pathdb = "sigpw", plotType = "bar")


## ----F10-farmacos, fig.width=8, fig.height=6----------------------------------
drugInteractions(maf, fontSize = 0.75)


## ----F11-oncodrive, fig.width=10, fig.height=6.7------------------------------
od <- oncodrive(maf, AACol = "HGVSp_Short", minMut = 3, pvalMethod = "zscore")
write_csv(od, "resultados_painel_ngs/tabelas/T_oncodrive.csv")
plotOncodrive(res = od, fdrCutOff = 0.1, useFraction = TRUE, labelSize = 0.6)


## ----F12-smd-vs-lma, fig.width=8.7, fig.height=6------------------------------
smd <- subsetMaf(maf, clinQuery = "Diagnostico == 'SMD'")
lma <- subsetMaf(maf, clinQuery = "Diagnostico == 'LMA-s'")
comparacao <- mafCompare(m1 = smd, m2 = lma, m1Name = "SMD", m2Name = "LMA-s", minMut = 3)
write_csv(comparacao$results, "resultados_painel_ngs/tabelas/T_mafCompare_SMD_vs_LMAs.csv")
forestPlot(mafCompareRes = comparacao, pVal = 1, geneFontSize = 0.9)


## ----F13-cooncoplot, fig.width=12, fig.height=6.7-----------------------------
coOncoplot(m1 = smd, m2 = lma, colors = cores_classes, m1Name = "SMD", m2Name = "LMA-s",
           genes = genes_painel, removeNonMutated = FALSE, geneNamefont = 0.7, gene_mar = 1.6)


## ----F14-cobarplot, fig.width=8.7, fig.height=6-------------------------------
coBarplot(m1 = smd, m2 = lma, m1Name = "SMD", m2Name = "LMA-s", genes = genes_painel)


## ----F06-lollipop-smd-vs-lma, fig.width=10, fig.height=6.7--------------------
for (g in c("TET2", "DNMT3A", "KMT2A", "SF3B1")) {
  lollipopPlot2(m1 = smd, m2 = lma, gene = g, colors = cores_classes,
                AACol1 = "HGVSp_Short", AACol2 = "HGVSp_Short", m1_name = "SMD", m2_name = "LMA-s")
}


## ----F15-enriquecimento-grupo, fig.width=9.3, fig.height=6--------------------
enriquecimento <- clinicalEnrichment(maf, clinicalFeature = "Grupo", minMut = 3)
write_csv(enriquecimento$groupwise_comparision, "resultados_painel_ngs/tabelas/T_enriquecimento_grupo.csv")
plotEnrichmentResults(enriquecimento, pVal = 0.1)


## ----F16-frequencia-grupo, fig.width=7, fig.height=5--------------------------
mutado <- clin |>
  select(Tumor_Sample_Barcode, Grupo, Diagnostico) |>
  expand_grid(Gene = genes_painel) |>
  left_join(distinct(mut, Tumor_Sample_Barcode, Gene = Hugo_Symbol) |> mutate(Mutado = TRUE),
            by = c("Tumor_Sample_Barcode", "Gene")) |>
  mutate(Mutado = replace_na(Mutado, FALSE))

freq <- mutado |>
  summarise(n = sum(Mutado), Total = n(), Percentual = 100 * mean(Mutado), .by = c(Gene, Grupo)) |>
  arrange(Gene, Grupo)
write_csv(freq, "resultados_painel_ngs/tabelas/T_freq_gene_grupo.csv")

ggplot(freq, aes(Percentual, reorder(Gene, n, sum), fill = Grupo)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  scale_fill_manual(values = cores_grupo) +
  labs(x = "Pacientes com variante (%)", y = NULL, fill = "Grupo") +
  theme_minimal(base_size = 12)


## ----F17-hotspots, fig.width=7, fig.height=3.5--------------------------------
hotspots <- mut |>
  filter(!is.na(HGVSp_Short), HGVSp_Short != "") |>
  distinct(Tumor_Sample_Barcode, Alteracao_proteica = paste0(Hugo_Symbol, ":", HGVSp_Short)) |>
  count(Alteracao_proteica, sort = TRUE) |>
  filter(n >= 2)
write_csv(hotspots, "resultados_painel_ngs/tabelas/T_hotspots.csv")

ggplot(hotspots, aes(n, reorder(Alteracao_proteica, n))) +
  geom_col(fill = "#4C72B0") +
  labs(x = "Número de pacientes", y = NULL) +
  theme_minimal(base_size = 12)


## ----F18-vaf-gene-grupo, fig.width=8, fig.height=5----------------------------
ggplot(mut, aes(VAF, reorder(Hugo_Symbol, VAF, median))) +
  geom_boxplot(outlier.shape = NA, fill = "grey92") +
  geom_jitter(aes(colour = Grupo), height = 0.15, size = 1.7, alpha = 0.8) +
  scale_colour_manual(values = cores_grupo) +
  labs(x = "VAF (%)", y = NULL, colour = "Grupo") +
  theme_minimal(base_size = 12)


## ----F19-mutacoes-por-paciente, fig.width=6, fig.height=4.5-------------------
por_paciente <- clin |>
  select(Tumor_Sample_Barcode, Grupo) |>
  left_join(summarise(mut, Variantes = n(), Genes_mutados = n_distinct(Hugo_Symbol), .by = Tumor_Sample_Barcode),
            by = "Tumor_Sample_Barcode") |>
  mutate(across(c(Variantes, Genes_mutados), \(x) replace_na(x, 0)))

por_paciente |>
  summarise(n = n(),
            across(c(Variantes, Genes_mutados),
                   list(media = mean, dp = sd, mediana = median,
                        q1 = \(x) quantile(x, 0.25), q3 = \(x) quantile(x, 0.75), min = min, max = max)),
            .by = Grupo) |>
  arrange(Grupo) |>
  write_csv("resultados_painel_ngs/tabelas/T_mutacoes_por_paciente.csv")

kw <- kruskal.test(Variantes ~ Grupo, data = por_paciente)

ggplot(por_paciente, aes(Grupo, Variantes, fill = Grupo)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.15, height = 0.1, size = 1.5) +
  scale_fill_manual(values = cores_grupo, guide = "none") +
  labs(x = NULL, y = "Variantes por paciente", subtitle = paste("Kruskal-Wallis, p =", format(signif(kw$p.value, 2), decimal.mark = ","))) +
  theme_minimal(base_size = 12)


## ----fisher-tres-grupos-------------------------------------------------------
fisher_grupo <- mutado |>
  summarise(p = fisher.test(table(Mutado, Grupo))$p.value, .by = Gene) |>
  mutate(FDR = p.adjust(p, "BH")) |>
  left_join(freq |> mutate(x = paste0(n, "/", Total)) |> pivot_wider(id_cols = Gene, names_from = Grupo, values_from = x),
            by = "Gene") |>
  relocate(p, FDR, .after = last_col()) |>
  arrange(p)
write_csv(fisher_grupo, "resultados_painel_ngs/tabelas/T_fisher_n93_tres_grupos.csv")
fisher_grupo


## ----fisher-smd-lma-----------------------------------------------------------
fisher_diagnostico <- mutado |>
  summarise(p = fisher.test(table(Mutado, Diagnostico))$p.value,
            SMD = paste0(sum(Mutado[Diagnostico == "SMD"]), "/", sum(Diagnostico == "SMD")),
            `LMA-s` = paste0(sum(Mutado[Diagnostico == "LMA-s"]), "/", sum(Diagnostico == "LMA-s")),
            .by = Gene) |>
  mutate(FDR = p.adjust(p, "BH")) |>
  relocate(p, FDR, .after = last_col()) |>
  arrange(p)
write_csv(fisher_diagnostico, "resultados_painel_ngs/tabelas/T_fisher_n93_SMD_vs_LMAs.csv")
fisher_diagnostico


## ----tet2-sinalizada----------------------------------------------------------
tet2_sinalizada <- mut |>
  filter(Hugo_Symbol == "TET2", HGVSp_Short == "p.Asn312Asp") |>
  select(ID_REDCAP = Tumor_Sample_Barcode, Grupo, Profundidade = t_depth, Leituras_alternativas = t_alt_count, VAF) |>
  arrange(desc(VAF))
write_csv(tet2_sinalizada, "resultados_painel_ngs/tabelas/T_TET2_N312D_sinalizada.csv")
tet2_sinalizada |>
  summarise(Pacientes = n(), VAF_min = min(VAF), VAF_mediana = median(VAF), VAF_max = max(VAF))


## ----sessao-------------------------------------------------------------------
writeLines(capture.output(sessionInfo()), "resultados_painel_ngs/sessionInfo.txt")
sessionInfo()

