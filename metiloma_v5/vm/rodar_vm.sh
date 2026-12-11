#!/usr/bin/env bash
# Roda o pipeline do metiloma nas duas versões (tese = pt, artigo = en).
# Na mesma pasta: analise_metiloma_v4.qmd, pdata_pronon_REDCap_PT.csv, kegg_hsa_2026-11-29.rds, anotacao_regiao_EPICv2_GENCODEv49_zenodo_v3.0.rds e sdfs_betas.rds
set -o pipefail
cd "$(dirname "$0")"
export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8
command -v quarto >/dev/null || { echo "Quarto não encontrado (instale ou ajuste o PATH)"; exit 1; }
test -f analise_metiloma_v4.qmd || { echo "Falta analise_metiloma_v4.qmd nesta pasta"; exit 1; }
test -f sdfs_betas.rds || { echo "Falta sdfs_betas.rds nesta pasta"; exit 1; }
test -f kegg_hsa_2026-11-29.rds || { echo "Falta kegg_hsa_2026-11-29.rds nesta pasta"; exit 1; }
test -f anotacao_regiao_EPICv2_GENCODEv49_zenodo_v3.0.rds || { echo "Falta anotacao_regiao_EPICv2_GENCODEv49_zenodo_v3.0.rds nesta pasta"; exit 1; }
test -f cohort.maf || { echo "Falta cohort.maf nesta pasta"; exit 1; }

# Pacotes (só instala o que faltar)
Rscript -e '
cran <- c("ggplot2","pheatmap","BiocManager","rmarkdown","knitr","tidyverse")
bioc <- c("sesame","sesameData","limma","minfi","DMRcate","GenomicRanges","ConsensusClusterPlus","EpiDISH","missMethyl","knowYourCG","isva","BiocParallel",
          "IlluminaHumanMethylationEPICv2manifest","IlluminaHumanMethylationEPICv2anno.20a1.hg38")
falta <- setdiff(cran, rownames(installed.packages())); if (length(falta)) install.packages(falta, repos="https://cloud.r-project.org")
falta <- setdiff(bioc, rownames(installed.packages())); if (length(falta)) BiocManager::install(falta, update=FALSE, ask=FALSE)
sesameData::sesameDataCache()
# baixa antes os bancos do KnowYourCG usados no relatório (se a internet falhar, para aqui e não no meio do render)
invisible(knowYourCG::getDBs(c("KYCG.EPICv2.ChromHMM.20220303", "KYCG.EPICv2.TFBS.20220921", "KYCG.EPICv2.HM.20221013")))'

# pt e en ao mesmo tempo, cada uma com metade dos núcleos (lido no qmd pela variável NUCLEOS);
# a versão en roda numa cópia do qmd para as duas não escreverem na mesma pasta temporária do Quarto
export NUCLEOS=$(( ($(nproc) - 2) / 2 )); [ "$NUCLEOS" -ge 1 ] || NUCLEOS=1
cp analise_metiloma_v4.qmd analise_metiloma_v4_en.qmd
echo "Rodando pt e en em paralelo, $NUCLEOS núcleos cada ($(date))"
quarto render analise_metiloma_v4.qmd    -P idioma:pt --output analise_metiloma_pt.html > render_pt.log 2>&1 & pid_pt=$!
quarto render analise_metiloma_v4_en.qmd -P idioma:en --output analise_metiloma_en.html > render_en.log 2>&1 & pid_en=$!
wait $pid_pt; st_pt=$?; wait $pid_en; st_en=$?
rm -f analise_metiloma_v4_en.qmd
echo "pt: $([ $st_pt -eq 0 ] && echo ok || echo ERRO, veja render_pt.log) | en: $([ $st_en -eq 0 ] && echo ok || echo ERRO, veja render_en.log) ($(date))"
echo "Saídas: saida_pt/, saida_en/, analise_metiloma_pt.html e analise_metiloma_en.html"
