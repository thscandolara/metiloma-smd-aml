#!/usr/bin/env bash
# Confere TUDO o que a VM precisa para rodar o pipeline do metiloma.
# Só verifica: não instala nem altera nada.
# Uso (de dentro da pasta com o .qmd):  bash checa_vm.sh 2>&1 | tee checa_vm_resultado.txt
cd "$(dirname "$0")"
OK="[ OK ]"; NO="[FALTA]"; AV="[ATENÇÃO]"

echo "=================== 1. ARQUIVOS NA PASTA ==================="
for f in analise_metiloma_v4.qmd pdata_pronon_REDCap_PT.csv kegg_hsa_2026-11-29.rds anotacao_regiao_EPICv2_GENCODEv49_zenodo_v3.0.rds cohort.maf rodar_vm.sh sdfs_betas.rds; do
  if [ -f "$f" ]; then echo "$OK $f ($(du -h "$f" | cut -f1))"; else echo "$NO $f"; fi
done

echo; echo "=================== 2. MÁQUINA ==================="
echo "Sistema: $(. /etc/os-release 2>/dev/null; echo "$PRETTY_NAME")"
echo "CPUs: $(nproc)"
free -g | awk '/Mem:/{printf "RAM total: %s GB | disponível: %s GB\n",$2,$7} /Swap:/{printf "Swap: %s GB\n",$2}'
ram=$(free -g | awk '/Mem:/{print $2}')
[ "${ram:-0}" -ge 16 ] && echo "$OK RAM >= 16 GB" || echo "$AV RAM < 16 GB (recomendado >= 16, ideal 32)"
disco=$(df -BG . | awk 'NR==2{gsub("G","",$4); print $4}')
echo "Disco livre nesta pasta: ${disco} GB"
[ "${disco:-0}" -ge 15 ] && echo "$OK disco >= 15 GB" || echo "$AV pouco disco (precisa ~15 GB para pacotes, cache e saídas)"

echo; echo "=================== 3. LOCALE (acentos) ==================="
if locale -a 2>/dev/null | grep -qiE "^en_US\.utf-?8$"; then echo "$OK en_US.UTF-8 disponível"
else echo "$NO en_US.UTF-8 (necessário para acentos nos nomes de arquivo)"; fi

echo; echo "=================== 4. R ==================="
if command -v Rscript >/dev/null; then
  echo "$OK Rscript: $(command -v Rscript)"
  case "$(command -v Rscript)" in *conda*|*miniforge*|*mamba*) echo "$AV este R é do conda (ok, mas os pacotes precisam estar NESTE R)";; esac
  Rscript -e 'v <- getRversion(); cat("Versão do R:", as.character(v), "\n"); if (v >= "4.4.0") cat("[ OK ] R >= 4.4\n") else cat("[FALTA] R >= 4.4 (necessário para Bioconductor recente / EPICv2)\n")'
else
  echo "$NO R / Rscript não encontrado"
fi

echo; echo "=================== 5. QUARTO ==================="
if command -v quarto >/dev/null; then echo "$OK quarto $(quarto --version) em $(command -v quarto)"
else
  q=$(ls -d "$HOME"/opt/quarto-*/bin/quarto 2>/dev/null | head -1)
  if [ -n "$q" ]; then echo "$AV quarto instalado em $q, mas fora do PATH"; else echo "$NO quarto"; fi
fi

echo; echo "=================== 6. COMPILADORES (só necessários se faltar pacote do R) ==================="
for c in gcc g++ gfortran make; do command -v $c >/dev/null && echo "$OK $c" || echo "$NO $c"; done

echo; echo "=================== 7. BIBLIOTECAS DO SISTEMA (só necessárias se faltar pacote do R) ==================="
if command -v dpkg >/dev/null; then
  for p in libncurses-dev libcurl4-openssl-dev libssl-dev libxml2-dev libcairo2-dev libfontconfig1-dev libfreetype6-dev \
           libpng-dev libjpeg-dev libtiff-dev libharfbuzz-dev libfribidi-dev libbz2-dev liblzma-dev zlib1g-dev \
           libblas-dev liblapack-dev; do
    dpkg -s "$p" >/dev/null 2>&1 && echo "$OK $p" || echo "$NO $p"
  done
else echo "(sistema sem dpkg: pular)"; fi

echo; echo "=================== 8. INTERNET (download de anotações do Bioconductor) ==================="
for u in https://bioconductor.org/config.yaml https://experimenthub.bioconductor.org/metadata/experimenthub.sqlite3 https://cloud.r-project.org; do
  code=$(curl -s -o /dev/null -I -w "%{http_code}" --max-time 15 "$u")
  [ "$code" = "200" ] && echo "$OK $u" || echo "$NO $u (resposta: $code)"
done

echo; echo "=================== 9. PACOTES DO R E GRÁFICOS ==================="
command -v Rscript >/dev/null && Rscript - <<'EOF'
pk <- c("knitr","rmarkdown","BiocManager","ggplot2","pheatmap","tidyverse",
        "sesame","sesameData","limma","minfi","DMRcate","GenomicRanges","ExperimentHub","BiocParallel",
        "ConsensusClusterPlus","EpiDISH","missMethyl","knowYourCG","GO.db","org.Hs.eg.db",
        "IlluminaHumanMethylationEPICv2manifest","IlluminaHumanMethylationEPICv2anno.20a1.hg38")
ip <- rownames(installed.packages())
for (p in pk) if (p %in% ip) cat("[ OK ]", p, as.character(packageVersion(p)), "\n") else cat("[FALTA]", p, "\n")
if ("BiocManager" %in% ip) cat("Versão do Bioconductor:", as.character(BiocManager::version()), "\n")
f <- tempfile(fileext = ".png")
r <- tryCatch({ grDevices::png(f, 800, 600); plot(1); dev.off(); file.exists(f) }, error = function(e) FALSE)
cat(if (r) "[ OK ] png() funciona" else "[FALTA] png() não funciona (falta cairo/X11)", "\n")
f <- tempfile(fileext = ".pdf")
r <- tryCatch({ grDevices::cairo_pdf(f); plot(1); dev.off(); file.exists(f) }, error = function(e) FALSE)
cat(if (r) "[ OK ] cairo_pdf() funciona" else "[FALTA] cairo_pdf() não funciona (falta cairo)", "\n")
EOF

echo; echo "=================== RESUMO ==================="
echo "Linhas com [FALTA] = precisa instalar. [ATENÇÃO] = pode funcionar, mas vale olhar."
