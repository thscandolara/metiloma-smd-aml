# Rodar o pipeline do metiloma na VM (versão 4, 02/12/2026)

O que mudou em relação à v3: seção nova **Enriquecimento funcional** (GO e KEGG) no fim do `.qmd`.
O resto da análise é o mesmo; os números devem sair idênticos.

## 1. Montar a pasta na VM
Copie **esta pasta inteira** para a VM e coloque nela também o `sdfs_betas.rds`
(≈1,2 GB; já está na VM, em `~/Documents/Metiloma_PRONON/results/`).

| Arquivo | Para quê |
|---|---|
| `analise_metiloma_v4.qmd` | o pipeline |
| `pdata_pronon_REDCap_PT.csv` | dados das amostras e clínicos |
| `kegg_hsa_2026-11-29.rds` | KEGG salvo em 29/11/2026 (o enriquecimento não depende da data do download) |
| `anotacao_regiao_EPICv2_GENCODEv49_zenodo_v3.0.rds` | região gênica de cada sítio (Mallabar-Rimmer et al., Zenodo v3.0, GENCODE v49), para os sítios que a Illumina não anota (íntrons) |
| `sdfs_betas.rds` | **você coloca**: matriz processada pelo sesame |
| `rodar_vm.sh` | instala o que faltar e renderiza PT e EN |
| `checa_vm.sh` | só confere se a VM tem tudo (não instala nada) |
| `DECISOES.md` | registro das decisões |

## 2. Conferir a VM
```bash
bash checa_vm.sh 2>&1 | tee checa_vm_resultado.txt
```
Novos nesta versão: `tidyverse`, `missMethyl`, `GO.db`, `org.Hs.eg.db` (o `rodar_vm.sh` instala se faltarem).

## 3a. Rodar no RStudio, chunk a chunk (para olhar os resultados)
- Abra `analise_metiloma_v4.qmd` no RStudio e rode os chunks em ordem (ou *Run All*).
- Gera `saida_pt/tabelas` e `saida_pt/figuras`, mas **não gera o HTML**.
- Para a versão em inglês: depois do PT, rode `params$idioma <- "en"` e rode tudo de novo.

## 3b. Gerar os HTMLs (tese e artigo)
```bash
bash rodar_vm.sh 2>&1 | tee rodar_vm.log
```
~2h30 (PT ≈ 1h30, EN ≈ 40 min). Pode deixar rodando sem acompanhar.
Também dá para clicar em **Render** no RStudio (só gera a versão PT).

## 4. Trazer de volta
`saida_pt/`, `saida_en/`, `intermediarios/`, `analise_metiloma_pt.html`, `analise_metiloma_en.html` e `rodar_vm.log`.

## Observação sobre o GO
O resultado do GO depende da versão dos pacotes `GO.db`/`org.Hs.eg.db` (Bioconductor). O enriquecimento de
29/11 usou o Bioconductor 3.23. Se a VM tiver outra versão, os termos GO podem variar um pouco; a versão usada
fica registrada no fim do HTML (seção Sessão) e em `saida_*/sessionInfo.txt`.
