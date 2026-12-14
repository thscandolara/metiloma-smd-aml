# Registro de decisões: pipeline do metiloma (EPICv2, PRONON)

> Versão pública: sem informações individuais de pacientes e com caminhos genéricos (`dados/`). A versão completa fica só com a equipe do projeto.

Este arquivo registra **o que foi decidido e por quê**, para que tese, artigo, guia e código digam a mesma coisa.
Ao mudar qualquer item, atualize a data e o motivo aqui **e** no `analise_metiloma.qmd`.

## Princípios gerais
| Data | Decisão | Motivo |
|---|---|---|
| 19/11/2026 | Duas amostras com sexo inferido pelo DNA diferente do registro ficam como estão no pdata (sem troca, sem exclusão); só sinalizar | Possível troca de tubo não confirmada pelo laboratório |
| 22/11/2026 | **Não mudar o método** (sesame `betasCollapseToPfx`, filtros, limma, DMRcate) | Resultados de referência já validados; rodar na VM em vez de "acelerar" o código |
| 22/11/2026 | Um único `.qmd` gera tese (PT) e artigo (EN) | Números idênticos nos dois idiomas; só rótulos mudam |
| 22/11/2026 | Todo código novo é testado em dados simulados antes de ir para a VM | Erro não testado custou uma rodada inteira (chunk `caracterizacao`) |

## Controle de qualidade das amostras
| Data | Decisão | Motivo |
|---|---|---|
| 02/12/2026 | Exclusão: amostras com < 80% de sondas válidas (não-NA após `openSesame(prep = "QCDPB")`: pOOBAH p > 0,05 + `qualityMask`) → 5 amostras. Chunk novo `qc-sesame` salva também a tabela do próprio sesame (`sesameQC_calcStats`, `01_qc_sesame.csv`), só como complemento | Conferido: `frac_dt` do sesame exclui as mesmas 5 amostras (r = 0,99998); a medida usada é um pouco menor porque inclui a máscara de qualidade. Pesquisadora preferiu manter o critério e acrescentar a tabela do pacote |
| 02/12/2026 | Gráfico de densidade de β (antes/depois da normalização) com `minfi::densityPlot`, em vez de ggplot próprio | Função de pacote; a versão própria montava ~76 milhões de linhas e travava na VM. Mesmo conteúdo (uma curva por amostra, cor por grupo); testado: 11 s nos dados reais. Só PNG (300 dpi) |
| 02/12/2026 | **QC do sesame nos dados brutos** (chunk `qc-sesame`, antes do QC de amostras): `openSesame(idat_dir, prep = "")` + `sesameQC_calcStats` (tabela), `sesameQC_plotBar` (detecção), `sesameQC_plotRedGrnQQ` e `sesameQC_plotIntensVsBetas` (por amostra), `sesameQC_plotHeatSNPs` (troca de amostra), `inferSex` (sexo pelo DNA, só registro) | Vinheta *Quality Control* do sesame: QC com pré-processamento desligado (`prep = ""`). Substitui a tabela anterior, feita sobre os dados já pré-processados (QCDPB), o que estava fora da recomendação. `bisConversionControl` não funciona no EPICv2 (sem sondas de extensão) e ficou fora. Exclusão de amostras continua pelo critério de 0,80 |

## Revisão de funções (02/12/2026)
Cada função própria ou cálculo manual do `.qmd`, conferido contra os pacotes usados (e instalados na VM).

| Chunk | Código próprio | Função de pacote existente | Decisão e motivo |
|---|---|---|---|
| setup | `tr()`, `val()`, `salvar_fig()`, `salvar_tab()` | nenhuma | Mantidas: existem só para o PT/EN e para salvar arquivos; não fazem cálculo (`registrar()` saiu em 03/12) |
| densidade | tabela longa + `geom_density` | `minfi::densityPlot` | **Trocado** (mesmo gráfico, de minutos para 11 s) |
| qc-sesame | tabela de QC sobre dados pré-processados | vinheta *Quality Control*: `openSesame(prep = "")` + `sesameQC_*` | **Trocado** (QC nos dados brutos, como a documentação) |
| qc-amostra | `1 - colMeans(is.na(betas))` | `frac_dt` do `sesameQC_calcStats` | Mantido por escolha da pesquisadora (exclui as mesmas 5 amostras); a tabela do sesame fica ao lado |
| sondas | remoção de X/Y pela anotação | `rmSNPandCH(..., rmXY = TRUE)` | **Trocado** (03/12): usa a função do pacote, chamada uma 2ª vez sobre a matriz já sem SNP/CH, para manter a contagem de cada filtro. Mesmas sondas (testado) |
| sondas | falha por sonda `rowMeans(is.na())` ≤ 5% | não há no sesame (o `minfi::detectionP` exige RGChannelSet) | Mantido; corte de 5% a justificar nos métodos |
| variacao | R² de cada variável nas PCs (`lm`) | `variancePartition`/`PCAtools` (não instalados) | Mantido: é a definição direta de R²; instalar pacote só para isso traria dependência nova |
| variacao | V de Cramér + qui-quadrado (com aviso suprimido) | — | **Retirado** (03/12): a tabela grupo × chip já mostra o confundimento e o chip entra como covariável no limma. Teste trocado por Fisher (Monte Carlo), o mesmo das variáveis clínicas; o qui-quadrado não é confiável com caselas pequenas |
| variacao | `plotMDS(top = 1000, gene.selection = "common")` | padrão `gene.selection = "pairwise"` | **Trocado** (03/12) para o padrão; `top = 1000` mantido |
| limma | Δβ por médias de grupo | não há função | Mantido: é a definição de Δβ |
| diagnosticos | volcano e QQ em ggplot | `limma::volcanoplot` | Mantido: o do limma não marca FDR < 0,05 nem aceita rótulos traduzidos |
| regioes | região gênica pela 1ª anotação; sítios sem anotação chamados de "Intergênico" | — | **Trocado** (03/12): o manifesto do EPICv2 não anota íntrons (Illumina, artigo de suporte 9183; a categoria "Body" do EPICv1 saiu). Base = Illumina; sítios vazios recebem a região de Mallabar-Rimmer et al. (bioRxiv 2025, doi:10.1101/2025.03.12.642895; Zenodo doi:10.5281/zenodo.20704849, v3.0, GENCODE v49); sem nenhuma = intergênico. Sítio com várias regiões: hierarquia TSS200 > TSS1500 > 5'UTR > 3'UTR > éxon > íntron |
| regioes | "% metilado" = β médio > 0,5 | — | **Trocado** (03/12): sem referência para 0,5. Segue Lokk et al. 2014 (doi:10.1186/gb-2014-15-4-r54): hipometilado β < 0,1, hipermetilado β > 0,9, e distribuição do β em faixas de 0,1 por região |
| dmrs | `tryCatch` | — | **Ajustado**: continua contando 0 DMRs quando não há sonda significativa, mas agora imprime a mensagem do erro no relatório (antes escondia qualquer erro) |
| dmrs | `lambda = 1000`, `C = 2`, `epicv2Filter = "mean"` | são os padrões do DMRcate | Mantidos (explícitos só para documentar) |
| agrupamentos | delta area recalculada | figura do próprio ConsensusClusterPlus | **Retirada** (03/12): fica só a figura do pacote (`figuras/consenso/`) |
| agrupamentos | Pearson + `ward.D2` + média, 2.000 sítios de maior variância | vinheta: 5.000 de maior MAD, centralizados pela mediana | **Trocado** (03/12, decisão da pesquisadora): **distância euclidiana + `ward.D2`** (Ward é definido para distância euclidiana), **5.000 sítios de maior MAD** e centralização pela mediana, como na vinheta. Os clusters mudam: caracterização e enriquecimento precisam ser refeitos |
| agrupamentos | `reps = 1000` | padrão 10; vinheta: "na prática, recomenda-se 1.000" | Mantido (recomendação da própria vinheta) |
| clusters-clinica | `fisher.test(simulate.p.value = TRUE, B = 1e5)` | padrão `B = 2000` | Mantido: mais simulações = p de Monte Carlo mais preciso; semente fixa |
| caracterizacao / enriquecimento | contraste cluster vs. média dos demais; prefixo → 1ª réplica | registrados acima | Já justificados neste arquivo |

### Revisão de excesso de código (03/12/2026, noite) — todas as mudanças dão o mesmo resultado
| Chunk | Antes | Agora | Por quê |
|---|---|---|---|
| setup | `library(ggplot2)` + `library(tidyverse)` | só `tidyverse` | o tidyverse já carrega o ggplot2 |
| setup / sondas | função `registrar()` com atribuição global (`<<-`) chamada em 2 chunks | tabela `contagem_sondas` montada direto, de uma vez, no chunk `sondas` | função desnecessária para uma tabela de 5 linhas |
| variacao | função `r2()` que tirava NA e convertia texto em fator | `sapply` direto com `lm` | o `lm` já descarta NA e já trata texto como fator. Testado nos dados reais: R² idêntico (diferença 0) |
| dmrs | argumento `fdr = 0.05` na função | retirado | 0,05 já é o padrão do `cpg.annotate` |
| agrupamentos | `as.matrix(mat)` | `mat` | `mat` já é matriz |
| vários | `tr("x", "x")` com o mesmo texto nos dois idiomas (4 lugares) | texto direto | `tr()` sem efeito |
| agrupamentos | arquivos `08_heatmap_top2000*.png` | `08_heatmap_top5000*.png` | o heatmap agora usa 5.000 sítios |

Mantidos de propósito (funções curtas usadas várias vezes, sem equivalente em pacote): `tr()`, `val()`, `salvar_fig()`, `salvar_tab()` (PT/EN e arquivos);
`extrair_dmp()` (4 contrastes), `rodar_dmr()` (4 contrastes), `testa()` (3 agrupamentos), `matriz_consenso()` (k = 3 e k = 4; figura própria mantida por decisão de 22/11, ao lado da do pacote).
**Feito (03/12):** chunk `caracterizacao` reescrito em tidyverse, sem funções próprias (`caracteriza()`, `salva_conjunto()`, `genes_de()` saíram): um `makeContrasts` explícito por k (C1 − média dos demais…), o mesmo contraste aplicado ao β dá o DeltaBeta, e o nome de cada arquivo de saída fica numa coluna (`Arquivo`). Testado nos dados reais (k = 3 e k = 4, PT e EN): os 60 arquivos saem iguais (números com diferença ≤ 1e-12, mesmos genes); roda em 42 s em vez de 106 s. Listas de genes agora em ordem alfabética do `arrange()` (maiúsculas antes de minúsculas). A coluna `Regiao_gene` das tabelas `12_` continua sendo a anotação bruta da Illumina (sem íntrons).

### Teste do consenso (03/12/2026, dados reais, 36 amostras, 2.000 CpGs mais variáveis, M-values, 1.000 reamostragens, seed 1234)
| Combinação | Tamanhos k = 3 | Delta area k = 3 | Observação |
|---|---|---|---|
| Pearson + `ward.D2` + média (usada até agora) | 17 / 12 / 7 | 0,334 | combinação sem fundamento teórico (Ward pede distância euclidiana) |
| Pearson + `average` + mediana (vinheta, padrão) | 13 / 12 / 11 | 0,374 | |
| Euclidiana + `ward.D2` | 9 / 16 / 11 | 0,234 | partição **idêntica** ao agrupamento hierárquico simples (H) já reportado |
Só um cluster é estável entre os métodos (o antigo C2, 11–12 amostras). Nenhuma partição acompanha o grupo diagnóstico.

### Configuração final do consenso (03/12/2026; teste no Mac, 36 amostras, seed 1234)
Euclidiana + `ward.D2`, 5.000 sítios de maior MAD, centralizados pela mediana, 1.000 reamostragens, pItem 0,8.
Delta area: k = 2: 0,51; **k = 3: 0,24**; k = 4: 0,10; k = 5: 0,06; k = 6: 0,04 → k = 3 continua sendo o ponto em que o ganho cai.
Tamanhos k = 3: 7 / 17 / 12; k = 4: 5 / 10 / 17 / 4 (o cluster de 17 é o mesmo em k = 3 e k = 4). Nenhum cluster acompanha o grupo diagnóstico.

### Região gênica (03/12/2026; 708.786 sítios)
Fonte da região: Illumina 267.877; Mallabar-Rimmer/GENCODE v49 360.920 (225.145 intrônicos); nenhuma (intergênico) 79.989.
Figura `06_distribuicao_beta_por_regiao`; tabelas `06_hipo_hipermetilados_por_regiao`, `06_sitios_por_regiao_e_fonte`, `06_distribuicao_array_vs_top1000`.
Arquivo usado: `anotacao_regiao_EPICv2_GENCODEv49_zenodo_v3.0.rds`, gerado por `anotacao_regioes/extrair_anotacao_zenodo.R` (download em 03/12/2026, md5 conferido).

## Auditoria de parâmetros (03/12/2026) — padrão do pacote × vinheta/tutorial × escolha nossa
Fontes: `formals()` de cada função instalada; vinhetas do sesame (QC), ConsensusClusterPlus, DMRcate; tutorial EPICv2 da Clark Lab (Meyer, Pidsley, Peters 2024).

**A. Padrão do pacote (não precisa justificar):** `openSesame(prep = "QCDPB")`; `pOOBAH` p > 0,05; `sesameQC_calcStats` (todas as métricas);
`rmSNPandCH(dist = 2, mafcut = 0.05, and = TRUE, rmcrosshyb = TRUE)`; `betasCollapseToPfx`; `decideTests`/`topTable` (BH, 0,05);
`cpg.annotate(fdr = 0.05, epicv2Filter = "mean")`; `dmrcate(lambda = 1000, C = 2)`; `ConsensusClusterPlus(pItem = 0.8, pFeature = 1, clusterAlg = "hc")`;
`epidish(method = "RPC")`; `gometh` (todos os padrões); `minfi::densityPlot`.

**B. Diferente do padrão, mas com fonte (vinheta/tutorial/literatura):**
| Parâmetro | Padrão | Usado | Fonte |
|---|---|---|---|
| QC: `prep` | "QCDPB" | "" (dados brutos) | vinheta Quality Control do sesame |
| `rmSNPandCH(rmXY)` | FALSE | TRUE | tutorial EPICv2 (opção); coorte com os dois sexos (Lokk 2014 também removeu X/Y) |
| `ConsensusClusterPlus(reps)` | 10 | 1.000 | vinheta: "na prática, recomenda-se 1.000" |
| `ConsensusClusterPlus(maxK)` | 3 | 6 | vinheta (exemplo com maxK = 6) |
| sítios no consenso | — | 5.000 de maior MAD, centralizados pela mediana | vinheta |
| `distance` / linkage | "pearson" / "average" | "euclidean" / "ward.D2" | decisão da pesquisadora (Ward é definido para distância euclidiana) |

**C. Escolha nossa (precisa de justificativa ou decisão):**
| Parâmetro | Usado | Padrão / tutorial | Situação |
|---|---|---|---|
| exclusão de amostra | detecção < 0,80 | tutorial: > 10% das sondas falhando (detecção < 0,90) | **decidir** (com 0,90 pela `frac_dt` do sesame: 7 excluídas em vez de 5) |
| exclusão de sonda | falha em > 5% das amostras | tutorial: 10% ("normalmente"), 20% no exemplo | mais rigoroso que o tutorial; **justificar ou alinhar** |
| outliers 12 e 26 | **mantidas** (decisão da pesquisadora, 04/12/2026) | — | a análise de sensibilidade agora é "sem 12 e 26" |
| `cpg.annotate(epicv2Remap)` | TRUE (padrão, não escrito) | tutorial usa FALSE quando as sondas de hibridização cruzada já foram removidas | **alinhar com o tutorial** (FALSE) |
| `plotMDS(top)` | 1.000 | 500 | escolha nossa (pesquisadora manteve) |
| `fisher.test(B)` | 100.000 | 2.000 | mais simulações = p mais preciso |
| candidatos | p < 0,001 e \|Δβ\| ≥ 0,10 | — | escolha nossa |
| caracterização | FDR < 0,05 (ou 500 menores p) e \|Δβ\| ≥ 0,20 | — | decisão da pesquisadora (24/11) |
| enriquecimento | listas com ≥ 10 genes | — | decisão da pesquisadora (24/11) |

## Reorganização do .qmd no roteiro do tutorial EPICv2 (03/12/2026)
| Data | Decisão | Motivo |
|---|---|---|
| 03/12/2026 | Ordem do relatório segue o tutorial EPICv2 da Clark Lab (Meyer et al. 2024): leitura → QC → filtros → visão geral → DMPs → enriquecimento dos DMPs → DMRs → regiões → consenso → clínica/composição/sensibilidade → caracterização e enriquecimento | Pedido da pesquisadora: o código conta a mesma "história" do tutorial; o método não muda |
| 03/12/2026 | Cortes do estudo mantidos (amostra 0,80; sonda 5%); diferença em relação ao tutorial escrita no texto | Comparabilidade com as rodadas anteriores (ver Auditoria de parâmetros) |
| 03/12/2026 | `cpg.annotate(epicv2Remap = FALSE)` explícito | Tutorial: FALSE quando as sondas de hibridização cruzada já foram removidas |
| 03/12/2026 | DMRcate só roda se houver sítio com FDR < 0,05 (sem `tryCatch`) | Sem sítio significativo o `dmrcate()` para com erro; a condição fica explícita |
| 03/12/2026 | **KnowYourCG** (pacote `knowYourCG`, bancos EPICv2 ChromHMM, TFBS e HM) nos candidatos dos DMPs (≥ 10 sítios) e nas listas dos clusters; universo = todos os sítios testados; prefixo → 1ª réplica | Pedido da pesquisadora; os bancos usam o nome completo da sonda |
| 03/12/2026 | Candidatos (P < 0,001 e \|Δβ\| ≥ 0,10) com coluna "Achado: exploratório, sem correção por FDR"; agrupamento, caracterização e testes clínicos rotulados como exploratórios; coluna `n_menor_cluster` nos testes | Tamanho amostral e heterogeneidade da medula: deixar claro o que é exploratório |
| 03/12/2026 | Escolha de k: delta area (figura do pacote), consenso médio por cluster (`calcICL`) e PAC (Șenbabaoğlu et al. 2014); tabela `08_escolha_de_k` | Justificar k = 3 (ou k = 4) com critérios objetivos |
| 03/12/2026 | Escolha de k: só entram k cujo menor cluster tenha ≥ 5 amostras; entre esses, o k a partir do qual o ganho da delta area deixa de ser grande (Monti 2003). No teste do Mac: k = 2 e 3 passam; k = 3 escolhido (delta area 0,24 → 0,10 em k = 4); k = 4 (menor cluster = 4) fica como complementar e exploratório | Decisão da pesquisadora: não trabalhar com grupos muito pequenos; PAC e consenso médio melhoram com k maior só porque os clusters ficam minúsculos |
| 03/12/2026 | Nova seção de coerência: frações do EpiDISH × clusters de consenso (Kruskal-Wallis, boxplot) | Ver se os clusters refletem só composição celular |
| 03/12/2026 | Sem funções próprias (saíram `extrair_dmp`, `rodar_dmr`, `testa`, `tab_cl`, `matriz_consenso`); diagnósticos dos DMPs numa figura por tipo com os 4 contrastes; anotação única `anot` usada em todo o relatório | Código direto em tidyverse |

## Agrupamento
| Data | Decisão | Motivo |
|---|---|---|
| 22/11/2026 | **k = 3 é a análise principal**; k = 4 é complementar e não altera nenhum resultado de k = 3 | Delta area: ganho grande até k = 3 (0,33), pequeno em k = 4 (0,11) |
| 22/11/2026 | ~~Clusters aninhados~~ (válido só para a rodada de 22/11). **03/12:** com a configuração nova, k = 4 **não** é aninhado em k = 3 (cada k tem a sua própria matriz de consenso) | Descrever k = 4 pela tabela k3 × k4, não por "divisão" de um cluster |
| 22/11/2026 | Figuras de consenso: as **da própria ferramenta** (`figuras/consenso/consensus001–009`) **e** as próprias em alta resolução (`08_consenso_matriz_k3/k4`) | Figuras da ferramenta são o padrão citável; as próprias têm melhor resolução e rótulos traduzidos |

## Caracterização dos clusters (listas para enriquecimento): chunk `caracterizacao`
| Data | Decisão | Motivo |
|---|---|---|
| 22/11/2026 | Contraste: cada cluster vs. **média dos demais** clusters (limma, todas as 708.786 sondas) | Define o que é característico de cada grupo de pacientes |
| 22/11/2026 | Sondas do cluster = **todas** com FDR < 0,05. Se < 20, as 500 de menor p (coluna `Selecao` diz qual regra valeu) | Mesma regra das listas anteriores; agora registrada por arquivo |
| 22/11/2026 | **A lista de genes sai exatamente das mesmas sondas** do arquivo `_sitios_CpG` (gene na mesma linha da sonda) | Antes o arquivo de sondas mostrava só as 1.000 de menor p e o de genes usava todas as significativas: não dava para rastrear |
| 22/11/2026 | Direção: `logFC > 0` = **hiper**metilado no cluster vs. demais; `< 0` = **hipo**. Listas de genes separadas por direção | Hiper e hipo têm interpretação biológica diferente no enriquecimento |
| 22/11/2026 | Universo (background) = todas as sondas testadas após os filtros e seus genes (`12_universo_sondas`, `12_universo_genes`) | Enriquecimento deve usar o array filtrado como fundo, não o genoma |
| 22/11/2026 | Anotação: EPICv2 `20a1.hg38`, `UCSC_RefGene_Name`; genes separados por ";" e repetidos removidos | Mesma anotação do restante da análise |
| 24/11/2026 | Tamanho de efeito: coluna `DeltaBeta` = média de β no cluster − média das médias dos demais clusters | Mesmo desenho do contraste do limma; testa-se em M (variância estável) e reporta-se em β (interpretável) |
| 24/11/2026 | Listas adicionais **`_db20`**: sondas FDR < 0,05 **e** \|Δβ\| ≥ 0,20 **e** Δβ com o mesmo sinal do logFC; genes dessas mesmas sondas | Corte estrito escolhido pela pesquisadora para enriquecimento; o sinal concordante evita sonda "hiper" em M e "hipo" em β. As listas só com FDR continuam existindo |
| 22/11/2026 | Para enriquecimento, preferir ferramentas que usam **sondas** e corrigem o nº de sondas por gene (ex.: `missMethyl::gometh` com `sig.cpg` = `_sitios_CpG` e `all.cpg` = universo). Listas de genes (Enrichr/DAVID) servem como exploração | Genes com muitas sondas no array aparecem mais por acaso |
| 24/11/2026 | IDs das sondas = **prefixo do CpG** (`cg12523526`), porque `betasCollapseToPfx` junta as réplicas do EPICv2 (`_BC21`, `_TC11`…) numa medida por sítio | Evita contar o mesmo CpG duas vezes (pseudo-replicação) no limma, no agrupamento e no enriquecimento; ID igual ao do 450K/EPICv1 |
| 24/11/2026 | No `missMethyl` (array.type = "EPIC_V2"), converter cada prefixo para o nome completo da **1ª réplica** da anotação, igual para `sig.cpg` e `all.cpg` | O missMethyl não reconhece prefixos (testado: erro "no genes annotated"); as réplicas de um mesmo prefixo têm sempre o mesmo gene (0 de 5.190 diferem), então nada se perde |
| 24/11/2026 | Manter **um arquivo por cluster** (sondas + listas de genes, com e sem corte de Δβ), em vez de uma tabela única por k | Escolha da pesquisadora: arquivos menores, um por cluster, mais fáceis de abrir e de usar direto no enriquecimento |

## Enriquecimento funcional: `enriquecimento_gometh.R` (roda no Mac)
| Data | Decisão | Motivo |
|---|---|---|
| 24/11/2026 | `missMethyl::gometh` (array.type = "EPIC_V2"), coleções **GO e KEGG**; `sig.cpg` = sondas de cada `_sitios_CpG(_db20)`, separadas em **hiper** e **hipo**; `all.cpg` = `12_universo_sondas` | Corrige o nº de sondas por gene; hiper e hipo têm interpretação diferente |
| 24/11/2026 | Lista só é testada com **≥ 10 genes** distintos (as demais aparecem no resumo com `Termos_FDR05 = NA`) | Decisão da pesquisadora; abaixo disso o teste não tem poder e geraria p-valores sem sentido |
| 24/11/2026 | Roda uma vez, sobre as tabelas **PT** | Os nomes dos termos GO/KEGG vêm em inglês de qualquer forma; os números não dependem do idioma |
| 24/11/2026 | Arquivo por lista (`13_<lista>_<direção>.csv`, GO e KEGG juntos, coluna `Colecao`) só com termos de P < 0,05; `13_enriquecimento_resumo.csv` com nº de termos FDR < 0,05 | Mesmo padrão de um arquivo por cluster; o resumo mostra também as listas não testadas |
| 24/11/2026 | 449 das 708.786 sondas (0,06%; 447 cg, 2 ch) não existem na anotação `20a1.hg38` e ficam fora do universo e das listas do enriquecimento | Estão no manifesto do sesame mas não na anotação; sem gene anotado, o gometh não as usaria de qualquer forma |
| 29/11/2026 | KEGG baixado **uma vez** (`missMethyl:::.getKEGG()`) e guardado com a data em `enriquecimento/kegg_hsa.rds`; testes KEGG com `gsameth()` sobre essa cópia | O gometh baixa o KEGG a cada chamada e a rodada caiu por falha de rede; a cópia também fixa a versão do KEGG para os métodos. Testado: P.DE idêntico ao `gometh(collection = "KEGG")` |
| 24/11/2026 | Testado em dados simulados: lista de genes HOX → "anterior/posterior pattern specification" (FDR ~1e-30); lista aleatória → 0 termos | Confirma que o mapeamento prefixo → réplica e o universo funcionam |

| 29/11/2026 | Script reescrito em **tidyverse**, sem funções próprias (um pipe por etapa); mesmo cálculo | Escolha da pesquisadora: código direto e reproduzível. Testado: termos e P.DE idênticos à versão anterior. Genes contados após retirar as sondas sem anotação |

| 02/12/2026 | Enriquecimento incorporado ao `.qmd` (chunk `enriquecimento`, depois da caracterização), mesmo código do script, KEGG lido de `params$kegg` (cópia de 29/11) | Pesquisadora quer um relatório HTML único e atualizado; testado em PT e EN: termos e P.DE idênticos ao script. Pasta para a VM: `PARA_VM_v4/` |

Uso: rodar a partir de `pipeline_final`: `Rscript enriquecimento_gometh.R` (entrada `enriquecimento_drive/tabelas`, saída `enriquecimento_drive/enriquecimento`). Carregar o `tidyverse` **depois** do missMethyl (senão `select()`/`rename()` do Bioconductor mascaram os do dplyr).

### Arquivos gerados por cluster (`saida_pt/tabelas`, `saida_en/tabelas`)
- `12_cluster<C>_sitios_CpG.csv`: todas as sondas selecionadas, com gene, região do gene, ilha CpG, chr, pos, logFC, DeltaBeta, p, FDR, direção, regra
- `12_cluster<C>_genes.csv`, `_genes_hiper.csv`, `_genes_hipo.csv`: genes dessas mesmas sondas
- `12_cluster<C>_sitios_CpG_db20.csv`, `_genes_db20.csv`, `_genes_hiper_db20.csv`, `_genes_hipo_db20.csv`: o mesmo, só com \|Δβ\| ≥ 0,20
- `12_cluster_resumo.csv`: nº de amostras, sondas e genes por cluster e direção (com e sem o corte de Δβ)
- Mesmo conjunto com prefixo `12_k4_cluster` para k = 4
- `12_universo_sondas.csv`, `12_universo_genes.csv`

### Como refazer só esta etapa
Na pasta da VM: `Rscript retomar_caracterizacao_v3.R` (usa `intermediarios/01_matriz_filtrada.rds` e `02_agrupamentos.rds` e executa o próprio chunk do `.qmd`).

## Reorganização da pasta PRONON (03/12/2026)
- Estrutura nova: 00_LEIA-ME … 07_Referencias + _versoes_anteriores. Somente movimentações; o log fica em `PRONON/00_LEIA-ME/log_reorganizacao_03-12-2026.tsv`.
- "Metiloma - SMD" → `03_Metiloma` (estrutura interna mantida; os caminhos relativos do qmd continuam valendo). "MAF - PAINEL SEQUENCIAMENTO [MARIA]" → `04_Painel_NGS_MAF`.
- Banco clínico oficial → `dados/banco_clinico.xlsx`. Caminhos atualizados em graficos_maf.R, revisao_variantes.R, 00_montar_pdata_PT.R e 02_tabelas_descritivas.R. As saídas do MAF agora vão para resultados_original_19-11-2026/ ou resultados_VAF2_alt10_03-12-2026/.
- Pendente: organização interna de Analise_R depois da rodada v4.

## Painel NGS: variantes de splicing (03/12/2026)
- Splice_Region (17 variantes) continua fora da análise, como no padrão `vc_nonSyn` do maftools e na convenção do TCGA. A maioria tem VAF de 3–6% e são deleções recorrentes em homopolímero (artefato); as que têm VAF ~50% (JAK2, IDH1, ATM) parecem polimorfismos. Decisão da usuária: manter como está, sem análise de sensibilidade com SpliceAI.
- A única variante Splice_Site está num gene fora dos 10 do painel (DDX41). Fica sinalizada: perguntar ao laboratório se o DDX41 está no painel.

## Metiloma × painel NGS (03/12/2026, exploratório)
- Ligação: ID_amostra (metiloma) → ID_REDCAP (painel) pelo pdata_pronon_REDCap_PT.csv. Os 36 pacientes do metiloma pós-QC têm painel.
- Mutações: os mesmos critérios da análise nova do painel (10 genes; classes codificantes + Splice_Site; VAF ≥ 2% e ≥ 10 leituras alternativas). Paciente sem variante no gene = não mutado.
- (1) Mutações × clusters de consenso k = 3 (rodado no Mac: `cruzamento_NGS/mutacoes_x_clusters.R`). Fisher exato por gene (2 × 3), FDR de BH, o mesmo teste do T_fisher_n93 do painel. Resultado: nenhum gene difere (todos FDR ≥ 0,47).
- (2) Chunk `ngs-metilacao` no qmd (rodar na VM com `retomar_ngs_metilacao.R`; novo parâmetro `maf`; saídas 14_*, porque 13_* é do enriquecimento):
  (a) β médio do promotor (sítios Illumina TSS200/TSS1500 anotados ao gene) dos 10 genes, por grupo, Kruskal-Wallis + BH; os pacientes mutados no gene ficam marcados no gráfico.
  (b) β médio global por categoria de ilha CpG nos mutados × não mutados em TET2, IDH1/2 (juntos: mesmo mecanismo, 2-HG inibe TET) e DNMT3A, com Wilcoxon + BH. Escolha a priori pelo efeito conhecido na metilação (TET2/IDH: hipermetilação; DNMT3A: hipometilação).
  Limitações: n pequeno (TET2 11, DNMT3A 5, IDH1/2 3) e sem ajuste para blastos ou grupo, por isso é descritivo. Inclui a TET2 p.Asn312Asp sinalizada.

## Paralelização na VM (03/12/2026)
- Pedido da usuária: tudo o que roda na VM deve ser paralelizado. No setup, `paralelo <- BiocParallel::MulticoreParam(núcleos − 2)`, a mesma infraestrutura que o sesame já usa (`BPPARAM`).
- Onde se aplica: openSesame (pré-processamento e QC bruto), KnowYourCG dos candidatos, DMRcate (4 contrastes) e enriquecimento GO/KEGG/KYCG (uma lista por núcleo, com `bplapply`/`bpmapply`). O resultado é o mesmo; muda só o tempo. ConsensusClusterPlus não tem opção de paralelização e continua em série (seed 1234).
- Na rodada v4 (sem paralelização), o enriquecimento levou cerca de 2 h usando 1 núcleo.

## Painel NGS: código reescrito (03/12/2026)
- `04_Painel_NGS_MAF/analise_painel_ngs.qmd` substitui o `graficos_maf.R` + `traducao_maftools.R`: um chunk por etapa, tidyverse, sem funções próprias e sem argumentos de linha de comando (a pesquisadora não conseguia rodar o script antigo no R). Roda chunk a chunk no RStudio ou com **Render**, que gera o HTML e salva as figuras em `resultados_painel_ngs/figuras/` (nome do chunk) e as tabelas em `resultados_painel_ngs/tabelas/`.
- Escolhas da pesquisadora: formato qmd; só a análise nova (VAF ≥ 2% e ≥ 10 leituras); só em português por enquanto.
- Conferido: Fisher (3 grupos e SMD × LMA-s), frequência por gene e grupo, hotspots, TET2 p.Asn312Asp, mafCompare e geneSummary **iguais** à análise de 03/12 (diferenças só depois da 14ª casa decimal).
- O que mudou: saiu a tradução forçada dos textos internos do maftools (`traducao_maftools.R` reescrevia as funções do pacote), então textos fixos como "TMB" e "No. of samples" ficam em inglês; classes de variante, faixas clínicas, grupos e eixos dos ggplot continuam em português. Saíram o oncostrip (repete o oncoplot) e o Ti/Tv (sem sentido num painel de 10 genes). As tabelas mantêm os nomes de coluna do maftools.

## Leitura do KnowYourCG (03/12/2026)
- A coluna `estimate` do `testEnrichment` (teste de Fisher) é **log2 do odds ratio** (conferido no código do pacote: `estimate = log2(odds_ratio)`). Ao reportar: 3,0 = OR ≈ 8; 1,0 = OR 2. Os docs que diziam "vezes o esperado" foram corrigidos.
- Rodada v4 em português concluída (HTML de 03/12, 17:40). Caracterização k = 3: C2 hipometilado em enhancers e sítios CEBPA/CEBPB (granulocítico), C3 hipermetilado em alvos de PRC2 (EZH2, JARID2, H3K27me3, TSS bivalente), C1 hipermetilado em sítios de ETV6/BATF/TBX21/RUNX3.

## Organização da pasta 03_Metiloma (03/12/2026)
- Estrutura: `01_dados`, `02_reanalise_clinica`, `03_analise_metiloma` (este arquivo, o qmd, anotação, KEGG, cruzamento NGS), `04_resultados`, `05_VM`, `_versoes_anteriores`. A pasta `Analise_R` (com `pipeline_final` e `RE-ANALISE_...`) deixou de existir. Log em `PRONON/00_LEIA-ME/log_reorganizacao_03-12-2026.tsv`.
- Parâmetros do qmd: `rds` e `pdata` em `dados/`, `kegg` na própria pasta (cópia da que está em `05_VM`), `maf` em `dados/cohort.maf`. Caminhos atualizados também em `00_montar_pdata_PT.R`, `02_tabelas_descritivas.R`, `mutacoes_x_clusters.R` e `04_Painel_NGS_MAF/revisao_variantes.R`.
- Antes, a pesquisadora apagou as versões antigas (pacote de 19/11, PARA_VM v3, enriquecimento_drive, relatórios .docx e `Analise_R/pdata_pronon.csv`). Por isso o `00_montar_pdata_PT.R` passou a ler barcode, chip e posição de `01_dados/pdata_pronon_atualizado.csv`. Testado: gera o mesmo pdata, só com as linhas em outra ordem; o arquivo usado na análise não mudou. O `01_reanalise_clinica_PT.R` (clusters de 19/11) dependia do arquivo apagado e foi para `_versoes_anteriores`: está substituído pelo qmd v4.
- Testado: o cruzamento mutações × clusters dá a mesma tabela; todos os arquivos dos parâmetros do qmd existem nos caminhos novos.

## Rodada v5: amostras 12 e 26 mantidas, tudo em figura e SVD (04/12/2026)
- **12 e 26 entram na análise.** A exclusão vinha da análise de agosto/2026 e nunca tinha sido decidida pela pesquisadora. Pelas métricas do sesame, uma tem intensidade baixa e desequilíbrio de canais e a outra tem β médio global baixo, mas as duas passam nos filtros de qualidade e por isso ficam. Agora a análise de sensibilidade (2) é **sem 12 e 26** (antes era "com").
- **Nova figura SVD**, que reproduz o `champ.SVD` do ChAMP (o código foi lido no pacote). O ChAMP não carrega neste R porque falta o RPMM, então não depende dele. Como é feita:
  - β centrado por sítio e SVD.
  - Número de componentes pela teoria de matrizes aleatórias (`isva::EstDimRMT`, a mesma estimativa do ChAMP), no máximo 20.
  - Cada componente contra cada variável: Kruskal-Wallis para as categóricas e regressão linear para as numéricas (como no ChAMP).
  - Cores nas mesmas faixas do ChAMP: p < 1e-10, < 1e-5, < 0,01, < 0,05 e ≥ 0,05.
  - Variáveis: as mesmas da tabela de R² (idade, blastos, hemoglobina, plaquetas, grupo, sexo, celularidade, BeadChip) mais a **posição no chip** (`Posicao_chip`), que é nova no pdata do qmd e só entra nesta figura.
  - Amostras com NA numa variável ficam fora só daquele teste.
- Novas figuras:
  - candidatos por contraste;
  - escolha de k (PAC, consenso médio, menor cluster);
  - clusters × grupo;
  - p-valores de clusters × clínica (heatmap);
  - clínica numérica e categórica por cluster;
  - número de sítios por cluster;
  - top-15 termos GO/KEGG por lista (FDR < 0,05);
  - KYCG em dot plot por lista com FDR < 0,05.
- VM: as rodadas pt e en rodam **ao mesmo tempo**, cada uma com metade dos núcleos menos 1 (variável `NUCLEOS`; a en roda numa cópia temporária do qmd). Isso muda só o tempo, não os resultados. O ConsensusClusterPlus não tem opção de paralelizar.
- Script R puro (`analise_metiloma.R`) gerado do qmd com `knitr::purl`: é o mesmo código, só para leitura e execução linha a linha. Ao mudar o qmd, gerar de novo.

## Enriquecimento em série (14/12/2026)
- A rodada pt de 12/12 morreu no chunk `enriquecimento` (40/43), sem mensagem de erro; a VM ficou ociosa e o R não existia mais. Os chunks 1–39 terminaram.
- Causa provável: GO e KEGG rodavam com `bplapply` (MulticoreParam, fork), e o `gometh`/`gsameth` consulta o GO.db/org.Hs.eg.db (SQLite), que não é seguro em processos criados por fork. Não confirmado pelo `dmesg`.
- **Mudança:** GO e KEGG passam a rodar **em série** (`map`); o KnowYourCG continua em paralelo (como no `kycg-dmps`, que rodou). Mesmo cálculo e mesmo resultado; só o tempo muda (na v4, em série, levou ~2 h).
- Retomada sem repetir as etapas anteriores: `05_VM/PARA_VM_v4/retomar_enriquecimento.R` (executa os chunks `setup`, `enriquecimento` e `sessao` do próprio qmd, com `intermediarios/01_matriz_filtrada.rds` e as listas `12_*` já gravadas). Não gera o HTML: para o HTML, é preciso um render completo.
- Pasta `results/` (14/12/2026): o setup sempre a cria, mas ela só seria usada se o `sdfs_betas.rds` não existisse (e salvaria em `results/`, não em `params$rds`). Decisão da pesquisadora: deixar como está.

## Painel NGS: versão oficial (14/12/2026)
- O `analise_painel_ngs.qmd` de 03/12 foi perdido no OneDrive (dez/2026) e **reconstruído em 08/12** a partir deste arquivo, do `graficos_maf.R` e do `cohort.maf`. **Decisão da pesquisadora: a versão reconstruída é a oficial e a única mantida**; a de 03/12 (recuperada do histórico) foi para a Lixeira.
- Mesmos critérios de 03/12 (10 genes; codificantes + Splice_Site; VAF ≥ 2% e ≥ 10 leituras alternativas; denominador 93). Conferido tabela por tabela contra a versão de 03/12: **mesmos números** em Fisher (3 grupos e SMD × LMA-s), frequência por gene e grupo, hotspots, mafCompare, oncodrive, enriquecimento clínico e resumos do maftools (só muda a ordem de linhas/colunas em algumas).
- Diferenças só de apresentação:
  - lollipops: `F05-lollipop-*` e `F06-lollipop-smd-vs-lma-*` (antes `L-*` e `L2-*`);
  - `T_TET2_N312D_sinalizada.csv`: lista as variantes (antes resumia por paciente);
  - `T_mutacoes_por_paciente.csv`: traz mais estatísticas (dp, quartis, genes mutados).
- Local: `04_Painel_NGS_MAF/` (qmd, R, HTML, `resultados_painel_ngs/`); cópia fora do OneDrive em `~/Documents/Backup_painel_NGS_14-12/`; código no GitHub (`painel_ngs/`).
