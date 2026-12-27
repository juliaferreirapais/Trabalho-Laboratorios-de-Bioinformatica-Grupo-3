# O gene *alkB1* e a oxidação de alcanos em *Alcanivorax borkumensis* SK2

**Júlia Pais · Grupo 3 · Laboratórios de Bioinformática · 2026/2027**

[Notebook da análise](../alkB1_pronto.ipynb) · [DNA de *alkB1*](ABO_2707.fasta) · [Tradução de AlkB1](ABO_2707_translated.fasta) · [Análise complementar da proteína](README_proteina.md)

## 1. Objetivo e resultado principal

O genoma de *Alcanivorax borkumensis* SK2 contém dois genes anotados como hidroxilases de alcanos, *alkB1* e *alkB2*. Como identificar o gene que foi extraído e determinar o seu papel na utilização de hidrocarbonetos pela bactéria?

A sequência analisada corresponde ao gene ***alkB1* (ABO_2707)**. A localização no cromossoma e os genes vizinhos distinguem este locus de *alkB2*. A sua sequência codificante traduz-se numa proteína de 404 aminoácidos que coincide integralmente com a entrada revista Q0VKZ3 do UniProt. A AlkB1 participa na primeira etapa da oxidação terminal de *n*-alcanos, convertendo-os em álcoois primários.

A evidência que liga o gene ao crescimento da bactéria vem de [Hara et al. (2004)](https://doi.org/10.1046/j.1462-2920.2003.00550.x). Ao estudarem o efeito da inativação de genes em SK2, os autores demonstraram a importância de *alkB1* na utilização de *n*-alcanos de cadeia curta. A análise bioinformática permite perceber como a sequência e a organização do genoma são compatíveis com esse resultado experimental.

## 2. Identificação e caracterização do gene

O módulo `genome.py` localizou o gene pelo identificador `ABO_2707` no [registo GenBank de SK2](../AM286690.gb). As anotações `gene` e `CDS` ocupam o mesmo intervalo. A primeira identifica o gene e a segunda especifica a região traduzida, o produto e o código genético utilizado.

| Característica | Resultado |
|---|---|
| Organismo | *Alcanivorax borkumensis* SK2 |
| Genoma de referência | [AM286690.1](https://www.ncbi.nlm.nih.gov/nuccore/AM286690.1) · cromossoma circular de 3 120 143 pb |
| Símbolo e *locus tag* | *alkB1* · `ABO_2707` |
| Localização | 3 063 242–3 064 456, cadeia positiva, coordenadas inclusivas do GenBank |
| Comprimento do gene e da CDS | 1 215 pb |
| Composição da sequência | 305 A, 333 T, 295 C e 282 G |
| Conteúdo em G+C | 47,49% no gene e 54,73% no cromossoma |
| Codões de início e de terminação | ATG e TAA |
| Tabela de tradução | 11, conforme a anotação da CDS |
| Produto | Alcano 1-mono-oxigenase 1, também designada AlkB1 |
| Acessos da proteína | [CAL18155.1](https://www.ncbi.nlm.nih.gov/protein/CAL18155.1) · [UniProtKB/Swiss-Prot Q0VKZ3](https://www.uniprot.org/uniprotkb/Q0VKZ3/entry) |
| Classificação enzimática | EC 1.14.15.3 |

**Verificação da extração.** A sequência do [FASTA de DNA](ABO_2707.fasta) coincide com o intervalo indicado no cromossoma. Como as duas extremidades estão incluídas, o comprimento é 3 064 456 − 3 063 242 + 1 = **1 215 pb**. Os 405 codões incluem um codão de terminação, o que explica os **404 aminoácidos** do [FASTA proteico](ABO_2707_translated.fasta).

O teor de G+C de *alkB1* é cerca de 7,24 pontos percentuais inferior à média do cromossoma. A diferença é uma característica da sequência. Por si só, não permite concluir que o gene tenha sido adquirido por transferência horizontal.

## 3. Contexto genómico e regulação

### Como distinguir *alkB1* de *alkB2*?

Os dois genes têm o mesmo número EC no registo GenBank. Por isso, pesquisar apenas o nome da enzima poderia levar à seleção do outro gene. O identificador `ABO_2707` distingue *alkB1* de *alkB2* (`ABO_0122`), localizado entre as posições 130 408 e 131 556 do mesmo cromossoma.

A região em torno de *alkB1* reúne genes associados à regulação, à transferência de eletrões e à oxidação de hidrocarbonetos. A tabela segue a ordem das coordenadas no [genoma AM286690.1](https://www.ncbi.nlm.nih.gov/nuccore/AM286690.1).

| Gene | Locus | Coordenadas | Cadeia | Papel anotado |
|---|---|---:|:---:|---|
| *alkS* | ABO_2706 | 3 060 396–3 063 014 | − | Regulador positivo de *alkB1GHJ* |
| ***alkB1*** | **ABO_2707** | **3 063 242–3 064 456** | **+** | **Hidroxilação terminal de alcanos** |
| *alkG* | ABO_2708 | 3 064 575–3 065 099 | + | Rubredoxina que participa na transferência de eletrões |
| *alkH* | ABO_2709 | 3 065 151–3 066 605 | + | Oxidação de aldeídos a ácidos carboxílicos |
| *alkJ* | ABO_2710 | 3 066 633–3 068 240 | + | Oxidação de álcoois a aldeídos |

O gene *alkS* está orientado no sentido oposto ao de *alkB1*. Entre as duas regiões anotadas existem 227 pb. Já *alkB1*, *alkG*, *alkH* e *alkJ* apresentam a mesma orientação. Esta organização é coerente com a descrição do conjunto de genes de degradação de alcanos em SK2 por [Schneiker et al. (2006)](https://doi.org/10.1038/nbt1232).

### O que se sabe sobre a expressão de *alkB1*?

A [entrada Q0VKZ3](Q0VKZ3_uniprot.json) associa a indução de *alkB1* a AlkS e à presença de *n*-alcanos. Em SK2, Schneiker et al. descrevem a indução dos dois sistemas de hidroxilação por *n*-alcanos. Na estirpe **AP1**, [van Beilen et al. (2004)](https://doi.org/10.1111/j.1462-2920.2004.00567.x) observaram resposta do promotor de *alkB1* ao *n*-octano.

Estas observações apoiam uma regulação dependente do substrato. A análise realizada em SK2 delimitou o intervalo entre os genes pelas coordenadas do GenBank. A posição exata do promotor e do sítio de ligação de AlkS em SK2 permanece por confirmar.

## 4. Comparação da sequência de DNA por BLASTN

O módulo `blast.py` pesquisou a sequência completa de 1 215 pb. O notebook pediu até dez resultados, com limiar de E-value de 10⁻⁵. A chamada indicou `nt` e o [XML do BLASTN](blast_result_ABO_2707_blastn_13c765bff756.xml) identifica a base efetivamente pesquisada como `core_nt`.

A identidade mede a fração de posições iguais no primeiro alinhamento local de cada resultado. A cobertura indica quanto da sequência de *alkB1* ficou incluído nesse alinhamento. O XML apresenta E-value de 0,0 para os dez resultados, por limite de representação numérica.

| Acesso | Origem do registo | Bases idênticas/alinhadas | Identidade | Cobertura |
|---|---|---:|---:|---:|
| AM286690.1 | *A. borkumensis* SK2 | 1 215/1 215 | 100,00% | 100,00% |
| AB110225.1 | *A. borkumensis*, CDS completa de *alkB1* | 1 214/1 215 | 99,92% | 100,00% |
| KF154138.1 | Bactéria não cultivada, clone C45, CDS parcial | 1 212/1 212 | 100,00% | 99,75% |
| AJ295164.1 | *A. borkumensis* AP1 | 1 209/1 215 | 99,51% | 100,00% |
| AP014613.1 | *Alcanivorax* sp. NBRC 101098 | 1 209/1 215 | 99,51% | 100,00% |
| OY829390.1 | *Marinobacter alexandrii* | 1 025/1 211 | 84,64% | 99,67% |
| CP021334.1 | *Marinobacter salarius*, plasmídeo pHL2708Z5 | 953/1 173 | 81,24% | 96,54% |
| CP045324.1 | *Marinobacter* sp. THAF197a | 950/1 173 | 80,99% | 96,54% |
| CP138917.1 | *Marinobacter* sp. MIT932201 | 950/1 173 | 80,99% | 96,54% |
| CP045367.1 | *Marinobacter* sp. THAF39 | 950/1 173 | 80,99% | 96,54% |

O primeiro resultado recupera o próprio intervalo usado para extrair o gene. Serve como controlo da extração. O clone C45 mostra por que razão é necessário considerar também a cobertura. Embora apresente 100% de identidade, deixa três bases da referência fora do alinhamento.

As sequências de *Alcanivorax* estão entre as mais próximas da referência. Entre os resultados de *Marinobacter* surge uma sequência plasmídica. Esta localização diz respeito ao registo CP021334.1. Em SK2, *alkB1* está no cromossoma.

## 5. As diferenças no DNA alteram a proteína?

A comparação dos alinhamentos de DNA com a tradução permitiu distinguir dois casos. As posições abaixo são contadas a partir da primeira base da CDS de *alkB1* de SK2.

| Comparação com SK2 | Diferenças no DNA | Consequência na proteína |
|---|---|---|
| [AB110225.1](https://www.ncbi.nlm.nih.gov/nuccore/AB110225.1) | Uma diferença na base 100. O codão 34 passa de CCA a GCA. | Prolina em SK2 e alanina em BAC98365.1. A diferença P34A também surge em `prot3`. |
| [AJ295164.1](https://www.ncbi.nlm.nih.gov/nuccore/AJ295164.1), estirpe AP1 | Seis diferenças distribuídas pelos codões 131, 136, 160, 165 e 214. | As cinco alterações de codão são sinónimas. A sequência de aminoácidos mantém-se no segmento comparado. |

Na comparação com AP1, o codão 131 difere em duas bases, de TTG para CTA. Ambos codificam leucina. Este exemplo mostra como **seis diferenças no DNA podem conservar a tradução, enquanto uma única diferença noutro registo pode alterar um aminoácido**. A comparação identifica diferenças entre sequências depositadas. A origem dessas diferenças e o seu efeito na atividade permanecem em aberto.

## 6. Comparação da proteína e árvore filogenética

O [BLASTP](blast_result_CAL18155_1_blastp_2295c2b4036b.xml) comparou CAL18155.1 com a base `nr`, usando o mesmo limiar de 10⁻⁵. Os dez resultados cobrem 100% da consulta e apresentam E-value de 0,0 no XML. A tabela identifica as folhas da árvore e relaciona os resultados do BLASTP com a [comparação das sequências completas](variantes_alkB1.tsv).

| Árvore | Acesso | Organismo ou grupo anotado | Identidade BLASTP | Diferenças no alinhamento múltiplo |
|---|---|---|---:|---:|
| `query` | CAL18155.1 | *A. borkumensis* SK2 | Referência | — |
| `prot1` | WP_011589978.1 | *Alcanivorax*, várias espécies | 100,00% | 0 |
| `prot2` | WP_035459793.1 | *Alcanivorax*, sem espécie definida | 99,75% | 1 |
| `prot3` | BAC98365.1 | *A. borkumensis* | 99,75% | 1 |
| `prot4` | MAC16653.1 | *Alcanivorax* sp. | 99,75% | 1 |
| `prot5` | WP_411353609.1 | *Marinobacter alexandrii* | 91,83% | 35 |
| `prot6` | WP_212749106.1 | *Marinobacter*, várias espécies | 87,41% | 53 |
| `prot7` | RCW72391.1 | *Marinobacter nauticus* | 87,16% | 72 |
| `prot8` | QFS88926.1 | *Marinobacter* sp. THAF197a | 87,16% | 72 |
| `prot9` | MDX5440254.1 | Bactéria da família Alteromonadaceae | 87,16% | 65 |
| `prot10` | MCC4270641.1 | *Marinobacter nauticus* | 87,16% | 65 |

O MAFFT alinhou as [11 entradas](hits_prot.fasta) em [425 colunas](hits_prot_aligned.fasta). Existem 10 sequências distintas, pois a referência e `prot1` são idênticas. O módulo `msa_phylo.py` calculou distâncias a partir da identidade e construiu a árvore pelo método *Neighbor-Joining*.

![Árvore de AlkB1 e dez homólogos, com query e prot1 a prot4 separados por ramos muito curtos.](phylo_alkB1.png)

**Figura 1.** A folha `query` representa CAL18155.1. O comprimento horizontal dos ramos indica a distância entre sequências. A ordem vertical das folhas facilita a leitura.

Os ramos curtos entre a referência e `prot1` a `prot4` refletem a elevada conservação entre as proteínas de *Alcanivorax*. Os restantes homólogos, sobretudo de *Marinobacter*, apresentam mais diferenças. O BLASTP mede identidade num alinhamento local, enquanto a última coluna da tabela conta diferenças no alinhamento completo, incluindo inserções e deleções. Em `prot7`, por exemplo, 51 substituições e 21 colunas com inserções perfazem 72 diferenças.

A árvore representa a história das sequências selecionadas para esta proteína. A amostra de dez resultados, a ausência de valores de suporte dos ramos e a falta de uma árvore de espécies para comparação limitam as conclusões sobre a evolução de *alkB1*.

## 7. Evidências funcionais e estruturais da AlkB1

### Propriedades e localização

A [análise físico-química](propriedades.json) da tradução de *alkB1* indicou uma massa molecular de 46,47 kDa, ponto isoelétrico teórico de 6,44, índice de instabilidade de 45,13, aromaticidade de 13,1% e hidropatia média (GRAVY) de −0,10.

O GRAVY resume a sequência inteira. A presença de regiões hidrofílicas pode compensar a contribuição das hélices hidrofóbicas. O UniProt anota a AlkB1 como proteína da membrana interna com seis segmentos transmembranares. O Phobius prevê seis e o TMHMM prevê sete. O segmento adicional do TMHMM situa-se entre os resíduos 338 e 360. A localização membranar tem, por isso, suporte mais consistente do que o número exato de hélices.

### Domínios e família

O [InterProScan](interpro_alkB1.tsv) produziu 23 registos, incluindo previsões de topologia. Três correspondências foram associadas a entradas InterPro.

| Base e assinatura | Resíduos | E-value | Classificação |
|---|---:|---:|---|
| Pfam PF00487 | 125–348 | 4,2 × 10⁻²⁵ | [IPR005804](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR005804/) · domínio de dessaturase de ácidos gordos |
| CDD cd03512 | 51–365 | 2,10637 × 10⁻¹⁵⁶ | [IPR033885](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR033885/) · hidroxilase de alcanos |
| PANTHER PTHR38674 | 23–393 | 3,5 × 10⁻¹⁰⁶ | [IPR033885](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR033885/) · alcano 1-mono-oxigenase |

As três assinaturas sobrepõem-se. A assinatura Pfam reconhece um domínio partilhado por uma família enzimática mais ampla. A atribuição à família das mono-oxigenases de alcanos e xileno apoia-se sobretudo nas correspondências CDD e PANTHER. A sequência revista Q0VKZ3 e os estudos em SK2 permitem especificar a função de AlkB1.

### Estrutura, conservação e variantes

A entrada UniProt consultada não apresentava uma estrutura experimental associada no PDB. Utilizou-se o [modelo AlphaFold de Q0VKZ3](estrutura_alkB1.pdb), versão 6, com 404 resíduos na cadeia A. O [pLDDT médio](confianca_alkB1.tsv) é de **93,34**. As 29 posições com pLDDT inferior a 70 concentram-se nos resíduos 1–17 e 393–404.

O UniProt associa por semelhança oito histidinas à ligação de dois iões de ferro. As posições **H143, H147, H173, H177, H178, H317, H320 e H321** mantêm histidina em todas as 11 entradas do alinhamento. Os seus valores de pLDDT variam entre 95,06 e 97,94. O modelo apresenta elevada confiança local nestas posições, mas não contém os iões de ferro. A geometria da ligação aos metais permanece por confirmar.

| Homólogo | Única substituição face à referência | Contexto no modelo de SK2 |
|---|---|---|
| `prot2` | T400I | Extremidade C-terminal, pLDDT 32,50. A orientação local é incerta. |
| `prot3` | P34A | Primeira hélice transmembranar anotada, pLDDT 97,56. Corresponde à diferença na base 100 observada no BLASTN. |
| `prot4` | G381E | Região posterior à última hélice anotada, pLDDT 96,44. |

Nenhuma destas três substituições coincide com as oito histidinas. O pLDDT avalia a confiança no modelo de referência. Os dados disponíveis não permitem medir o efeito das substituições na estabilidade ou na atividade da enzima. A análise abrange diferenças entre homólogos depositados e exclui exemplos fictícios de variantes de engenharia.

## 8. Integração na via e conclusão

A AlkB1 catalisa a hidroxilação terminal de *n*-alcanos (EC 1.14.15.3). A entrada revista [Q0VKZ3](https://www.uniprot.org/uniprotkb/Q0VKZ3/entry) indica preferência por hidrocarbonetos C5–C12. A reação [RHEA:19341](https://www.rhea-db.org/rhea/19341) ilustra a transformação do octano.

> Octano + 2 rubredoxinas reduzidas + O₂ + 2 H⁺ → octan-1-ol + 2 rubredoxinas oxidadas + H₂O

A presença de *alkG* imediatamente a seguir a *alkB1* é coerente com a participação da rubredoxina na transferência de eletrões. Na via estudada pelo grupo, o álcool produzido por AlkB1 pode ser oxidado a aldeído por AlkJ e depois a ácido gordo por AlkH. AlkK participa na ativação do ácido gordo a acil-CoA. O gene *alkK* (`ABO_2748`) encontra-se noutra região cromossómica.

**Conclusão.** A localização de `ABO_2707` identifica o gene como *alkB1*. A tradução, as assinaturas de família e a conservação dos resíduos associados ao ferro apoiam a sua função na oxidação inicial de alcanos. Os resultados de Hara et al. ligam esta função à capacidade de SK2 utilizar alcanos de cadeia curta. A persistência de crescimento em alguns alcanos de cadeia média após inativação de *alkB1* e *alkB2* mostra que outros sistemas também contribuem para o fenótipo da bactéria.

## 9. Métodos, ficheiros e reprodução

O notebook [alkB1_pronto.ipynb](../alkB1_pronto.ipynb) utiliza os seis módulos do grupo. Na organização usada nesta análise, o notebook, os módulos, `requirements.txt` e o registo `AM286690.gb` ficam na pasta imediatamente acima de `alkB1/`. Esta pasta reúne os resultados e os dados guardados das consultas externas.

1. Abrir no VS Code a pasta que contém o notebook e os seis ficheiros Python.
2. Criar um ambiente virtual com Python 3 e instalar as dependências. Os comandos abaixo aplicam-se ao terminal do macOS ou Linux, na pasta do notebook.

   ```bash
   python3 -m venv .venv
   source .venv/bin/activate
   python -m pip install -r requirements.txt
   ```

3. Abrir o notebook com a extensão Jupyter e selecionar o kernel do ambiente `.venv`. A primeira célula também verifica a presença de Biopython, Requests, Matplotlib e Truststore. A instalação de pacotes em falta requer internet.
4. Reiniciar o kernel e executar as células por ordem com **Run All**. A célula de configuração mostra a pasta de resultados. No final, verificar a tabela de diferenças e as posições conservadas.

**Dados guardados.** O notebook reutiliza os XML do BLAST, os registos do UniProt, o alinhamento, o resultado do InterProScan e o modelo estrutural quando estão disponíveis com os nomes esperados. As consultas em falta podem exigir internet e um endereço de contacto. O endereço é pedido durante a execução e deve ficar fora do código publicado.

**Programas externos.** Para refazer o alinhamento, o executável `mafft` tem de estar disponível no terminal. A execução documentada usou o MAFFT 7.526. Com o alinhamento guardado, esta etapa é reutilizada. Quando falta o TSV do InterProScan, o notebook envia a sequência proteica e o contacto ao serviço do EMBL-EBI. O módulo do grupo lê o resultado.

### Etapas e ficheiros

| Etapa | Módulo | Dados e resultados em `alkB1/` |
|---|---|---|
| 1. Localizar o gene e extrair a tradução da CDS | [genome.py](../genome.py) | [DNA](ABO_2707.fasta) e [proteína](ABO_2707_translated.fasta) |
| 2. Pesquisar sequências semelhantes | [blast.py](../blast.py) | [BLASTN](blast_result_ABO_2707_blastn_13c765bff756.xml) e [BLASTP](blast_result_CAL18155_1_blastp_2295c2b4036b.xml) em XML |
| 3. Alinhar a proteína com os seus homólogos e construir a árvore | [msa_phylo.py](../msa_phylo.py) | [Sequências completas](hits_prot.fasta), [alinhamento MAFFT](hits_prot_aligned.fasta) e [árvore](phylo_alkB1.png) |
| 4. Caracterizar a proteína e interpretar as assinaturas | [protein_analysis.py](../protein_analysis.py) | [Propriedades](propriedades.json), [pesquisa UniProt](uniprot_search_07fdbf7a455d.json), [registo Q0VKZ3](Q0VKZ3_uniprot.json) e [InterProScan](interpro_alkB1.tsv) |
| 5. Avaliar o modelo tridimensional | [structure_analysis.py](../structure_analysis.py) | [Modelo AlphaFold](estrutura_alkB1.pdb) e [pLDDT por resíduo](confianca_alkB1.tsv) |
| 6. Comparar os homólogos com a referência | [variants_analysis.py](../variants_analysis.py) | [Diferenças face a CAL18155.1](variantes_alkB1.tsv) e análise da conservação no notebook |

O ficheiro `estrutura_alkB1.pdb` contém o mesmo modelo que `AF-Q0VKZ3-F1-model_v6.pdb`. O notebook utiliza o primeiro nome para ler o modelo local. A análise de diferenças utiliza diretamente `hits_prot_aligned.fasta`, o mesmo alinhamento usado na árvore.

Os cálculos de composição em bases, a descrição da vizinhança genómica e a comparação codão a codão complementam as saídas do notebook. Foram obtidos por leitura do GenBank, do FASTA e dos alinhamentos guardados no XML do BLASTN. Novas pesquisas podem devolver resultados diferentes à medida que as bases de dados são atualizadas.

## 10. Referências

1. Hara, A. et al. (2004). [Cloning and functional analysis of alkB genes in Alcanivorax borkumensis SK2](https://doi.org/10.1046/j.1462-2920.2003.00550.x). *Environmental Microbiology*.
2. Schneiker, S. et al. (2006). [Genome sequence of the ubiquitous hydrocarbon-degrading marine bacterium Alcanivorax borkumensis](https://doi.org/10.1038/nbt1232). *Nature Biotechnology*.
3. Van Beilen, J. B. et al. (2004). [Characterization of two alkane hydroxylase genes from the marine hydrocarbonoclastic bacterium Alcanivorax borkumensis](https://doi.org/10.1111/j.1462-2920.2004.00567.x). *Environmental Microbiology*.
4. UniProtKB/Swiss-Prot. [Q0VKZ3 · ALKB1_ALCBS](https://www.uniprot.org/uniprotkb/Q0VKZ3/entry). Registo analisado na versão 99, sequência na versão 1.

## 11. Créditos

- **Júlia Pais** — análise do gene *alkB1*, execução e teste dos seis módulos com os dados de SK2, revisão de erros, adaptações de compatibilidade e organização dos resultados.
- **Matilde Gens** — desenvolvimento inicial de `genome.py`, `msa_phylo.py` e `variants_analysis.py`.
- **Mariana Belo** — desenvolvimento inicial de `blast.py`, `protein_analysis.py` e `structure_analysis.py`.
- **ChatGPT (OpenAI)** — apoio na identificação de erros e proposta de correções, geração e organização do notebook a partir dos módulos do grupo, conferência dos resultados e redação dos dois documentos Markdown.
