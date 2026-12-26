# **Laboratórios de Bioinformática – Grupo 3**

Este repositório contém o código, dados e resultados desenvolvidos no âmbito do trabalho do **Grupo 3** da unidade curricular **Laboratórios de Bioinformática**, constituído por **Mariana Belo**, **Matilde Gens**, **Julia Pais** e **André Gomes**.

O mesmo tem como objetivo a análise de quatro genes de *Alcanivorax borkumensis* SK2, nomeadamente **`alkB1`**, **`alkJ`**, **`alkH`** e **`alkK`**. *A. borkumensis* SK2 é uma bactéria marinha **Gram-negativa**, aeróbia e halófila, especializada na **degradação de alcanos** e frequentemente dominante em comunidades microbianas após derrames de petróleo.

*A. borkumensis* SK2 encontra-se amplamente distribuída em ambientes marinhos, normalmente em baixa abundância em águas não poluídas. No entanto, na presença de hidrocarbonetos (e sobretudo quando há disponibilidade de azoto e fósforo), prolifera rapidamente e contribui para a atenuação natural da poluição. A capacidade de utilizar alcanos através de vias enzimáticas especializadas, como a via terminal de oxidação representada pelos genes em estudo, torna este organismo particularmente relevante na **biorremediação marinha** e no desenvolvimento de aplicações biotecnológicas sustentáveis.

## Estrutura do Repositório

### Pasta Alcanivorax-borkumensis-SK2

Contém os *scripts* principais desenvolvidos em Python, ficheiros de reprodutibilidade, dados em *cache* e referências do genoma:

- `scripts/`
  - `genome.py` – download do genoma no NCBI e extração dos genes e respetivas CDS
  - `blast.py` – execução de BLAST 
  - `msa_phylo.py` – alinhamento múltiplo e reconstrução filogenética **individual** de cada gene com os respetivos homólogos (sem alinhar os 4 genes entre si)
  - `protein_analysis.py` - cálculo das propriedades das proteínas, pesquisa no UniProt e leitura de resultados do InterProScan
  - `structure_analysis.py` - obtenção das estruturas do PBD/AlphaFold, leitura da confiança (pLDDT) e cálculo da distância entre resíduos
  - `variants_analysis.py` - identificação e classificação de variantes
- `requirements.txt` (ou `environment.yml`) – lista de dependências para reproduzir o ambiente limpo
- `cache/` – resultados guardados de execuções remotas (ex. XML/TSV de BLAST e registos descarregados)
- `GCF_000009365.1.gb` (ou registo GenBank da montagem de referência de *A. borkumensis* SK2) – ficheiro de referência do genoma
- **Resultados de domínios, estrutura e regulação** – saídas do InterProScan, fichas/modelos estruturais (PDB/AlphaFold) e anotação de reguladores/regiões promotoras bacterianas

### Pastas dos Genes (`Gene_alkB1`, `Gene_alkJ`, `Gene_alkH`, `Gene_alkK`)

- `XXX.fasta` – sequência nucleotídica do gene
- `XXX_translated.fasta` – sequência proteica associada
- `blast_result_XXX_blastp.xml` (e/ou `.tsv`) – resultados BLASTP em *cache* (com registo dos filtros/exclusões aplicadas)
- `hits_aligned_XXX.fasta` – homólogos alinhados para o gene em causa
- `phylo_XXX.png` (ou `.jpeg`) – árvore filogenética do gene com os seus homólogos
- `interpro_XXX.*` / `cdd_XXX.png` – domínios conservados, posições e sítios catalíticos/funcionais
- `estrutura_XXX.*` – estrutura/modelo (PDB ou AlphaFold com confiança) e anotações de variantes (naturais e engenheiradas)

## Análise dos Resultados

A análise e interpretação detalhada dos resultados obtidos neste trabalho — incluindo a síntese da rede da turma após as apresentações e os créditos — encontra-se disponível no portfólio do grupo: **https://padlet.com/marianacbelo/grupo-3-trabalho-de-laboratorios-de-bioinformatica-s026qwtqjcfka3gxngrn**
