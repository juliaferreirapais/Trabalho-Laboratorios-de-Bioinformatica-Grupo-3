# Análise do gene alkK (ABO_RS14045 / WP_011590018.1 / UniProt Q0VKV2)

**André Gomes · Grupo 3 · Laboratórios de Bioinformática**

O gene `alkK` de *Alcanivorax borkumensis* SK2 (TaxID: 393595) codifica uma **ligase de ácidos gordos de cadeia média** (*medium-chain-fatty-acid CoA ligase*, EC `6.2.1.-`, 543 aa), integrada na via de degradação de alcanos. Esta enzima funciona como a ponte metabólica que ativa o ácido gordo formado nas etapas anteriores ao ligá-lo à coenzima A (CoA), permitindo a sua entrada na β-oxidação como fonte de carbono e energia.

## Ficheiros nesta pasta
- `ABO_RS14045.fasta`: sequência nucleotídica do gene `alkK` (1 632 nt, posições 3 110 974..3 112 605, cadeia `-1`).
- `ABO_RS14045_translated.fasta`: sequência proteica de `alkK` (`WP_011590018.1`, 543 aa, tabela de tradução 11).
- `blast_result_WP_011590018_1_blastp_0f174c7264be.xml`: resultado `blastp` contra a base de dados `nr` em cache (50 hits).
- `hits_ABO_RS14045.fasta`: query + 10 melhores homólogos obtidos por `blastp`.
- `hits_aligned_ABO_RS14045.fasta`: alinhamento múltiplo das 11 proteínas (543 colunas, 0 gaps) usado na filogenia.
- `phylo_ABO_RS14045.png`: árvore filogenética construída com Biopython.
- `variantes_ABO_RS14045.fasta`: sequências das 10 variantes não idênticas selecionadas para análise de mutações.
- `variantes_aligned_ABO_RS14045.fasta`: alinhamento múltiplo das variantes face à sequência de referência.
- `protein_results/`: JSONs com propriedades físico-químicas (`alkK_propriedades.json`), metadados do genoma/CDS (`alkK_genome_cds.json`), pesquisa e análise UniProt (`uniprot_search_94b8d8595b11.json`, `Q0VKV2_uniprot.json`, `Q0VKV2_uniprot_analise.json`), resumo estrutural e resíduos de baixo pLDDT (`alkK_estrutura_resumo.json`, `alkK_plddt_baixo.json`), modelo AlphaFold (`AF-Q0VKV2-F1-model_v6.pdb`) e resumo das variantes (`alkK_mutacoes_variantes.json`).

## Principais resultados
- **Proteína**: `WP_011590018.1` (equivalente a `ABO_2748` / `CAL18196.1` no GenBank `AM286690.1`) / UniProt `Q0VKV2` (TrEMBL) — **543 aa**, **59 836,74 Da**, **pI 5,21**, índice de instabilidade **32,56** (estável), **GRAVY -0,108** (ligeiramente hidrofílica) e aromaticidade **0,072**.
- **Família e domínios**: enzima dependente de ATP que liga AMP — InterPro `IPR045851`, `IPR025110`, `IPR000873`, `IPR042099`, `IPR050237`; Pfam **`PF00501`** (aa 30–404, *AMP-dependent synthetase/ligase*) e **`PF13193`** (aa 455–532, *AMP-binding enzyme C-terminal*).
- **GO**: `GO:0016878` (*acid-thiol ligase activity*).
- **Estrutura (AlphaFoldDB)**: `AF-Q0VKV2-F1-model_v6.pdb` (1 cadeia, 543 resíduos), **pLDDT médio 92,62** (76,1% ≥ 90; 21,7% entre 70–90). Apenas **12 resíduos** têm pLDDT < 70, concentrados no N-terminal (`M1–Q4`), no segmento `189–194` (`TGTTGL`) e no *linker* inter-domínio `447–448` (`GE`).
- **BLASTp**: **50/50 hits válidos**, todos com `E-value = 0.00e+00`, cobertura entre **97,24% e 100,00%** e identidade entre **78,74% e 100,00%**. O top 10 apresenta 100,00% de cobertura e 90,42%–100,00% de identidade.
- **Filogenia**: o alinhamento (543 colunas, 0 gaps) e a árvore separam o grupo altamente conservado (`Query_WP_011590018_1` + 3 *Alcanivorax* 99,63%–100% + *Thalassolituus sp.* 97,79%) de um ramo com 5 *Alcanivorax* mais divergentes (~90,42%–91,16%).
- **Variantes naturais**: nas 10 variantes não idênticas observaram-se **1 a 52 substituições** (0 inserções e 0 deleções) — com 1 a 2 alterações nas mais próximas (`WP_435786332.1`: **A170V**; `WP_035459718.1`: **G352D**; `WP_062810745.1`: **G352D, E491D**). O motivo **`185–198` (`TFYTTGTTGLPKGV`)** está **100% conservado** em todas as 11 sequências.

## Como identificámos o gene e qual a sua importância?
No genoma RefSeq `NC_008260.1`, `alkK` corresponde a `ABO_RS14045` (`3 110 974..3 112 605`, cadeia `-1`), tendo o primeiro hit do `blastp` coincidido a 100% ao longo dos 543 aminoácidos. A anotação RefSeq omite o nome `alkK`, `db_xref` e número EC na entrada do gene, mas esses metadados estão preservados no registo GenBank original (`AM286690.1`) e na UniProtKB (`Q0VKV2`).

Ao converter ácidos gordos de cadeia média em derivados acil-CoA, a AlkK garante a ligação entre a oxidação inicial dos alcanos (como a catalisada por AlkB1) e a β-oxidação. A elevada conservação da proteína, dos seus domínios catalíticos e do motivo `185–198` em *Alcanivorax* e géneros próximos confirma a importância deste passo para o metabolismo de hidrocarbonetos.