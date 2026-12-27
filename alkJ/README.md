# Análise do gene alkJ (ABO_2710 / CAL18158.1 / UniProt Q0VKZ0)

Gene `alkJ` de *Alcanivorax borkumensis* SK2, que codifica uma **álcool desidrogenase dependente de FAD** (família GMC oxidorredutase, 535 aa), integrada na via de degradação de alcanos.

## Ficheiros nesta pasta
- `ABO_2710_gene.fasta`: sequência nucleotídica do gene `alkJ` (1608 nt).
- `ABO_2710_protein.fasta`: sequência proteica de `alkJ` (`CAL18158.1`, 535 aa).
- `hits_prot.fasta`: query + 10 melhores homólogos obtidos por BLASTp.
- `hits_prot_aligned.fasta`: alinhamento múltiplo (MAFFT) usado na filogenia.
- `phylo_ABO_2710.png` (ou `figura_arvore.png`): árvore filogenética (Neighbor-Joining, Biopython).
- `struct_Q0VKZ0.png` (ou `figura_estrutura.png`): estrutura AlphaFold (`Q0VKZ0`) com resíduos de ligação ao FAD/domínios anotados.
- `blast_result_CAL18158_1_blastp_c02d7b45ce1d.xml`: resultado BLASTp em cache.
- `protein_results/`: JSONs da pesquisa UniProt, ficha completa `q0vkz0_uniprot.json`, modelo AlphaFold `AF-Q0VKZ0-F1-model_v6.pdb`, e eventuais resultados de SignalP/TMHMM/InterProScan.

## Principais resultados
- **Proteína**: `CAL18158.1` / `WP_011589981.1` / UniProt `Q0VKZ0` — 535 aa, 58 297.84 Da, pI 8.76, índice de instabilidade 32.9.
- **Família/domínios**: GMC oxidorredutase — InterPro `IPR036188`, `IPR012132`, `IPR000172`, `IPR007867`; Pfam `PF05199`, `PF00732`; cofator **FAD** (`ChEBI:57692`).
- **Sítios de ligação**: resíduos 89–92 e 219; domínios N-terminal 79–102 e 256–270.
- **GO**: `GO:0016020`, `GO:0008812` (álcool desidrogenase), `GO:0050660` (ligação a FAD).
- **Localização**: sem péptido sinal nem hélices transmembranares (Signal: [], TM: []); citoplasmática/periférica à membrana.
- **Estrutura**: AlphaFoldDB `Q0VKZ0`, pLDDT médio **95.17**.
- **BLAST**: E-value 0.00e+00, 99–100% identidade, 100% cobertura com *Alcanivorax* e GMC oxidorredutases homólogas.
- **Filogenia**: `Query_CAL18158_1` agrupa com *Alcanivorax*; *Marinobacter* forma clado separado.
- **Variantes naturais**: 0–4 substituições dentro de *Alcanivorax*; ~58–60 substituições nos homólogos de *Marinobacter*, fora dos sítios de ligação ao FAD.
