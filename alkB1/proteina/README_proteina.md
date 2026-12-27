## A proteína AlkB1 de Alcanivorax borkumensis SK2
#Júlia Pais · Grupo 3 · [Voltar à análise do gene](README.md)

A AlkB1 é uma enzima da membrana interna da bactéria que transforma alcanos em álcoois. Por exemplo, ao adicionar um grupo hidroxilo (–OH) a uma das extremidades do octano, forma octan-1-ol.
# Como identificar a função da proteína?
Os 404 aminoácidos da proteína analisada coincidem com os da entrada Q0VKZ3 do UniProt, revista por especialistas.

O [InterProScan](interpro_alkB1.tsv) identificou uma região também presente em dessaturases de ácidos gordos. Esta região é comum a várias enzimas. Os resultados das bases de dados CDD e PANTHER foram mais específicos. Ambos situam a AlkB1 na família das mono-oxigenases de alcanos e xileno, o que apoia a função descrita no UniProt.
Que proteínas são mais semelhantes à AlkB1?
Na [árvore](phylo_alkB1.png), a nossa sequência aparece como query. Os quatro resultados mais próximos do [BLASTP](blast_result_CAL18155_1_blastp_2295c2b4036b.xml) pertencem ao género Alcanivorax. A sequência prot1 é idêntica à nossa e as sequências prot2, prot3 e prot4 diferem em apenas um aminoácido cada. Isto explica por que razão os ramos que as separam são tão curtos.

Mesmo nas proteínas mais distantes, o alinhamento mostra que as oito histidinas associadas à ligação ao ferro se mantêm nas 11 sequências. Como o ferro participa na oxidação dos alcanos, a conservação destes aminoácidos sugere que ajudam a manter a atividade da enzima.
Até onde podemos confiar na estrutura prevista?
O Phobius prevê seis segmentos que atravessam a membrana e o TMHMM prevê sete. Ambos apoiam a localização da AlkB1 na membrana. A principal dúvida é se a região entre os aminoácidos 338 e 360 também a atravessa.

O [modelo AlphaFold](estrutura_alkB1.pdb) apresenta uma confiança média elevada, com pLDDT de 93,34. Ainda assim, a [confiança varia ao longo da proteína](confianca_alkB1.tsv). Na posição 400, onde a sequência prot2 apresenta uma [diferença](variantes_alkB1.tsv), o valor desce para 32,50. Conseguimos identificar a troca de aminoácido, mas a estrutura nessa posição é demasiado incerta para explicar o seu efeito na atividade da enzima.
