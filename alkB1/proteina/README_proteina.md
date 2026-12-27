# AlkB1 · Topologia da membrana e ligação ao ferro

**Júlia Pais · Grupo 3** · [Voltar à análise do gene *alkB1*](README.md)

Este complemento aprofunda duas questões da secção 7 do relatório. Todas as posições seguem a numeração da [proteína CAL18155.1](ABO_2707_translated.fasta), a partir do primeiro aminoácido.

## Onde coincidem as previsões de segmentos transmembranares?

A comparação entre a [anotação do UniProt](Q0VKZ3_uniprot.json) e as [previsões do InterProScan](interpro_alkB1.tsv) permite distinguir pequenas diferenças nos limites das hélices de uma divergência sobre o número de segmentos.

| Segmento | UniProt | Phobius | TMHMM | Intervalo comum aos três |
|---|---:|---:|---:|---:|
| 1 | 25–45 | 26–45 | 25–44 | 26–44 |
| 2 | 47–67 | 51–71 | 49–71 | 51–67 |
| 3 | 94–114 | 91–113 | 91–113 | 94–113 |
| 4 | 119–139 | 119–140 | 120–139 | 120–139 |
| 5 | 151–171 | 152–171 | 154–171 | 154–171 |
| 6 | 241–261 | 237–259 | 241–263 | 241–259 |
| 7 | — | — | 338–360 | — |

A posição 34, onde se observa a diferença P34A em `prot3`, fica dentro do intervalo 26–44 em todas as previsões. Assim, a sua localização na primeira hélice mantém-se mesmo quando variam os limites atribuídos à região.

**O segmento 338–360 atravessa a membrana?** Só o TMHMM prevê essa passagem. Os 23 resíduos têm [pLDDT médio de 98,02](confianca_alkB1.tsv). O valor indica elevada confiança na estrutura local prevista pelo AlphaFold. Para determinar se esse segmento atravessa a membrana seria ainda necessário conhecer a sua orientação em relação à bicamada.

## Onde ficam as histidinas associadas ao ferro?

As oito histidinas anotadas por semelhança no [UniProt Q0VKZ3](https://www.uniprot.org/uniprotkb/Q0VKZ3/entry) distribuem-se por três regiões da sequência. Todas ficam fora dos segmentos transmembranares previstos pelos três métodos.

| Região da sequência | Posições associadas ao ferro 1 | Posições associadas ao ferro 2 |
|---|---|---|
| Entre os segmentos 4 e 5 | H143 e H147 | — |
| Entre os segmentos 5 e 6 | H173 e H177 | H178 |
| Após o segmento 6, antes da região 338–360 | — | H317, H320 e H321 |

A região 173–178 é particularmente informativa. H177 e H178 são consecutivas na sequência, mas o UniProt associa cada uma a um ião diferente. Esta atribuição resulta da comparação com uma proteína homóloga. O [modelo de AlkB1](estrutura_alkB1.pdb) não inclui os iões, pelo que não permite observar diretamente esses contactos.
