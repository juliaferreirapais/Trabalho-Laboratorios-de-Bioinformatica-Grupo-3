# AlkB1 de *Alcanivorax borkumensis* SK2

**Júlia Pais · Grupo 3 · Laboratórios de Bioinformática**

Que evidência permite atribuir à proteína de ABO_2707 a primeira etapa da oxidação terminal de alcanos?

## Como reproduzir

1. Obter o repositório completo, incluindo os seis módulos Python do grupo. Abrir um ambiente Python com Jupyter e instalar as dependências desta pasta com `python -m pip install -r requirements.txt`. A regeneração dos alinhamentos requer o executável MAFFT no PATH (versão observada 7.526).
2. Abrir [alkB1_completo.ipynb](alkB1_completo.ipynb) com a pasta de trabalho em `alkB1/`. Executar as células por ordem. As consultas externas necessitam de acesso à rede e as consultas Entrez usam um contacto de e-mail. Conservar `AM286690.gb` e o XML BLASTP junto ao notebook para reutilização. O código de pesquisa encontra-se nos módulos do grupo.
3. Executar [interpretacao.ipynb](interpretacao.ipynb) para reproduzir a análise dos dados guardados sem consultas externas. Lê os FASTA, JSON e PDB em `resultados_alkB1/` quando aí existe o JSON Q0VKZ3, ou junto ao notebook. Gera [confiança por resíduo](confianca.csv) e [figura estrutural](AlkB1.png).

## Do gene à reação

No cromossoma AM286690.1, *alkB1* ocupa as posições 3 063 242–3 064 456 da cadeia positiva. Os 1215 nucleótidos incluem o codão de terminação. A tradução CAL18155.1 tem 404 resíduos e coincide com a entrada revista Q0VKZ3. O UniProt atribui à AlkB1 a hidroxilação preferencial de hidrocarbonetos C5–C12. A reação RHEA:19341 exemplifica a conversão de octano em octan-1-ol com oxigénio e rubredoxina reduzida (EC 1.14.15.3).

A vizinhança genómica inclui *alkS* na orientação oposta e, a jusante de *alkB1*, *alkG*, *alkH* e *alkJ*. As anotações sugerem uma ligação entre regulação, transporte de eletrões e oxidação dos produtos. A proximidade, por si só, não demonstra cotranscrição. A ordem química proposta é alcano → álcool → aldeído → ácido gordo. Distingue-se da ordem dos genes no cromossoma.

## Semelhança e evolução

O BLASTP contra nr (BLOSUM62, limiar de E-value 10⁻⁵, máximo de 10 resultados) devolveu dez alinhamentos que cobrem integralmente a proteína, com identidade de 87,16% a 100%. WP_011589978 coincide com a consulta. Essa correspondência não fornece uma segunda validação funcional independente.

O alinhamento MAFFT usado na árvore contém a consulta e os dez resultados. A árvore Neighbor-Joining baseada na identidade situa CAL18155.1 perto das sequências de *Alcanivorax*. Os homólogos de *Marinobacter* apresentam maior distância à consulta. A seleção dos melhores resultados favorece sequências próximas. Sem suporte por bootstrap, a árvore é exploratória e não estabelece a evolução das espécies.

Para comparar diferenças usaram-se dez sequências distintas. Das 425 colunas, 342 são invariáveis, 62 variam sem lacunas e 21 contêm lacunas. BAC98365.1 difere da referência em P34A, dentro do segmento transmembranar anotado 25–45. WP_035459793.1 difere em T400I, numa extremidade de baixa confiança. Nenhuma destas diferenças permite atribuir uma alteração da atividade sem ensaios funcionais.

## Propriedades e estrutura

A massa calculada é 46,47 kDa e o pI teórico é 6,44. O GRAVY global de −0,10 resume toda a sequência e pode ocultar segmentos hidrofóbicos locais. O UniProt anota seis segmentos transmembranares na membrana interna. As referências cruzadas incluem AlkB/XylM (IPR033885) e o domínio associado às dessaturases de ácidos gordos (IPR005804, PF00487). Estas identificações provêm do UniProt. O InterProScan local foi omitido, pelo que não se reportam limites ou E-values calculados por essa ferramenta.

![Traçado da cadeia A e confiança local](AlkB1.png)
