import os
from Bio import Entrez, AlignIO
from blast import get_top_hits


def mostrar_resultados(registo_blast):
    """
    Processa e exibe no ecrã um resumo estatístico dos melhores hits de um registo BLAST.

    Calcula a percentagem de identidade e de cobertura da query para cada hit,
    imprimindo o Accession, descrição, E-value e as métricas calculadas.
    """

    # Extrair o objeto se for passado um dicionário
    if isinstance(registo_blast, dict):
        if not registo_blast:
            print("Objeto vazio.")
            return
        registo_blast = list(registo_blast.values())[0]

    # Verifica se temos resultados válidos
    if not registo_blast:
        print("Objeto vazio ou inválido.")
        return

    meus_hits = get_top_hits(registo_blast, top_n=5)

    # Tamanho da query e nome seguro
    tamanho_total_query = registo_blast.query_letters
    nome_query = getattr(registo_blast, 'query', 'Query Desconhecida')

    print(f"--- ANÁLISE PARA: {nome_query} ---")

    for hit in meus_hits:
        hsp = hit['hsps'][0]

        len_alinhamento = hsp.get('aln_span', hsp.get('align_length'))
        num_identidades = hsp['identities']

        identidade_pc = (num_identidades / len_alinhamento) * 100

        if tamanho_total_query > 0:
            cobertura_pc = ((abs(hsp["query_end"] - hsp["query_start"]) + 1)/ tamanho_total_query) * 100
        else:
            cobertura_pc = 0

        if cobertura_pc > 100:
            cobertura_pc = 100.0

        print(f"HIT: {hit['accession']}")
        descricao = hit.get('description', hit.get('definition', 'Sem descrição'))
        print(f"Descrição: {descricao[:80]}...")
        print(f"  > E-value:    {hsp['e_value']:.2e}")
        print(f"  > Identidade: {identidade_pc:.2f}%")
        print(f"  > Cobertura:  {cobertura_pc:.2f}%")
        print("-" * 40)


def guardar_para_mega(resultado_blast, email, database, nome_do_ficheiro, quantidade, ficheiro_original):
    """
    Extrai variantes genéticas a partir dos resultados do BLAST e guarda num ficheiro FASTA
    para alinhamento posterior (ex.: no MEGA). Se o ficheiro de saída já estiver armazenado
    localmente, não repete os downloads ao NCBI.
    """
    if os.path.exists(nome_do_ficheiro):
        print(f"Ficheiro {nome_do_ficheiro} já existe localmente.")
        return

    Entrez.email = email
    lista_ids_proteinas = []

    if isinstance(resultado_blast, dict):
        if not resultado_blast:
            return
        resultado_blast = list(resultado_blast.values())[0]

    with open(nome_do_ficheiro, "w", encoding="utf-8") as ficheiro_saida:

        # Adiciona a sequência query original como referência
        try:
            with open(ficheiro_original, "r", encoding="utf-8") as f_orig:
                conteudo = f_orig.read().strip()
                if conteudo:
                    ficheiro_saida.write(conteudo + "\n\n")
            print("A query original foi adicionada com sucesso.")
        except Exception as e:
            print(f"Não consegui ler o ficheiro original: {e}")

        conta = 0
        for alinhamento in resultado_blast.alignments:
            if conta >= quantidade:
                break

            hsp = alinhamento.hsps[0]

            # Ignora apenas sequências 100% idênticas que cubram a query toda
            if hsp.identities == hsp.align_length and hsp.align_length == resultado_blast.query_letters:
                print(f"-> A ignorar {alinhamento.accession} (100% igual à query)")
                continue

            accession = alinhamento.accession

            if database == "nucleotide":
                start = hsp.sbjct_start
                end = hsp.sbjct_end

                if start < end:
                    s_start, s_end, strand_val = start, end, 1
                else:
                    s_start, s_end, strand_val = end, start, 2

                try:
                    handle = Entrez.efetch(
                        db="nucleotide",
                        id=accession,
                        rettype="fasta",
                        retmode="text",
                        seq_start=s_start,
                        seq_stop=s_end,
                        strand=strand_val
                    )
                    seq_dados = handle.read().strip()
                    ficheiro_saida.write(seq_dados + "\n\n")
                    handle.close()
                    conta += 1
                except Exception as e:
                    print(f"Erro ao baixar região de {accession}: {e}")

            else:
                lista_ids_proteinas.append(accession)
                conta += 1

        # Download em lote para proteínas
        if database == "protein" and lista_ids_proteinas:
            try:
                handle = Entrez.efetch(
                    db="protein",
                    id=lista_ids_proteinas,
                    rettype="fasta",
                    retmode="text"
                )
                dados_prot = handle.read().strip()
                ficheiro_saida.write(dados_prot + "\n\n")
                handle.close()
                print("As proteínas foram guardadas.")
            except Exception as e:
                print(f"Erro ao baixar proteínas: {e}")

        elif database == "nucleotide" and conta > 0:
            print("Regiões de genes guardadas.")

        elif conta == 0:
            print("Não foram encontradas variantes novas para guardar.")


def identificar_mutacoes(ficheiro_alinhado):
    """
    Lê um alinhamento múltiplo em formato FASTA (ex.: exportado do MEGA ou MAFFT)
    e compara a primeira sequência (referência/query) com cada variante.

    Devolve um dicionário {id_variante: [lista de mutações]}.
    """
    if not os.path.exists(ficheiro_alinhado):
        print(f"Ficheiro de alinhamento não encontrado: {ficheiro_alinhado}")
        return {}

    alinhamento = AlignIO.read(ficheiro_alinhado, "fasta")
    if len(alinhamento) < 2:
        print("O alinhamento precisa de pelo menos 2 sequências.")
        return {}

    referencia = alinhamento[0]
    ref_seq = str(referencia.seq)
    mutacoes_por_variante = {}

    print(f"\n=== MUTAÇÕES EM RELAÇÃO A: {referencia.id} ===")

    for record in alinhamento[1:]:
        var_seq = str(record.seq)
        mutacoes = []
        pos_real = 0  # Posição na sequência de referência (ignorando gaps na ref)

        for res_ref, res_var in zip(ref_seq, var_seq):
            if res_ref != "-":
                pos_real += 1
            if res_ref != res_var:
                pos_label = str(pos_real) if res_ref != "-" else f"{pos_real}_ins"
                mutacoes.append(f"pos {pos_label}: {res_ref} -> {res_var}")

        mutacoes_por_variante[record.id] = mutacoes
        print(f"\nVariante: {record.id} ({len(mutacoes)} diferenças)")
        if mutacoes:
            print("  " + ", ".join(mutacoes[:15]) + (" ..." if len(mutacoes) > 15 else ""))

    return mutacoes_por_variante


if __name__ == "__main__":
    # Exemplo de utilização (ajusta os nomes dos ficheiros e o email)
    from blast import run_blast

    email = "...@email.com"
    fasta_query = "..._protein.fasta"
    fasta_variantes = "variantes_para_mega.fasta"
    fasta_alinhado = "variantes_alinhadas.fasta"

    # 1. Carrega ou corre o BLASTp
    resultados = run_blast(fasta_query, "blastp", "nr")

    # 2. Mostra o resumo estatístico dos melhores hits
    mostrar_resultados(resultados)

    # 3. Guarda as variantes naturais para alinhar no MEGA ou MAFFT
    guardar_para_mega(
        resultado_blast=resultados,
        email=email,
        database="protein",
        nome_do_ficheiro=fasta_variantes,
        quantidade=10,
        ficheiro_original=fasta_query
    )

    # 4. Depois de alinhar o ficheiro FASTA, identifica as mutações exatas
    for record in alinhamento[1:]:
    var_seq = str(record.seq)
    mutacoes = []
    pos_real = 0
    """
    Compara os resíduos das sequências e atualiza a posição
    na referência, ignorando os gaps
    """
    for res_ref, res_var in zip(ref_seq, var_seq):
        if res_ref != "-":
            pos_real += 1

        # Identifica e classifica as diferenças encontradas
        if res_ref != res_var:
            pos_label = str(pos_real) if res_ref != "-" else f"{pos_real}_ins"

            if res_ref == "-":
                tipo = "Inserção"
            elif res_var == "-":
                tipo = "Deleção"
            else:
                tipo = "Substituição"

            mutacoes.append(f"pos {pos_label}: {res_ref} -> {res_var} ({tipo})")

    # Guarda as diferenças e apresenta as primeiras 15 de cada sequência
    mutacoes_por_variante[record.id] = mutacoes
    print(f"\nVariante: {record.id} ({len(mutacoes)} diferenças)")

    if mutacoes:
        print("  " + ", ".join(mutacoes[:15]) + (" ..." if len(mutacoes) > 15 else ""))

return mutacoes_por_variante
