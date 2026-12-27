import os
import re
import time
from Bio import Entrez, AlignIO
from blast import get_top_hits


def mostrar_resultados(registo_blast):
    """Resumo estatístico dos melhores hits: accession, E-value, identidade, cobertura."""
    if isinstance(registo_blast, dict):
        registo_blast = list(registo_blast.values())[0] if registo_blast else None
    if not registo_blast:
        print("Objeto vazio ou inválido.")
        return

    meus_hits = get_top_hits(registo_blast, top_n=5)
    tamanho_query = registo_blast.query_length
    nome_query = getattr(registo_blast, "query", "Query Desconhecida")

    print(f"--- ANÁLISE PARA: {nome_query} ---")
    for hit in meus_hits:
        hsp = hit["hsps"][0]
        ident_pc = (hsp["identities"] / hsp["align_length"]) * 100 if hsp["align_length"] else 0
        cobertura_pc = (
            100 * (abs(hsp["query_end"] - hsp["query_start"]) + 1) / tamanho_query
            if tamanho_query else 0
        )
        cobertura_pc = min(cobertura_pc, 100.0)

        print(f"HIT: {hit['accession']}")
        print(f"Descrição: {hit.get('definition', 'Sem descrição')[:80]}")
        print(f"  > E-value:    {hsp['e_value']:.2e}")
        print(f"  > Identidade: {ident_pc:.2f}%")
        print(f"  > Cobertura:  {cobertura_pc:.2f}%")
        print("-" * 40)


def guardar_para_mega(resultado_blast, email, database,
                      nome_do_ficheiro, quantidade, ficheiro_original):
    """
    Extrai variantes naturais (hits do BLAST) e guarda em FASTA para alinhamento.
    A query original é adicionada em primeiro lugar (referência).
    """
    if os.path.exists(nome_do_ficheiro):
        print(f"Ficheiro {nome_do_ficheiro} já existe localmente.")
        return

    Entrez.email = email
    Entrez.tool = "BioinformaticsLab2026_Group3"

    if isinstance(resultado_blast, dict):
        resultado_blast = list(resultado_blast.values())[0] if resultado_blast else None
    if not resultado_blast:
        return

    lista_ids_proteinas = []
    vistos = set()
    conta = 0
    # Uso esta variável para saber se algum download falhou.
    conta_erros = False

    with open(nome_do_ficheiro, "w", encoding="utf-8") as saida:
        # Query primeiro (referência)
        try:
            with open(ficheiro_original, "r", encoding="utf-8") as f:
                conteudo = f.read().strip()
            if conteudo:
                saida.write(conteudo + "\n")
            print("Query original adicionada.")
        except Exception as e:
            print(f"Erro ao ler ficheiro original: {e}")
            # Paro aqui porque, sem a query, a primeira variante passava a ser a
            # minha referência e as mutações saíam erradas.
            saida.close()
            os.remove(nome_do_ficheiro)  # sem a query não há referência
            raise

        for aln in resultado_blast.alignments:
            if conta >= quantidade:
                break
            if aln.accession in vistos:
                continue

            hsp = aln.hsps[0]
            if hsp.identities == hsp.align_length and hsp.align_length == resultado_blast.query_length:
                print(f"-> Ignorado {aln.accession} (100% igual à query)")
                continue

            vistos.add(aln.accession)

            if database == "nucleotide":
                start, end = hsp.sbjct_start, hsp.sbjct_end
                s_start, s_end, strand = (
                    (start, end, 1) if start < end else (end, start, 2)
                )
                try:
                    h = Entrez.efetch(
                        db="nucleotide", id=aln.accession, rettype="fasta",
                        retmode="text", seq_start=s_start, seq_stop=s_end, strand=strand
                    )
                    saida.write(h.read().strip() + "\n")
                    h.close()
                    time.sleep(0.34)
                    conta += 1
                except Exception as e:
                    print(f"Erro em {aln.accession}: {e}")
                    # Marco o download como incompleto.
                    conta_erros = True
            else:
                lista_ids_proteinas.append(aln.accession)
                conta += 1

        if database == "protein" and lista_ids_proteinas:
            try:
                h = Entrez.efetch(
                    db="protein", id=lista_ids_proteinas,
                    rettype="fasta", retmode="text"
                )
                saida.write(h.read().strip() + "\n")
                h.close()
                print("Proteínas guardadas.")
            except Exception as e:
                print(f"Erro ao baixar proteínas: {e}")
                # Marco o download como incompleto.
                conta_erros = True

    # Não deixa um ficheiro incompleto a servir de cache na próxima execução
    # Apago o ficheiro incompleto, porque na execução seguinte o script
    # achava que já estava feito e não voltava a descarregar.
    if conta_erros:
        os.remove(nome_do_ficheiro)
        print("Download incompleto: ficheiro removido. Volta a correr.")


def identificar_mutacoes(ficheiro_alinhado):
    """
    Compara a primeira sequência (referência/query) com as restantes e devolve
    {id_variante: [lista de mutações]} com tipo (sub/ins/del).
    """
    if not os.path.exists(ficheiro_alinhado):
        print(f"Ficheiro não encontrado: {ficheiro_alinhado}")
        return {}

    alinhamento = AlignIO.read(ficheiro_alinhado, "fasta")
    if len(alinhamento) < 2:
        print("Precisas de pelo menos 2 sequências.")
        return {}

    ref_seq = str(alinhamento[0].seq)
    mutacoes_por_variante = {}
    print(f"\n=== MUTAÇÕES EM RELAÇÃO A: {alinhamento[0].id} ===")

    for record in alinhamento[1:]:
        var_seq = str(record.seq)
        mutacoes = []
        pos_real = 0
        for res_ref, res_var in zip(ref_seq, var_seq):
            if res_ref != "-":
                pos_real += 1
            if res_ref == res_var:
                continue
            if res_ref == "-":
                tipo, pos_label = "ins", f"{pos_real}_ins"
            elif res_var == "-":
                tipo, pos_label = "del", str(pos_real)
            else:
                tipo, pos_label = "sub", str(pos_real)
            mutacoes.append(f"pos {pos_label}: {res_ref}->{res_var} ({tipo})")

        mutacoes_por_variante[record.id] = mutacoes
        print(f"\n{record.id} ({len(mutacoes)} dif.)")
        if mutacoes:
            print("  " + ", ".join(mutacoes[:15]) + (" ..." if len(mutacoes) > 15 else ""))

    return mutacoes_por_variante


def anotar_variantes_engineered(lista_mutacoes, referencia_fasta):
    """
    Anota variantes engineered da literatura (formato 1-letter, ex.: 'A123V').
    Valida o resíduo na referência e devolve lista de dicionários.
    """
    seq = ""
    with open(referencia_fasta, "r", encoding="utf-8") as f:
        for linha in f:
            linha = linha.strip()
            if linha and not linha.startswith(">"):
                seq += linha

    if not seq:
        print("Sequência de referência vazia.")
        return []

    print(f"\n=== VARIANTES ENGINEERED (referência: {referencia_fasta}) ===")
    anotacoes = []
    for mut in lista_mutacoes:
        m = re.match(r"^([A-Z])(\d+)([A-Z])$", mut.upper())
        if not m:
            print(f"  {mut}: formato inválido (esperado ex.: A123V)")
            continue
        wt, pos, mt = m.group(1), int(m.group(2)), m.group(3)
        res_real = seq[pos - 1] if 0 < pos <= len(seq) else "?"
        ok = "OK" if res_real == wt else f"AVISO: ref tem {res_real}"
        anotacoes.append({"mutacao": mut, "pos": pos, "wt": wt, "mt": mt,
                          "ref_real": res_real, "ok": ok})
        print(f"  {mut}: pos {pos} ref={res_real} ({ok}) → mutante {mt}")

    return anotacoes


if __name__ == "__main__":
    from blast import run_blast

    email = "...@email.com"
    fasta_query = "..._protein.fasta"
    fasta_variantes = "variantes_para_mega.fasta"
    fasta_alinhado = "variantes_alinhadas.fasta"

    # 1. BLASTp
    resultados = run_blast(fasta_query, "blastp", "nr")

    # 2. Resumo dos hits (identidade, cobertura, E-value)
    mostrar_resultados(resultados)

    # 3. Variantes naturais (para alinhar no MEGA/MAFFT)
    guardar_para_mega(
        resultado_blast=resultados,
        email=email,
        database="protein",
        nome_do_ficheiro=fasta_variantes,
        quantidade=10,
        ficheiro_original=fasta_query,
    )
