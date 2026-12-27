from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
from Bio.Blast import NCBIWWW, NCBIXML
from io import StringIO
import os
import re
# Acrescentei este import, porque uso hashlib mais abaixo e dava NameError.
import hashlib

def run_blast(input_data, program, database, hitlist_size=500, e_value=10.0, low_complexity_filter=False, save_xml=True, entrez_query=None):
    """
    Corre um BLAST remoto através do NCBIWWW.qblast.

    Parâmetros:
    - input_data: sequência (str), objeto SeqRecord ou caminho para ficheiro FASTA
    - program: tipo de programa ('blastn', 'blastp', etc.)
    - database: base de dados alvo ('nt', 'nr', etc.)
    - hitlist_size: limite máximo de alinhamentos a devolver (por defeito 500)
    - e_value: valor de corte para o E-value (por defeito 10.0)
    - low_complexity_filter: ativa/desativa filtro de baixa complexidade (por defeito False)
    - save_xml: guarda o ficheiro XML no disco se True
    - entrez_query: filtro opcional para a pesquisa no NCBI (por defeito None)

    Retorna:
    - dict: dicionário com chaves "seq_1", "seq_2", ... e os respetivos objetos Blast record do Biopython.
    """
    # Valida e carrega as sequências consoante o tipo de entrada
    if isinstance(input_data, str) and os.path.isfile(input_data):
        # O with fecha o FASTA assim que termina a leitura.
        with open(input_data, "r", encoding="utf-8") as f:
            seq_records = list(SeqIO.parse(f, "fasta"))
    elif isinstance(input_data, str):
        # Um nome de ficheiro errado era enviado ao BLAST como se fosse uma sequência.
        if input_data.lower().endswith((".fasta", ".fa", ".faa", ".fna", ".fas", ".ffn")):
            raise FileNotFoundError(f"Ficheiro FASTA não encontrado: {input_data}")
        seq_records = [SeqRecord(Seq(input_data), id="input_sequence")]
    elif isinstance(input_data, SeqRecord):
        seq_records = [input_data]
    else:
        raise TypeError("input_data inválido")

    # Voltei a indentar este bloco e o ciclo "for" para dentro da função,
    # porque a indentação errada impedia o Python de importar o ficheiro.
    # Um FASTA vazio não tem nenhuma sequência para pesquisar.
    if not seq_records:
        raise ValueError("O ficheiro FASTA está vazio.")

    resultados = {}

    for i, seq in enumerate(seq_records, start=1):
        seq_str = str(seq.seq)
        if not seq_str.strip():
            raise ValueError(f"O registo {seq.id} não tem sequência.")

        # Define o nome do ficheiro XML (usa o GeneID se existir, senão usa o ID da sequência)
        match = re.search(r'\[GeneID=(\d+)\]', seq.description)
        if match:
            safe_id = match.group(1)
        else:
            safe_id = re.sub(r'[^A-Za-z0-9_\-]', '_', seq.id)
        # Com o mesmo ID, o programa podia ler o XML anterior sem dar erro.
        # A chave distingue pesquisas com sequências ou parâmetros diferentes.
        pesquisa = str([seq_str, database, hitlist_size, float(e_value), low_complexity_filter, entrez_query])
        chave = hashlib.sha256(pesquisa.encode()).hexdigest()[:12]
        xml_name = f"blast_result_{safe_id}_{program}_{chave}.xml"

        # Evita repetir a pesquisa ao NCBI se o ficheiro já estiver guardado localmente
        em_cache = os.path.isfile(xml_name) and os.path.getsize(xml_name) > 0
        if em_cache:
            print(f"A carregar {xml_name} (em cache)")
            with open(xml_name, "r", encoding="utf-8") as f:
                xml_text = f.read()
        else:
            print(f"A correr {program} -> {xml_name}")
            # Submete a query ao serviço qblast do NCBI
            handle = NCBIWWW.qblast(
                program=program,
                database=database,
                sequence=seq_str,
                hitlist_size=hitlist_size,
                expect=e_value,
                entrez_query=entrez_query,
                filter='L' if low_complexity_filter else 'F',  # 'F' remove o filtro
                format_type='XML'
            )
            xml_text = handle.read()
            handle.close()

        # Lê o XML antes de o guardar, para não gravar uma resposta inválida do NCBI.
        if not xml_text.startswith("<?xml"):
            raise ValueError(f"O resultado de {seq.id} não está em formato XML.")
        blast_record = NCBIXML.read(StringIO(xml_text))
        if save_xml and not em_cache:
            with open(xml_name, "w", encoding="utf-8") as f:
                f.write(xml_text)

        resultados[f"seq_{i}"] = blast_record

    return resultados


def get_top_hits(blast_record, top_n=10):
    """
    Extrai os dados principais dos primeiros N alinhamentos de um registo BLAST.

    Parâmetros:
    - blast_record: objeto BLAST devolvido pelo NCBIXML.read
    - top_n: quantidade de hits a extrair (por defeito 10)

    Retorna:
    - List[Dict]: lista de dicionários com a informação de cada hit e dos seus HSPs.
    """
    top_hits = []
    alignments = blast_record.alignments[:top_n]
    
    # Percorre os alinhamentos selecionados e recolhe os metadados
    for i, aln in enumerate(alignments, start=1):
        hit_data = {
            "hit_number": i,
            "accession": aln.accession,
            "definition": aln.hit_def,
            "hsps": []
        }
        # Recolhe as métricas estatísticas de cada HSP
        for hsp in aln.hsps:
            hsp_data = {
                "e_value": hsp.expect,
                "score": hsp.score,
                "bit_score": hsp.bits,
                "query_start": hsp.query_start,
                "query_end": hsp.query_end,
                "subject_start": hsp.sbjct_start,
                "subject_end": hsp.sbjct_end,
                "align_length": hsp.align_length,
                "identities": hsp.identities,
                "gaps": hsp.gaps
            }
            hit_data["hsps"].append(hsp_data)

        top_hits.append(hit_data)

    return top_hits

def mostrar_hits(blast_record, top_n=10, e_max=1e-5, cov_min=70, ident_min=30):
    hits = get_top_hits(blast_record, top_n=top_n)
    tamanho = blast_record.query_length
    validos = 0

    for h in hits:
        hsp = h["hsps"][0]
        ident = (hsp["identities"] / hsp["align_length"]) * 100
        cov = ((hsp["query_end"] - hsp["query_start"] + 1) / tamanho) * 100
        e_val = hsp["e_value"]

        if e_val <= e_max and cov >= cov_min and ident >= ident_min:
            validos += 1

        print(f"#{h['hit_number']} | {h['accession']} | E={e_val:.2e} | Ident={ident:.1f}% | Cov={cov:.1f}% | {h['definition'][:60]}")

    print("\nHomologia significativa?", "SIM" if validos > 0 else "NÃO", f"({validos} hits)")
    return validos
