from Bio.Blast import NCBIXML
from Bio import Entrez, SeqIO, AlignIO, Phylo
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
import subprocess
import os
import matplotlib.pyplot as plt
import re


def msa_from_blastp_xml(
    xml_file: str,
    query_fasta: str,
    output_fasta: str = "hits_prot.fasta",
    n_hits: int = 10,
    email: str = "teu_email@email.com",
):
    """
    Lê um ficheiro XML de resultados BLASTp, seleciona os primeiros n_hits e descarrega
    as respetivas sequências proteicas completas a partir da base de dados 'protein' do NCBI.
    Junta essas sequências à proteína query num único ficheiro FASTA, pronto para o alinhamento
    múltiplo e a análise filogenética.
    """

    Entrez.email = email

    records = []
    id_to_organism = {}

    print("Proteínas incluídas:")

    with open(xml_file) as f:
        blast_record = NCBIXML.read(f)

    # Tenta extrair o número/ID da query a partir do nome do ficheiro XML
    # Mudei o padrão, porque o antigo (\d+) só aceitava números
    # e não funcionava com o meu "CAL18155_1".
    match = re.search(r"blast_result_(.+?)_blastp", xml_file)
    query_number = match.group(1) if match else "unknown"

    query = SeqIO.read(query_fasta, "fasta")

    query_id = "query"
    query.id = query_id
    query.name = query_id
    query.description = f"Query_{query_number}"

    records.append(query)
    id_to_organism[query_id] = query.description
    print(f" - {query.description}")

    if not blast_record.alignments:
        # Passei a lançar um erro claro, porque com "return None" eu só recebia
        # depois um TypeError difícil de perceber.
        raise ValueError("O XML não contém alinhamentos BLASTp.")

    # Vai buscar a sequência completa de cada hit ao NCBI
    for aln in blast_record.alignments[:n_hits]:

        organism = aln.hit_def
        organism = organism.split(">")[0].strip()

        handle = Entrez.efetch(
            db="protein",
            id=aln.accession,
            rettype="fasta",
            retmode="text"
        )

        rec = SeqIO.read(handle, "fasta")
        handle.close()

        safe_id = f"prot{len(records)}"
        rec.id = safe_id
        rec.name = safe_id
        rec.description = organism

        records.append(rec)
        id_to_organism[safe_id] = organism

        print(f" - {organism}")

    SeqIO.write(records, output_fasta, "fasta")
    print(f"\nFASTA criado: {output_fasta}")
    print(f"Total de proteínas: {len(records)}")

    return output_fasta, id_to_organism


def run_mafft(
    input_fasta: str,
    mafft_path: str,
    output_fasta: str = "hits_prot_aligned.fasta"
):
    """
    Executa o alinhamento múltiplo de sequências proteicas usando o MAFFT no modo --auto
    e guarda o resultado em FASTA. Se o ficheiro já existir em cache, não repete o alinhamento.
    """

    # Verifico o tamanho e a data, porque se o MAFFT falhasse ficava um
    # ficheiro vazio que eu acabava por reutilizar.
    if (os.path.exists(output_fasta) and os.path.getsize(output_fasta) > 0
            and os.path.getmtime(output_fasta) >= os.path.getmtime(input_fasta)):
        print(f"\nA carregar MSA em cache: {output_fasta}")
        return output_fasta

    print("\nA correr MAFFT...")

    # Escrevo primeiro num ficheiro temporário, para uma falha não me deixar
    # uma cache inválida. Também deixei de esconder o stderr, para ver os erros do MAFFT.
    temporario = output_fasta + ".tmp"
    with open(temporario, "w") as out:
        subprocess.run(
            [mafft_path, "--auto", input_fasta],
            stdout=out,
            check=True
        )
    # Só dou o nome final ao ficheiro depois de o MAFFT terminar sem erros.
    os.replace(temporario, output_fasta)

    print(f"MSA concluído: {output_fasta}")
    return output_fasta


def phylo_tree_prot(aligned_fasta: str, id_to_organism: dict):
    """
    Constrói e apresenta graficamente uma árvore filogenética a partir do alinhamento múltiplo.
    Calcula a matriz de distâncias com base na identidade entre aminoácidos.
    """

    alignment = AlignIO.read(aligned_fasta, "fasta")

    calculator = DistanceCalculator("identity")
    dm = calculator.get_distance(alignment)

    constructor = DistanceTreeConstructor()
    tree = constructor.nj(dm)

    # Remove os nomes automáticos dos nós internos para limpar o gráfico
    for clade in tree.get_nonterminals():
        clade.name = None

    fig, ax = plt.subplots(figsize=(20, 10))
    plt.rcParams.update({"font.size": 14})

    Phylo.draw(
        tree,
        axes=ax,
        label_func=lambda clade: id_to_organism.get(clade.name)
        if clade.is_terminal()
        else None,
        do_show=False
    )

    # Dá espaço extra à direita para as legendas dos organismos não ficarem cortadas
    x_left, x_right = ax.get_xlim()
    ax.set_xlim(x_left, x_right * 2.0)

    plt.subplots_adjust(left=0.05, right=0.72)

    plt.show()

    return tree


if __name__ == "__main__":

    xml_file = "...blastp.xml"
    query_fasta = "..._protein.fasta"  # TEM de ser o FASTA da proteína, não do gene!
    email = "...@email.com"

    # Ajusta este caminho consoante o local onde o MAFFT está instalado no teu computador
    mafft_path = r"C:\Users\..."

    fasta_hits, id_to_organism = msa_from_blastp_xml(
        xml_file=xml_file,
        query_fasta=query_fasta,
        email=email,
        n_hits=10
    )

    aligned = run_mafft(fasta_hits, mafft_path)

    tree = phylo_tree_prot(aligned, id_to_organism)

