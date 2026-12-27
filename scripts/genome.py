import os
import time
from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def _match_gene_id(qualifiers, gene_id):
    """Verifica se o gene_id consta em db_xref, locus_tag ou old_locus_tag."""
    gene_id_str = str(gene_id).strip()
    db_xrefs = qualifiers.get("db_xref", [])
    locus_tags = qualifiers.get("locus_tag", [])
    old_locus_tags = qualifiers.get("old_locus_tag", [])

    # O mesmo número pode existir noutra base de dados. Comparar apenas
    # o fim da referência podia selecionar o gene errado.
    return (
        gene_id_str in locus_tags
        or gene_id_str in old_locus_tags
        or gene_id_str in db_xrefs
        or f"GeneID:{gene_id_str}" in db_xrefs
    )


def _load_genbank_records(gb_path):
    """Carrega um ou mais registos de um ficheiro GenBank sem rebentar em multi-record."""
    with open(gb_path, "r", encoding="utf-8") as handle:
        records = list(SeqIO.parse(handle, "genbank"))
    if not records:
        raise ValueError(f"Sem registos GenBank válidos em {gb_path}")
    return records


def _replicon_info(genome):
    """Devolve informação simples do replicão (ID, tipo de molécula e topologia)."""
    molecule_type = genome.annotations.get("molecule_type", [""])
    topology = genome.annotations.get("topology", [""])
    return {
        "replicon": genome.id,
        "molecule_type": molecule_type[0] if molecule_type else "",
        "topology": topology[0] if topology else "",
    }


def listar_registos(email, termo, db="nucleotide", retmax=20, api_key=None):
    """
    Lista registos disponíveis no NCBI para um termo de pesquisa (ex.: organismo,
    gene, 'complete genome'), devolvendo accession, título, comprimento e data de
    atualização. Serve para explorar variantes e escolher o registo mais completo
    e atualizado antes de o descarregar com buscar_genoma.
    """
    Entrez.email = email
    Entrez.tool = "BioinformaticsLab2026_Group3"
    if api_key:
        Entrez.api_key = api_key

    # O with fecha a resposta mesmo que ocorra um erro durante a leitura.
    with Entrez.esearch(db=db, term=termo, retmax=retmax) as handle:
        search = Entrez.read(handle)
    ids = search.get("IdList", [])
    if not ids:
        print(f"Sem resultados para: {termo}")
        return []

    with Entrez.esummary(db=db, id=",".join(ids)) as handle:
        summaries = Entrez.read(handle)

    registos = []
    for s in summaries:
        registos.append({
            "caption": s.get("Caption", ""),
            # Alguns resultados só trazem o identificador com a versão.
            "accession": s.get("Accession") or s.get("AccessionVersion", ""),
            "title": s.get("Title", ""),
            "length": s.get("Slen", ""),
            "update_date": s.get("UpdateDate", ""),
        })

    for r in registos:
        print(
            f"{r['accession']:<15} | {r['length']:>10} | "
            f"{r['update_date']:<12} | {r['title']}"
        )
    return registos


def buscar_genoma(email, cod_NCBI, api_key=None, output_dir=".", force_download=False):
    """
    Faz o download de um genoma no NCBI e guarda-o localmente em formato GenBank (.gb),
    reutilizando a cache local caso o ficheiro já exista.
    """
    os.makedirs(output_dir, exist_ok=True)
    gb_path = os.path.join(output_dir, f"{cod_NCBI}.gb")

    # O ficheiro podia existir e estar vazio. Confirmar que contém registos antes de o usar.
    if os.path.isfile(gb_path) and not force_download:
        try:
            _load_genbank_records(gb_path)
        except ValueError:
            print(f"Não foi possível ler os registos de {gb_path}. A repetir o download.")
        else:
            print(f"Genoma {cod_NCBI} carregado da cache ({gb_path}).")
            return gb_path

    Entrez.email = email
    Entrez.tool = "BioinformaticsLab2026_Group3"
    if api_key:
        Entrez.api_key = api_key

    try:
        with Entrez.efetch(
            db="nucleotide",
            id=cod_NCBI,
            rettype="gbwithparts",
            retmode="text",
        ) as handle:
            records = list(SeqIO.parse(handle, "genbank"))

        if not records:
            raise ValueError(f"Nenhum registo devolvido para {cod_NCBI}.")

        with open(gb_path, "w", encoding="utf-8") as output:
            SeqIO.write(records, output, "genbank")

        print(f"Genoma {cod_NCBI} descarregado com sucesso em {gb_path}.")
        time.sleep(1)
        return gb_path

    except Exception as e:
        print("Erro ao obter, ler ou guardar o genoma.")
        print(e)
        return None


def extrair_gene(cod_NCBI, gene_id, gb_dir=".", output_dir="."):
    """
    Procura e extrai os dados de uma feature 'gene' a partir do seu GeneID
    e guarda a sequência nucleotídica em FASTA.
    """
    gb_path = os.path.join(gb_dir, f"{cod_NCBI}.gb")
    os.makedirs(output_dir, exist_ok=True)
    records = _load_genbank_records(gb_path)

    for genome in records:
        for feature in genome.features:
            if feature.type == "gene" and _match_gene_id(feature.qualifiers, gene_id):
                start = int(feature.location.start)
                end = int(feature.location.end)
                strand = feature.location.strand

                locus_tag = feature.qualifiers.get("locus_tag", [""])[0]
                gene_name = feature.qualifiers.get("gene", [""])[0]
                db_xref = feature.qualifiers.get("db_xref", [])
                rep = _replicon_info(genome)

                gene_seq = feature.extract(genome.seq)
                record = SeqRecord(
                    gene_seq,
                    id=str(gene_id),
                    description=f"locus_tag={locus_tag} record={genome.id}",
                )

                fasta_path = os.path.join(output_dir, f"{gene_id}.fasta")
                with open(fasta_path, "w", encoding="utf-8") as output:
                    SeqIO.write(record, output, "fasta")

                print("\n=== GENE ===")
                # O identificador usado na pesquisa também pode ser um locus_tag.
                print(f"Identificador pesquisado: {gene_id}")
                print(f"Replicão: {rep['replicon']}")
                print(f"Tipo de molécula: {rep['molecule_type']}")
                print(f"Topologia: {rep['topology']}")
                print(f"Locus tag: {locus_tag}")
                print(f"Gene name: {gene_name}")
                # O GenBank começa em 1. Só ajustamos o início na apresentação.
                if len(feature.location.parts) == 1:
                    print(f"Localização (GenBank): {start + 1}..{end} (strand {strand})")
                else:
                    # Mostrar os segmentos em separado para não incluir posições entre eles.
                    print(f"Localização (Biopython): {feature.location}")
                print(f"db_xref: {db_xref}")

                return {
                    "record_id": genome.id,
                    "molecule_type": rep["molecule_type"],
                    "topology": rep["topology"],
                    "GeneID": gene_id,
                    "locus_tag": locus_tag,
                    "gene_name": gene_name,
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "db_xref": db_xref,
                    "fasta_path": fasta_path,
                }

    print(f"Gene {gene_id} não encontrado.")
    return None


def extrair_cds(cod_NCBI, gene_id, gb_dir=".", output_dir="."):
    """
    Procura e extrai os detalhes da região codificante (CDS) ligada a um dado GeneID
    e guarda a sequência proteica em FASTA.
    """
    gb_path = os.path.join(gb_dir, f"{cod_NCBI}.gb")
    os.makedirs(output_dir, exist_ok=True)
    records = _load_genbank_records(gb_path)

    for genome in records:
        for feature in genome.features:
            if feature.type == "CDS" and _match_gene_id(feature.qualifiers, gene_id):
                locus_tag = feature.qualifiers.get("locus_tag", [""])[0]
                product = feature.qualifiers.get("product", [""])[0]
                protein_id = feature.qualifiers.get("protein_id", [""])[0]
                translation = feature.qualifiers.get("translation", [""])[0]
                note = feature.qualifiers.get("note", [""])[0]
                ec = feature.qualifiers.get("EC_number", [""])[0]
                transl_table = feature.qualifiers.get("transl_table", [""])[0]

                start = int(feature.location.start)
                end = int(feature.location.end)
                strand = feature.location.strand
                # Sem tradução anotada não sabemos o comprimento da proteína.
                protein_len = len(translation) if translation else None
                rep = _replicon_info(genome)

                fasta_path = None
                if translation:
                    record = SeqRecord(
                        Seq(translation),
                        id=protein_id if protein_id else str(gene_id),
                        description=product,
                    )
                    fasta_path = os.path.join(output_dir, f"{gene_id}_translated.fasta")
                    with open(fasta_path, "w", encoding="utf-8") as output:
                        SeqIO.write(record, output, "fasta")

                print("\n=== CDS ===")
                print(f"Identificador pesquisado: {gene_id}")
                print(f"Replicão: {rep['replicon']}")
                print(f"Tipo de molécula: {rep['molecule_type']}")
                print(f"Topologia: {rep['topology']}")
                print(f"Locus tag: {locus_tag}")
                print(f"Protein ID: {protein_id}")
                print(f"Produto: {product}")
                if translation:
                    print(f"Comprimento: {protein_len} aa")
                else:
                    print("Sem tradução anotada. Não foi criado um FASTA da proteína.")
                # Tal como no gene, o dicionário mantém as coordenadas do Python.
                if len(feature.location.parts) == 1:
                    print(f"Localização (GenBank): {start + 1}..{end} (strand {strand})")
                else:
                    print(f"Localização (Biopython): {feature.location}")
                if ec:
                    print(f"EC number: {ec}")
                if note:
                    print(f"Nota: {note}")

                return {
                    "record_id": genome.id,
                    "molecule_type": rep["molecule_type"],
                    "topology": rep["topology"],
                    "GeneID": gene_id,
                    "locus_tag": locus_tag,
                    "protein_id": protein_id,
                    "product": product,
                    "length_aa": protein_len,
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "EC_number": ec,
                    "note": note,
                    "transl_table": transl_table,
                    "fasta_path": fasta_path,
                }

    print(f"CDS associada a {gene_id} não encontrada.")
    return None
