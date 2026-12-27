import os
import requests
from Bio import SeqIO
from Bio.PDB import PDBList, PDBParser, MMCIFParser, is_aa


def descarregar_pdb(pdb_id, pasta="protein_results"):
    """Descarrega uma estrutura experimental do PDB (mmCif) e devolve o caminho."""
    os.makedirs(pasta, exist_ok=True)
    pdbl = PDBList()
    caminho = pdbl.retrieve_pdb_file(
        pdb_id, pdir=pasta, file_format="mmCif", overwrite=False
    )
    return caminho


def descarregar_alphafold(uniprot_id, fasta, pasta="protein_results"):
    """Descarrega o modelo AlphaFold que corresponde à sequência do FASTA."""
    os.makedirs(pasta, exist_ok=True)
    sequencia = str(SeqIO.read(fasta, "fasta").seq).upper().removesuffix("*")

    url = f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}"
    resposta = requests.get(url, timeout=60)
    if resposta.status_code != 200:
        print("Erro ao contactar o AlphaFold.")
        return None

    modelos = resposta.json()
    if not isinstance(modelos, list):
        print("Resposta inesperada do AlphaFold.")
        return None

    for modelo in modelos:
        seq = modelo.get("sequence") or modelo.get("uniprotSequence")
        inicio = modelo.get("sequenceStart") or modelo.get("uniprotStart")
        fim = modelo.get("sequenceEnd") or modelo.get("uniprotEnd")
        pdb_url = modelo.get("pdbUrl")

        if seq == sequencia and inicio == 1 and fim == len(sequencia) and pdb_url:
            nome = os.path.join(pasta, os.path.basename(pdb_url))
            if not os.path.exists(nome):
                ficheiro = requests.get(pdb_url, timeout=60)
                if ficheiro.status_code != 200:
                    print("Erro ao descarregar a estrutura.")
                    return None
                with open(nome, "wb") as f:
                    f.write(ficheiro.content)
            return nome

    print("Não foi encontrado um modelo com a sequência pretendida.")
    return None


def ler_estrutura(ficheiro):
    """Lê a estrutura tridimensional com Biopython (.cif ou .pdb)."""
    if ficheiro.endswith(".cif"):
        parser = MMCIFParser(QUIET=True)
    else:
        parser = PDBParser(QUIET=True)
    return parser.get_structure("proteina", ficheiro)


def resumo_estrutura(ficheiro, alphafold=False):
    """Mostra cadeias, nº de aminoácidos e (se AlphaFold) pLDDT médio."""
    estrutura = ler_estrutura(ficheiro)
    modelo = estrutura[0]

    for cadeia in modelo:
        residuos = []
        confianca = []

        for residuo in cadeia:
            if is_aa(residuo):
                residuos.append(residuo.resname)
                if alphafold and residuo.has_id("CA"):
                    confianca.append(residuo["CA"].bfactor)

        print(f"Cadeia: {cadeia.id}")
        print(f"Número de aminoácidos observados: {len(residuos)}")

        if confianca:
            media = sum(confianca) / len(confianca)
            print(f"pLDDT médio: {media:.2f}")


def distancia_residuos(ficheiro, cadeia, posicao1, posicao2):
    """Calcula a distância em Å entre os carbonos alfa de dois resíduos.
    Devolve None se algum dos resíduos não existir na cadeia."""
    estrutura = ler_estrutura(ficheiro)
    try:
        atomo1 = estrutura[0][cadeia][posicao1]["CA"]
        atomo2 = estrutura[0][cadeia][posicao2]["CA"]
        except KeyError:
        print(f"Resíduo ou átomo CA em falta: {posicao1} / {posicao2} na cadeia {cadeia}")
        return None
    return float(atomo1 - atomo2)

        
def plddt_baixo(ficheiro, cadeia="A", limite=70):
    """Devolve os resíduos com pLDDT abaixo do limite."""
    estrutura = ler_estrutura(ficheiro)
    return [
        (res.id[1], res.resname, round(res["CA"].bfactor, 2))
        for res in estrutura[0][cadeia]
        if is_aa(res) and res.has_id("CA") and res["CA"].bfactor < limite
    ]


def residuos_proximos(ficheiro, cadeia, posicao, raio=5.0):
    """Lista os resíduos a menos de `raio` Å do resíduo alvo."""
    estrutura = ler_estrutura(ficheiro)
    alvo = estrutura[0][cadeia][posicao]
    vizinhos = []

    for res in estrutura[0][cadeia]:
        if is_aa(res) and res.id[1] != posicao:
            if any(a1 - a2 <= raio for a1 in alvo for a2 in res):
                vizinhos.append((res.id[1], res.resname))

    return vizinhos
