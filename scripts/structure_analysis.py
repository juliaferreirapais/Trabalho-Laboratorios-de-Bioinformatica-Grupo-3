import os
import requests
from Bio import SeqIO
from Bio.PDB import PDBList, PDBParser, MMCIFParser, is_aa


def descarregar_pdb(pdb_id):
    """Descarrega uma estrutura experimental do PDB."""
    pdbl = PDBList()
    return pdbl.retrieve_pdb_file(pdb_id, pdir=".", file_format="mmCif")


def descarregar_alphafold(uniprot_id, fasta):
    """Descarrega uma estrutura prevista que corresponda à proteína do FASTA."""
    sequencia = str(SeqIO.read(fasta, "fasta").seq).upper().removesuffix("*")
    url = f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}"
    resposta = requests.get(url, timeout=60)
    if resposta.status_code != 200:
        print("Erro ao contactar o AlphaFold.")
        return None

    # Verifica se o modelo corresponde à sequência completa da proteína.
    for modelo in resposta.json():
        if (modelo.get("sequence", modelo.get("uniprotSequence")) == sequencia
                and modelo.get("sequenceStart", modelo.get("uniprotStart")) == 1
                and modelo.get("sequenceEnd", modelo.get("uniprotEnd")) == len(sequencia)
                and modelo.get("pdbUrl")):
            nome = os.path.basename(modelo["pdbUrl"])
            if not os.path.exists(nome):
                ficheiro = requests.get(modelo["pdbUrl"], timeout=60)
                if ficheiro.status_code != 200:
                    print("Erro ao descarregar a estrutura.")
                    return None
                with open(nome, "wb") as f:
                    f.write(ficheiro.content)
            return nome

    print("Não foi encontrado um modelo com a sequência pretendida.")
    return None


def ler_estrutura(ficheiro):
    """Lê a estrutura tridimensional com Biopython."""
    if ficheiro.endswith(".cif"):
        parser = MMCIFParser(QUIET=True)
    else:
        parser = PDBParser(QUIET=True)

    return parser.get_structure("proteina", ficheiro)


def analisar_estrutura(ficheiro, alphafold=False):
    """Apresenta as cadeias, os aminoácidos e, se aplicável, a confiança."""
    estrutura = ler_estrutura(ficheiro)
    modelo = estrutura[0]

    for cadeia in modelo:
        residuos = []
        confianca = []

        # Conta apenas aminoácidos e recolhe o pLDDT em modelos AlphaFold.
        for residuo in cadeia:
            if is_aa(residuo):
                residuos.append(residuo.resname)
                if alphafold and "CA" in residuo:
                    confianca.append(residuo["CA"].bfactor)

        print(f"Cadeia: {cadeia.id}")
        print(f"Número de aminoácidos observados: {len(residuos)}")

        if confianca:
            media = sum(confianca) / len(confianca)
            print(f"pLDDT médio: {media:.2f}")


def distancia_residuos(ficheiro, cadeia, posicao1, posicao2):
    """Calcula a distância em Å entre os carbonos alfa de dois resíduos."""
    estrutura = ler_estrutura(ficheiro)

    # As posições devem corresponder à numeração da estrutura.
    atomo1 = estrutura[0][cadeia][posicao1]["CA"]
    atomo2 = estrutura[0][cadeia][posicao2]["CA"]

    return float(atomo1 - atomo2)
