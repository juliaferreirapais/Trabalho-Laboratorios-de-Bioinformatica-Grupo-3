import csv
import hashlib
import json
import subprocess
from pathlib import Path

import requests
from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis


def ler_proteina(fasta):
    """Lê um FASTA com uma única proteína e valida os aminoácidos."""
    registo = SeqIO.read(fasta, "fasta")
    sequencia = str(registo.seq).upper().removesuffix("*")
    if not sequencia or set(sequencia) - set("ACDEFGHIKLMNPQRSTVWY"):
        raise ValueError("É necessária uma proteína com os 20 aminoácidos padrão.")
    return registo.id, sequencia


def propriedades_proteina(fasta):
    """Calcula propriedades teóricas da sequência proteica com Biopython."""
    accession, sequencia = ler_proteina(fasta)
    analise = ProteinAnalysis(sequencia)

    return {
        "protein_id": accession,
        "comprimento_aa": len(sequencia),
        "massa_molecular_Da": round(analise.molecular_weight(), 2),
        "ponto_isoeletrico": round(analise.isoelectric_point(), 2),
        "indice_instabilidade": round(analise.instability_index(), 2),
        "GRAVY": round(analise.gravy(), 3),
        "aromaticidade": round(analise.aromaticity(), 3),
        "composicao_aa": analise.count_amino_acids()
    }


def _guardar_json(dados, ficheiro):
    ficheiro.parent.mkdir(parents=True, exist_ok=True)
    ficheiro.write_text(json.dumps(dados, ensure_ascii=False, indent=2),
                        encoding="utf-8")


def buscar_uniprot(gene, fasta, organismo="Alcanivorax borkumensis",
                   pasta="protein_results"):
    """Procura entradas UniProt por gene e espécie e verifica a sequência.
    Devolve apenas entradas com sequência idêntica ao FASTA, com as Swiss-Prot
    (curadas) primeiro e as TrEMBL (hipótese) depois. Se a pesquisa já estiver
    armazenada localmente, lê o JSON em vez de repetir o pedido.
    """
    _, sequencia = ler_proteina(fasta)
    query = f'gene_exact:{gene} AND organism_name:"{organismo}"'
    chave = hashlib.sha256((query + sequencia).encode()).hexdigest()[:12]
    ficheiro = Path(pasta) / f"uniprot_search_{chave}.json"

    if ficheiro.exists():
        return json.loads(ficheiro.read_text(encoding="utf-8"))

    url = "https://rest.uniprot.org/uniprotkb/search"
    params = {"query": query, "format": "json", "size": 100}
    resultados = []
    while url:
        resposta = requests.get(url, params=params, timeout=60)
        resposta.raise_for_status()
        for entrada in resposta.json().get("results", []):
            if entrada.get("sequence", {}).get("value") == sequencia:
                resultados.append({
                    "accession": entrada["primaryAccession"],
                    "organismo": entrada.get("organism", {}).get("scientificName"),
                    "taxon_id": entrada.get("organism", {}).get("taxonId"),
                    "tipo_entrada": entrada.get("entryType"),
                    "reviewed": "Swiss-Prot" in str(entrada.get("entryType", "")),
                    "referencias_ncbi": [
                        x for x in entrada.get("uniProtKBCrossReferences", [])
                        if x.get("database") in ("RefSeq", "EMBL")
                    ]
                })
        url = resposta.links.get("next", {}).get("url")
        params = None

    # Swiss-Prot primeiro (curado), TrEMBL depois (hipótese)
    resultados.sort(key=lambda x: 0 if x["reviewed"] else 1)
    _guardar_json(resultados, ficheiro)
    return resultados


def analisar_uniprot(accession, fasta, pasta="protein_results"):
    """Descarrega e guarda o JSON UniProt, validando a sequência do FASTA.
    Retorna função, localização, reações e referências a domínios/estruturas.
    As anotações e os respetivos códigos de evidência são mantidos.
    """
    accession = accession.strip().upper()
    if not accession.isalnum():
        raise ValueError("Indica um accession UniProt válido.")
    _, sequencia = ler_proteina(fasta)
    ficheiro = Path(pasta) / f"{accession}_uniprot.json"
    if ficheiro.exists():
        dados = json.loads(ficheiro.read_text(encoding="utf-8"))
        if dados.get("sequence", {}).get("value") != sequencia:
            raise ValueError("A sequência UniProt não coincide com o FASTA.")
    else:
        resposta = requests.get(
            f"https://rest.uniprot.org/uniprotkb/{accession}.json", timeout=60)
        resposta.raise_for_status()
        dados = resposta.json()
        if dados.get("sequence", {}).get("value") != sequencia:
            raise ValueError("A sequência UniProt não coincide com o FASTA.")
        _guardar_json(dados, ficheiro)

    tipos = {"FUNCTION", "CATALYTIC ACTIVITY", "SUBCELLULAR LOCATION",
             "COFACTOR", "PATHWAY", "ACTIVITY REGULATION"}
    bases = {"InterPro", "Pfam", "PDB", "AlphaFoldDB", "GO", "RefSeq", "Rhea"}
    return {
        "accession": dados.get("primaryAccession"),
        "tipo_entrada": dados.get("entryType"),
        "organismo": dados.get("organism", {}),
        "descricao_proteina": dados.get("proteinDescription", {}),
        "anotacoes": [c for c in dados.get("comments", [])
                      if c.get("commentType") in tipos],
        "regioes_e_residuos": dados.get("features", []),
        "referencias": [x for x in dados.get("uniProtKBCrossReferences", [])
                        if x.get("database") in bases]
    }


def correr_interproscan(fasta, interproscan_path="interproscan.sh",
                        pasta="protein_results"):
    """Executa InterProScan 5 localmente e guarda o TSV.

    Requer InterProScan e as suas bases instaladas; não é necessário para
    as outras funções. Um TSV vazio pode significar ausência de hits.
    """
    fasta = Path(fasta).resolve()
    ler_proteina(fasta)
    chave = hashlib.sha256(fasta.read_bytes()).hexdigest()[:12]
    pasta = Path(pasta)
    pasta.mkdir(parents=True, exist_ok=True)
    saida = pasta / f"{fasta.stem}_{chave}_interpro.tsv"
    if not saida.exists():
        temporario = saida.with_suffix(".tmp.tsv")
        try:
            subprocess.run([str(interproscan_path), "-i", str(fasta),
                            "-f", "TSV", "-o", str(temporario),
                            "-goterms", "-pa"], check=True)
            temporario.replace(saida)
        finally:
            temporario.unlink(missing_ok=True)
    return str(saida)


def ler_interproscan(ficheiro_tsv):
    """Extrai as assinaturas, posições e scores do TSV do InterProScan 5.

    O campo score pode ser um E-value, outro score ou '-',
    dependendo da base de dados de origem. Linhas curtas ou com protein_id
    '-1' são ignoradas.
    """
    resultados = []
    with open(ficheiro_tsv, encoding="utf-8") as f:
        for linha in csv.reader(f, delimiter="\t"):
            if not linha or len(linha) < 11:
                continue
            if linha[0] == "-1":
                continue
            resultados.append({
                "protein_id": linha[0],
                "base_dados": linha[3],
                "assinatura": linha[4],
                "descricao": linha[5],
                "inicio": int(linha[6]),
                "fim": int(linha[7]),
                "score_ou_evalue": linha[8],
                "interpro_id": linha[11] if len(linha) > 11 else "-",
                "interpro_descricao": linha[12] if len(linha) > 12 else "-",
                "GO": linha[13] if len(linha) > 13 else "-",
                "pathways": linha[14] if len(linha) > 14 else "-"
            })
    return resultados


def descarregar_estrutura(accession, pasta="protein_results"):
    """Descarrega o modelo AlphaFold (versão atual, via API) e guarda em cache."""
    pasta = Path(pasta)
    pasta.mkdir(parents=True, exist_ok=True)
    # Deixei de usar o URL fixo "model_v4", porque está desatualizado e o site
    # já só serve a versão mais recente. Agora pergunto à API qual é.
    resposta = requests.get(
        f"https://alphafold.ebi.ac.uk/api/prediction/{accession}", timeout=60)
    if resposta.status_code != 200:
        return None
    # Escolho o modelo do meu accession e uso o URL que a API me dá,
    # para não ficar preso a um número de versão.
    url = next((m.get("pdbUrl") for m in resposta.json()
                if (m.get("modelEntryId") or m.get("entryId")) == f"AF-{accession}-F1"),
               None)
    if not url:
        return None
    # Tiro o nome do ficheiro do URL, para saber que versão descarreguei.
    ficheiro = pasta / url.split("/")[-1]
    if ficheiro.exists():
        return str(ficheiro)
    r = requests.get(url, timeout=60)
    if r.status_code != 200:
        return None
    ficheiro.write_text(r.text)
    return str(ficheiro)


def analisar_estrutura(accession, pasta="protein_results"):
    """Analisa o modelo AlphaFold: nº de cadeias/resíduos e pLDDT médio."""
    from Bio.PDB import PDBParser
    caminho = descarregar_estrutura(accession, pasta)
    if not caminho:
        return {"disponivel": False}

    est = PDBParser(QUIET=True).get_structure(accession, caminho)
    plddt = [a.get_bfactor() for a in est.get_atoms() if a.get_id() == "CA"]
    return {
        "disponivel": True,
        "fonte": "AlphaFoldDB",
        "caminho": caminho,
        "n_cadeias": len(list(est.get_chains())),
        "n_residuos": len(list(est.get_residues())),
        "plddt_medio": round(sum(plddt) / len(plddt), 2) if plddt else None,
    }


def guardar_resultados(dados, ficheiro):
    """Guarda um dicionário ou lista de resultados como JSON."""
    _guardar_json(dados, Path(ficheiro))

def guardar_resultados(dados, ficheiro):
    """Guarda um dicionário ou lista de resultados como JSON."""
    _guardar_json(dados, Path(ficheiro))
