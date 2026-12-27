"""Flujo completo con un registro sintético en hebra negativa y un gen vecino."""

import asyncio
from io import StringIO

import httpx
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from nucleo import BioExplorer
from nucleo.grafo.FlujoInformacion import construir
from nucleo.utiles.ExportarFlujo import exportar_flujo


def _gb(registro):
    salida = StringIO()
    SeqIO.write(registro, salida, "genbank")
    return salida.getvalue()


def _region():
    # exón ATGAAA (1-6), intrón (7-10), exón TTTTAA (11-16)
    r = SeqRecord(Seq("ATGAAAGTAGTTTTAACC"), id="NC_1.1", name="NC_1",
                  annotations={"molecule_type": "DNA"})
    union = CompoundLocation([FeatureLocation(0, 6, 1), FeatureLocation(10, 16, 1)])
    comun = {"db_xref": ["GeneID:1", "WormBase:WBGene1"], "locus_tag": ["CELE_X"],
             "gene": ["abc-1"]}
    r.features = [
        SeqFeature(union, "mRNA", qualifiers={**comun, "transcript_id": ["NM_1.1"]}),
        SeqFeature(union, "CDS", qualifiers={**comun, "protein_id": ["NP_1.1"],
                                             "translation": ["MKF"]}),
        SeqFeature(FeatureLocation(16, 18, -1), "mRNA", qualifiers={
            "db_xref": ["GeneID:2"], "transcript_id": ["NM_2.1"]})]
    return _gb(r)


def _proteina():
    r = SeqRecord(Seq("MKF"), id="NP_1.1", name="NP_1", annotations={"molecule_type": "protein"})
    r.features = [SeqFeature(FeatureLocation(0, 3), "CDS",
                             qualifiers={"coded_by": ["NM_1.1:1..12"]})]
    return _gb(r)


def _simulada(p):
    url, cuerpo = str(p.url), p.content.decode()
    if "uniprot" in url:
        return httpx.Response(200, json={"results": [{
            "primaryAccession": "G5XXX0", "keywords": [{"name": "Lisosoma"}], "uniProtKBCrossReferences": [
                {"database": "RefSeq", "id": "NP_1.1"}]}]})
    if "esearch" in url:
        return httpx.Response(200, json={"esearchresult": {"count": "1", "idlist": ["1"]}})
    if "esummary" in url:
        return httpx.Response(200, json={"result": {"uids": ["1"], "1": {
            "uid": "1", "name": "abc-1",
            "genomicinfo": [{"chraccver": "NC_1.1", "chrstart": 116, "chrstop": 99}]}}})
    if "rettype=gbwithparts" in cuerpo:
        assert "strand=2" in cuerpo
        return httpx.Response(200, text=_region())
    if "rettype=gp" in cuerpo:
        return httpx.Response(200, text=_proteina())
    return httpx.Response(200, text=">NM_1.1 x\nATGAAATTTTAA\n")


def test_flujo(tmp_path):
    async def tarea():
        cliente = httpx.AsyncClient(transport=httpx.MockTransport(_simulada))
        async with cliente, BioExplorer(None, None, cliente) as bio:
            return await construir(bio, "abc-1")
    flujo = asyncio.run(tarea())
    grafo = flujo.grafo
    assert not flujo.avisos, flujo.avisos
    assert set(grafo.nodos) == {"GeneID:1", "NM_1.1", "NP_1.1"}  # sin el vecino
    assert ("NM_1.1", "NP_1.1", "se_traduce_en") in grafo.aristas
    for nombre in ("CELE_X", "WBGene1", "abc-1"):
        assert grafo.buscar(nombre)
    assert grafo.buscar("G5XXX0")[0].id == "NP_1.1"
    assert grafo.nodos["NP_1.1"].atributos["anotaciones"][0]["valor"] == "Lisosoma"
    # hebra negativa: la posición 1 de la región es la 117 del cromosoma
    assert grafo.nodos["NM_1.1"].atributos["exones"] == [(102, 107), (112, 117)]
    assert grafo.nodos["NP_1.1"].atributos["origen_secuencia"] == "ncbi_genpept"
    d = flujo.nodo("CELE_X")
    assert d["hijos"][0]["hijos"][0]["id"] == "NP_1.1"
    assert d["hijos"][0]["subpartes"]["intrones"] == [(108, 111)]
    assert "└── proteina NP_1.1" in flujo.arbol()
    assert len(exportar_flujo(flujo, tmp_path, "abc")) == 15
