"""Pruebas sin red: las APIs se simulan con httpx.MockTransport."""

import asyncio

import httpx

from nucleo.entidades import Identificador, Proteina
from nucleo.entidades.genomica.Genoma import Genoma
from nucleo.utiles.Identidades import agrupar

from nucleo import BioExplorer
from nucleo.conectores.UniProt import PATRON_ACCESSION
from nucleo.utiles.Exportar import exportar


def _simulada(peticion: httpx.Request) -> httpx.Response:
    url = str(peticion.url)
    if "uniprot" in url:
        return httpx.Response(200, json={"results": [{
            "primaryAccession": "P04637",
            "genes": [{"geneName": {"value": "TP53"}}],
            "features": [{"type": "Domain", "location": {
                "start": {"value": 1}, "end": {"value": 9}}}]}]})
    if "esearch" in url:
        if "db=gene" not in url:
            return httpx.Response(200, json={"esearchresult": {"idlist": []}})
        return httpx.Response(200, json={"esearchresult": {"idlist": ["7157"]}})
    return httpx.Response(200, json={"result": {"uids": ["7157"], "7157": {
        "uid": "7157", "name": "TP53",
        "genomicinfo": [{"chraccver": "X", "chrstart": 20, "chrstop": 10}]}}})


def _correr(manejador, tmp_path, **kwargs):
    async def tarea():
        cliente = httpx.AsyncClient(transport=httpx.MockTransport(manejador))
        async with cliente, BioExplorer(cliente=cliente, carpeta_cache=None, **kwargs) as bio:
            return await bio.buscar("TP53", especie="humano")
    return asyncio.run(tarea())


def test_accessions_opq():
    for acc in ("P04637", "O15350", "Q9Y6K9", "A0A1L8F5J9"):
        assert PATRON_ACCESSION.fullmatch(acc)
    assert not PATRON_ACCESSION.fullmatch("TP53")


def test_busqueda_y_exportacion(tmp_path):
    r = _correr(_simulada, tmp_path)
    assert not r.errores
    assert [e.tipo_entidad for e in r.entidades] == ["gen", "proteina"]
    gen = r.entidades[0].caracteristicas[0]
    assert (gen.inicio, gen.fin, gen.hebra) == (11, 21, "-")
    assert len(exportar(r, tmp_path, "TP53")) == 6


def test_una_fuente_caida_no_anula_las_demas(tmp_path):
    def manejador(p):
        return httpx.Response(404) if "uniprot" in str(p.url) else _simulada(p)
    r = _correr(manejador, tmp_path)
    assert "uniprot" in r.errores and r.entidades


def test_genoma_lazy(tmp_path):
    ruta = tmp_path / "g.fa"
    ruta.write_bytes(b">c1 x\r\nACGT\r\nACGT\r\nAC\r\n>c2\r\nTTTT\r\n")
    g = Genoma(ruta)
    assert g.region("c1", 3, 10).texto == "GTACGTAC"
    assert g.region("c2", 1, 4).texto == "TTTT"


def test_agrupar_sin_borrar():
    a = Proteina(id="XP_1.1", taxon_id=1, secuencia="MK")
    b = Proteina(id="A0A000", taxon_id=1,
                 identificadores=[Identificador(base="RefSeq", id="XP_1.1")])
    c = Proteina(id="NP_2.1", taxon_id=1, secuencia="MK")
    d = Proteina(id="NP_3.1", taxon_id=1, secuencia="MR")
    assert [e.grupo for e in agrupar([a, b, c, d])] == [1, 1, 1, 2]


def test_proteina_ncbi_con_secuencia_y_recorte(tmp_path):
    def manejador(p):
        url = str(p.url)
        if "esearch" in url:
            return httpx.Response(200, json={"esearchresult": {"count": "7", "idlist": ["1"]}})
        if "efetch" in url:
            return httpx.Response(200, text=">XP_1.1 algo\nMK\nVL\n")
        return httpx.Response(200, json={"result": {"uids": ["1"], "1": {
            "uid": "1", "accessionversion": "XP_1.1"}}})

    async def tarea():
        cliente = httpx.AsyncClient(transport=httpx.MockTransport(manejador))
        async with cliente, BioExplorer(["ncbi"], None, cliente) as bio:
            return await bio.buscar_proteina("abc", limite=1)
    r = asyncio.run(tarea())
    assert not r.errores
    assert r.entidades[0].secuencia == "MKVL"
    assert r.avisos == ["ncbi/proteina: se muestran 1 de 7"]
