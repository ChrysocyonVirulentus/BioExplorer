"""
Las nueve E-utilities de NCBI, un método por cada una.
Manual: https://www.ncbi.nlm.nih.gov/books/NBK25501/

Variables de entorno opcionales:
    NCBI_EMAIL: contacto que pide NCBI
    NCBI_API_KEY: sube el límite de 3 a 10 llamadas por segundo
"""

import os
import xml.etree.ElementTree as ET

from nucleo.conectores.Conector_Base import Conector, ErrorFuente


class Entrez(Conector):
    URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.clave = os.getenv("NCBI_API_KEY")
        self.por_segundo = 9.0 if self.clave else 2.5

    def _parametros(self, **extra) -> dict:
        base = {"tool": "BioExplorer", **extra}
        if email := os.getenv("NCBI_EMAIL"):
            base["email"] = email
        if self.clave:
            base["api_key"] = self.clave
        return base

    async def _eutil(self, programa, formato="json", metodo="GET", cachear=True, **extra):
        datos, _ = await self._pedir(f"{self.URL}/{programa}", self._parametros(**extra),
                                     formato, metodo, cachear)
        return datos

    async def einfo(self, db: str = None) -> dict:
        """Lista las bases de Entrez o describe los campos de una."""
        extra = {"db": db} if db else {}
        return await self._eutil("einfo.fcgi", retmode="json", **extra)

    async def esearch(self, db: str, termino: str, retmax: int = 20, retstart: int = 0) -> dict:
        """IDs que cumplen un término. Devuelve idlist y count."""
        datos = await self._eutil("esearch.fcgi", db=db, term=termino, retmax=retmax,
                                  retstart=retstart, retmode="json")
        return datos.get("esearchresult", {})

    async def epost(self, db: str, ids: list) -> dict:
        """Sube IDs al History server. No se cachea porque WebEnv caduca."""
        xml = await self._eutil("epost.fcgi", "text", "POST", False, db=db, id=",".join(ids))
        raiz = ET.fromstring(xml)
        return {"query_key": raiz.findtext("QueryKey"), "webenv": raiz.findtext("WebEnv")}

    async def esummary(self, db: str, ids: list) -> dict:
        """Resumen de cada ID."""
        datos = await self._eutil("esummary.fcgi", metodo="POST", db=db, id=",".join(ids),
                                  retmode="json")
        return datos.get("result", {})

    async def efetch(self, db: str, ids: list, rettype: str = "fasta",
                     retmode: str = "text", **extra) -> str:
        """Registros completos (fasta, gb, gff3, xml...)."""
        return await self._eutil("efetch.fcgi", "text", "POST", db=db, id=",".join(ids),
                                 rettype=rettype, retmode=retmode, **extra)

    async def elink(self, origen: str, destino: str, ids: list) -> dict:
        """Registros relacionados entre bases (ej.: gene -> protein)."""
        return await self._eutil("elink.fcgi", dbfrom=origen, db=destino, id=",".join(ids),
                                 retmode="json")

    async def egquery(self, termino: str) -> dict:
        """
        Cantidad de resultados del término en cada base ({base: cantidad}).
        Si el servicio no responde, lanza ErrorFuente.
        """
        raiz = ET.fromstring(await self._eutil("egquery.fcgi", "text", term=termino))
        conteos = {r.findtext("DbName"): r.findtext("Count") for r in raiz.iter("ResultItem")}
        if not conteos:
            raise ErrorFuente("egquery no devolvió conteos")
        return {k: int(v) for k, v in conteos.items() if v and v.isdigit()}

    async def espell(self, termino: str, db: str = "pubmed") -> str:
        """Sugerencia ortográfica (cadena vacía si no hay)."""
        xml = await self._eutil("espell.fcgi", "text", db=db, term=termino)
        return ET.fromstring(xml).findtext("CorrectedQuery") or ""

    async def ecitmatch(self, citas: list) -> list:
        """
        PMIDs a partir de citas.

        Args:
            citas: tuplas (revista, año, volumen, primera_página, autor, clave)

        Returns:
            lista de (clave, pmid o mensaje de NCBI)
        """
        bdata = "\r".join("|".join(map(str, c)) + "|" for c in citas)
        texto = await self._eutil("ecitmatch.cgi", "text", db="pubmed", retmode="xml", bdata=bdata)
        return [tuple(l.split("|")[5:7]) for l in texto.splitlines() if l.count("|") >= 6]

    async def codigo_genetico(self, taxon_id: int) -> dict:
        """Tablas de codones del organismo según NCBI Taxonomy."""
        raiz = ET.fromstring(await self._eutil("efetch.fcgi", "text", db="taxonomy",
                                               id=str(taxon_id), retmode="xml"))
        nuclear = raiz.findtext("Taxon/GeneticCode/GCId")
        if nuclear is None:
            raise ErrorFuente(f"taxID {taxon_id} sin código genético")
        mito = raiz.findtext("Taxon/MitoGeneticCode/MGCId")
        return {"nuclear": int(nuclear), "mitocondrial": int(mito) if mito else None}

    async def publicaciones(self, id_gen: str, maximo: int = 50) -> tuple:
        """Artículos de PubMed ligados a un gen (ELink + ESummary) y su total."""
        datos = await self.elink("gene", "pubmed", [id_gen])
        ids = [i for s in datos.get("linksets", []) for b in s.get("linksetdbs", [])
               if b.get("linkname") == "gene_pubmed" for i in b.get("links", [])]
        ids = [str(i) for i in ids]
        if not ids:
            return [], 0
        resumen = await self.esummary("pubmed", ids[:maximo])
        salida = []
        for i in resumen.get("uids", []):
            r = resumen[i]
            doi = next((a["value"] for a in r.get("articleids", []) if a["idtype"] == "doi"), "")
            salida.append({"categoria": "publicacion", "id": i, "valor": r.get("title", ""),
                           "detalle": f"{r.get('source', '')} {r.get('pubdate', '')} {doi}".strip()})
        return salida, len(ids)
