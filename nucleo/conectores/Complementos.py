"""
Fuentes que amplían una proteína ya identificada (no participan en la búsqueda):
UniRef, coordenadas genómicas (EBI Proteins API) y ortólogos/homeólogos (OMA).
"""

from nucleo.conectores.Conector_Base import Conector
from nucleo.conectores.UniProtAnotaciones import _a
from nucleo.Registro_Fuentes import registrar_fuente


@registrar_fuente
class UniRef(Conector):
    nombre = "uniref"

    async def anotar(self, accession: str) -> list:
        datos, _ = await self._pedir("https://rest.uniprot.org/uniref/search",
                                     {"query": f"uniprot_id:{accession}", "format": "json"})
        return [_a("uniref", r["id"], r.get("name", ""), f"miembros: {r.get('memberCount', '')}")
                for r in datos.get("results", [])]


@registrar_fuente
class EBIProteins(Conector):
    """Exones mapeados al genoma por Ensembl; no cubre todas las entradas."""
    nombre = "ebi_proteins"
    por_segundo = 10.0

    async def anotar(self, accession: str) -> list:
        datos, _ = await self._pedir(
            f"https://www.ebi.ac.uk/proteins/api/coordinates/{accession}")
        salida = []
        for c in datos.get("gnCoordinate", []):
            g = c.get("genomicLocation", {})
            exones = ";".join(
                f"{e['genomeLocation']['begin']['position']}-{e['genomeLocation']['end']['position']}"
                for e in g.get("exon", [])
                if "begin" in e.get("genomeLocation", {}))
            hebra = "-" if g.get("reverseStrand") else "+"
            salida.append(_a("coordenadas_ensembl", c.get("ensemblTranscriptId", ""),
                             f"{g.get('chromosome')}:{g.get('start')}-{g.get('end')} ({hebra})",
                             exones))
        return salida


@registrar_fuente
class OMA(Conector):
    """Ortólogos por pares y homeólogos (genomas poliploides como X. laevis)."""
    nombre = "oma"
    por_segundo = 2.0
    MAXIMO = 100

    async def anotar(self, accession: str) -> list:
        salida = []
        for ruta, categoria in (("orthologs", "ortologo"), ("homoeologs", "homeologo")):
            datos, _ = await self._pedir(
                f"https://omabrowser.org/api/protein/{accession}/{ruta}/")
            for r in datos[:self.MAXIMO]:
                salida.append(_a(categoria, r.get("canonicalid") or r.get("omaid", ""),
                                 r.get("species", {}).get("species", ""), r.get("rel_type", "")))
            if len(datos) > self.MAXIMO:
                salida.append(_a(categoria, valor=f"recortado: {self.MAXIMO} de {len(datos)}"))
        return salida
