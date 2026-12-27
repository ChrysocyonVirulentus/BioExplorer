"""Conector de UniProtKB (proteínas)."""

import re

from nucleo.conectores.Conector_Base import Conector
from nucleo.conectores.UniProtAnotaciones import anotar
from nucleo.entidades import Caracteristica, Identificador, Proteina, Referencia
from nucleo.Registro_Fuentes import registrar_fuente

# Patrón oficial de accessions (incluye O, P y Q) con isoforma opcional
PATRON_ACCESSION = re.compile(
    r"([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(-\d+)?"
)


# Bases cuyas referencias cruzadas se conservan
BASES_CRUZADAS = {"RefSeq", "GeneID", "Ensembl", "EMBL", "Xenbase", "WormBase",
                  "PDB", "AlphaFoldDB", "KEGG", "Reactome"}


@registrar_fuente
class UniProt(Conector):
    """Busca por accession, ID de RefSeq proteína, símbolo o sinónimo."""
    nombre = "uniprot"
    entidades = ("proteina",)
    por_segundo = 5.0
    URL = "https://rest.uniprot.org/uniprotkb/search"

    def _armar_consulta(self, texto: str, taxon_id) -> str:
        if PATRON_ACCESSION.fullmatch(texto.upper()):
            return f"accession:{texto.upper().split('-')[0]}"
        limpio = texto.replace('"', "")
        if m := re.fullmatch(r"GeneID:(\d+)", limpio):
            return f"xref:geneid-{m[1]}"
        if re.fullmatch(r"(NP|XP|YP|WP|AP)_\d+(\.\d+)?", limpio):
            return f"xref:refseq-{limpio}"
        consulta = f'gene:"{limpio}"'
        # taxonomy_id incluye todo el subárbol (filo, clase, etc.)
        return f"{consulta} AND taxonomy_id:{taxon_id}" if taxon_id else consulta

    async def buscar(self, entidad, consulta, taxon_id, limite):
        tope = limite or self.max_seguro
        url, parametros = self.URL, {
            "query": self._armar_consulta(consulta, taxon_id),
            "format": "json", "size": min(tope, 500)}
        encontrados, total = [], 0
        while url and len(encontrados) < tope:
            datos, cab = await self._pedir(url, parametros)
            encontrados += [self._convertir(r, cab["version"]) for r in datos.get("results", [])]
            total = int(cab["total"] or len(encontrados))
            url, parametros = cab["siguiente"], None  # la URL siguiente ya trae todo
        return encontrados[:tope], total

    def _identificadores(self, registro: dict) -> list:
        """Todas las nomenclaturas: ID de entrada, accessions viejos y cruces."""
        ids = [("UniProtKB_ID", registro.get("uniProtkbId"))]
        ids += [("UniProt_secundario", a) for a in registro.get("secondaryAccessions", [])]
        for x in registro.get("uniProtKBCrossReferences", []):
            if x.get("database") in BASES_CRUZADAS:
                ids.append((x["database"], x.get("id")))
                ids += [(f"{x['database']}_nucleotido", p["value"])
                        for p in x.get("properties", []) if p["key"] == "NucleotideSequenceId"]
        return [Identificador(base=b, id=i) for b, i in dict.fromkeys(ids) if i]

    def _convertir(self, registro: dict, version) -> Proteina:
        acc = registro["primaryAccession"]
        descripcion = registro.get("proteinDescription", {})
        nombre = descripcion.get("recommendedName") or next(
            iter(descripcion.get("submissionNames", [])), {})
        genes = registro.get("genes", [])
        primero = genes[0] if genes else {}

        caracteristicas = [
            Caracteristica(
                tipo=f["type"],
                inicio=f["location"]["start"].get("value"),
                fin=f["location"]["end"].get("value"),
                secuencia_ref=acc,
                descripcion=f.get("description", ""),
                fuente=self.nombre,
                evidencia=[e.get("evidenceCode", "") for e in f.get("evidences", [])],
            )
            for f in registro.get("features", [])
        ]
        return Proteina(
            id=acc,
            simbolo=primero.get("geneName", {}).get("value"),
            sinonimos=[s["value"] for s in primero.get("synonyms", [])],
            nombre=nombre.get("fullName", {}).get("value"),
            taxon_id=registro.get("organism", {}).get("taxonId"),
            organismo=registro.get("organism", {}).get("scientificName"),
            longitud=registro.get("sequence", {}).get("length"),
            secuencia=registro.get("sequence", {}).get("value"),
            familias=[
                t["value"]
                for c in registro.get("comments", []) if c.get("commentType") == "SIMILARITY"
                for t in c.get("texts", [])
            ],
            identificadores=self._identificadores(registro),
            anotaciones=anotar(registro),
            caracteristicas=caracteristicas,
            referencias=[Referencia(fuente=self.nombre, id=acc, version=version)],
        )
