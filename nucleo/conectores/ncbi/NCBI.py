"""Búsqueda de entidades en NCBI, construida sobre las E-utilities (Entrez.py)."""

import re

from nucleo.conectores.ncbi.Entrez import Entrez
from nucleo.entidades import Caracteristica, Gen, Proteina, Referencia, Transcrito
from nucleo.Registro_Fuentes import registrar_fuente


@registrar_fuente
class NCBI(Entrez):
    """Usa esearch + esummary y, para proteínas, efetch (secuencias)."""
    nombre = "ncbi"
    entidades = ("gen", "transcrito", "proteina")
    BASES = {"gen": "gene", "transcrito": "nuccore", "proteina": "protein"}
    ACCESSIONS = {
        "transcrito": r"[NX][MR]_\d+(\.\d+)?",
        "proteina": r"(NP|XP|YP|WP|AP)_\d+(\.\d+)?",
    }

    def _armar_termino(self, entidad, texto, taxon_id) -> str:
        if patron := self.ACCESSIONS.get(entidad):
            if re.fullmatch(patron, texto):
                return f"{texto}[Accession]"
        # [Gene Name] cubre símbolo y sinónimos en la base gene
        termino = f'"{texto.replace(chr(34), "")}"[Gene Name]'
        if taxon_id:
            termino += f" AND txid{taxon_id}[Organism:exp]"
        if entidad == "transcrito":
            termino += " AND refseq[filter] NOT biomol_genomic[PROP]"
        return termino

    async def buscar(self, entidad, consulta, taxon_id, limite):
        base = self.BASES[entidad]
        tope = limite or self.max_seguro
        if entidad == "gen" and consulta.isdigit():
            ids, total = [consulta], 1
        else:
            datos = await self.esearch(base, self._armar_termino(entidad, consulta, taxon_id),
                                       retmax=tope)
            ids, total = datos.get("idlist", []), int(datos.get("count", 0))
        convertir = getattr(self, f"_convertir_{entidad}")
        encontrados = []
        # Bloques de 200 para acotar el tamaño de cada respuesta
        for i in range(0, len(ids), 200):
            resumen = await self.esummary(base, ids[i:i + 200])
            bloque = [convertir(resumen[u]) for u in resumen.get("uids", [])
                      if "error" not in resumen[u]]
            if entidad == "proteina" and bloque:
                await self._agregar_secuencias(bloque, ids[i:i + 200])
            encontrados += bloque
        return encontrados, max(total, len(encontrados))

    async def _agregar_secuencias(self, proteinas, ids):
        """Las secuencias permiten reconocer registros idénticos entre bases."""
        fasta = await self.efetch("protein", ids, rettype="fasta")
        secuencias = {}
        for registro in fasta.split(">")[1:]:
            cabecera, *lineas = registro.splitlines()
            secuencias[cabecera.split()[0]] = "".join(lineas)
        for p in proteinas:
            p.secuencia = secuencias.get(p.id)

    def _convertir_gen(self, r: dict) -> Gen:
        organismo = r.get("organism", {})
        caracteristicas = []
        for g in r.get("genomicinfo", []):
            # NCBI informa base 0 y en hebra negativa chrstart > chrstop
            a, b = int(g["chrstart"]), int(g["chrstop"])
            caracteristicas.append(Caracteristica(
                tipo="gene", inicio=min(a, b) + 1, fin=max(a, b) + 1,
                hebra="+" if a <= b else "-",
                secuencia_ref=g.get("chraccver"), fuente=self.nombre))
        return Gen(
            id=r["uid"], simbolo=r.get("name"), nombre=r.get("description"),
            sinonimos=[s.strip() for s in r.get("otheraliases", "").split(",") if s.strip()],
            taxon_id=organismo.get("taxid"), organismo=organismo.get("scientificname"),
            cromosoma=r.get("chromosome") or None, caracteristicas=caracteristicas,
            referencias=[Referencia(fuente=self.nombre, id=r["uid"])])

    def _comunes(self, r: dict) -> dict:
        acc = r.get("accessionversion", r["uid"])
        return dict(
            id=acc, nombre=r.get("title"), taxon_id=r.get("taxid"),
            organismo=r.get("organism"), longitud=r.get("slen"),
            referencias=[Referencia(fuente=self.nombre, id=acc)])

    def _convertir_transcrito(self, r: dict) -> Transcrito:
        return Transcrito(**self._comunes(r), tipo_molecula=r.get("biomol"))

    def _convertir_proteina(self, r: dict) -> Proteina:
        return Proteina(**self._comunes(r))
