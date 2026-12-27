"""
Clase maestra de BioExplorer.

Uso:
    async with BioExplorer() as bio:
        resultado = await bio.buscar_gen("fry.L", especie="x_laevis")
"""

import asyncio
from pathlib import Path
from typing import List, Optional, Union

import httpx

from nucleo.buscadores.Buscadores import (BuscadorGenes, BuscadorProteinas,
                                               BuscadorTranscritos)
from nucleo.conectores import Complementos, UniProt  # noqa: F401  (se registra al importar)
from nucleo.conectores.ncbi import NCBI  # noqa: F401
from nucleo.entidades import Resultado
from nucleo.Registro_Fuentes import FUENTES
from nucleo.utiles.Identidades import agrupar

# Atajos para especies modelo; cualquier otra se pasa por su taxID
ESPECIES = {"x_laevis": 8355, "x_tropicalis": 8364, "c_elegans": 6239, "humano": 9606}


class BioExplorer:
    """
    Punto de entrada. Los buscadores son propiedades opcionales: se crean
    recién al usarlos y pueden reemplazarse (pruebas o fuentes internas).
    """

    def __init__(self, fuentes: Optional[List[str]] = None,
                 carpeta_cache: Optional[Path] = Path("cache_bioexplorer"),
                 cliente: Optional[httpx.AsyncClient] = None,
                 genes: Optional[BuscadorGenes] = None,
                 transcritos: Optional[BuscadorTranscritos] = None,
                 proteinas: Optional[BuscadorProteinas] = None):
        """
        Args:
            fuentes: nombres registrados a usar; None usa todas
            carpeta_cache: None desactiva la caché
            cliente: cliente HTTP propio (útil en pruebas)
            genes, transcritos, proteinas: buscadores propios
        """
        nombres = list(FUENTES) if fuentes is None else fuentes
        if desconocidas := set(nombres) - set(FUENTES):
            raise ValueError(f"Fuentes desconocidas: {sorted(desconocidas)}")

        self._cliente_propio = cliente is None
        self.cliente = cliente or httpx.AsyncClient(timeout=30, follow_redirects=True)
        self.conectores = [FUENTES[n](self.cliente, carpeta_cache) for n in nombres]
        self._genes, self._transcritos, self._proteinas = genes, transcritos, proteinas

    async def __aenter__(self):
        return self

    async def __aexit__(self, *_):
        if self._cliente_propio:
            await self.cliente.aclose()

    @property
    def genes(self) -> BuscadorGenes:
        self._genes = self._genes or BuscadorGenes(self.conectores)
        return self._genes

    @property
    def transcritos(self) -> BuscadorTranscritos:
        self._transcritos = self._transcritos or BuscadorTranscritos(self.conectores)
        return self._transcritos

    @property
    def proteinas(self) -> BuscadorProteinas:
        self._proteinas = self._proteinas or BuscadorProteinas(self.conectores)
        return self._proteinas

    @staticmethod
    def _taxon(especie: Union[str, int, None]) -> Optional[int]:
        if especie is None or isinstance(especie, int):
            return especie
        if especie in ESPECIES:
            return ESPECIES[especie]
        if especie.isdigit():
            return int(especie)
        raise ValueError(f"Especie desconocida: {especie}. Use un taxID o {list(ESPECIES)}")

    async def buscar_gen(self, consulta, especie=None, limite=None) -> Resultado:
        return await self.genes.buscar(consulta, self._taxon(especie), limite)

    async def buscar_transcrito(self, consulta, especie=None, limite=None) -> Resultado:
        return await self.transcritos.buscar(consulta, self._taxon(especie), limite)

    async def buscar_proteina(self, consulta, especie=None, limite=None) -> Resultado:
        return await self.proteinas.buscar(consulta, self._taxon(especie), limite)

    async def buscar(self, consulta, especie=None, limite=None) -> Resultado:
        """Busca las tres entidades a la vez y junta los resultados."""
        partes = await asyncio.gather(*(
            metodo(consulta, especie, limite) for metodo in
            (self.buscar_gen, self.buscar_transcrito, self.buscar_proteina)))
        total = Resultado(consulta=consulta.strip())
        for parte in partes:
            total.entidades.extend(parte.entidades)
            total.avisos.extend(parte.avisos)
            for fuente, error in parte.errores.items():
                previo = total.errores.get(fuente)
                total.errores[fuente] = f"{previo}; {error}" if previo else error
        agrupar(total.entidades)
        return total

    async def buscar_lote(self, consultas: List[str], especie=None, limite=None,
                          bloque: int = 5):
        """
        Búsqueda de una lista de genes, por bloques para acotar la memoria.

        Yields:
            Un Resultado por consulta, en el orden recibido
        """
        if bloque <= 0:
            raise ValueError("bloque debe ser > 0")
        for i in range(0, len(consultas), bloque):
            tanda = consultas[i:i + bloque]
            for resultado in await asyncio.gather(
                    *(self.buscar(c, especie, limite) for c in tanda)):
                yield resultado
