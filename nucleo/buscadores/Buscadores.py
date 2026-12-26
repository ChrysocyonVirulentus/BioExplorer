"""
Buscadores por tipo de entidad.

Cada buscador consulta a la vez todas las fuentes que cubren su entidad y la
especie pedida.

Tipos disponibles:
- BuscadorGenes
- BuscadorTranscritos
- BuscadorProteinas
"""

import asyncio
from typing import List, Optional

from nucleo.conectores.Conector_Base import Conector
from nucleo.entidades import Resultado


class BuscadorBase:
    """
    Clase base de buscadores.

    Las subclases solo definen `entidad`; pueden sobrescribir `buscar` para
    sumar pasos propios (ej.: dominios, UTRs).
    """
    entidad = "entidad_base"

    def __init__(self, conectores: List[Conector]):
        self.conectores = [c for c in conectores if self.entidad in c.entidades]

    async def buscar(self, consulta: str, taxon_id: Optional[int] = None,
                     limite: Optional[int] = None) -> Resultado:
        """
        Args:
            consulta: ID, símbolo o sinónimo
            taxon_id: NCBI taxID (opcional)
            limite: máximo de registros POR FUENTE; None trae todos

        Returns:
            Resultado con entidades, errores y avisos de recorte
        """
        consulta = consulta.strip()
        if not consulta:
            raise ValueError("La consulta está vacía")
        if limite is not None and limite <= 0:
            raise ValueError("limite debe ser > 0")

        activos = [c for c in self.conectores if c.cubre(self.entidad, taxon_id)]
        respuestas = await asyncio.gather(
            *(c.buscar(self.entidad, consulta, taxon_id, limite) for c in activos),
            return_exceptions=True)

        resultado = Resultado(consulta=consulta)
        for conector, respuesta in zip(activos, respuestas):
            # Incluye errores de formato: una fuente rota no tumba la búsqueda
            if isinstance(respuesta, Exception):
                resultado.errores[conector.nombre] = f"{type(respuesta).__name__}: {respuesta}"
            else:
                entidades, total = respuesta
                resultado.entidades.extend(entidades)
                if total > len(entidades):
                    resultado.avisos.append(
                        f"{conector.nombre}/{self.entidad}: se muestran {len(entidades)} de {total}")
        return resultado


class BuscadorGenes(BuscadorBase):
    entidad = "gen"


class BuscadorTranscritos(BuscadorBase):
    entidad = "transcrito"


class BuscadorProteinas(BuscadorBase):
    entidad = "proteina"
