"""
Regulación e interacciones (tomado de Gen.hpp).

El grafo se guarda como lista de aristas: "origen -> destino". Ejemplo: la
proteína reguladora del operón Lac tendría una flecha hacia cada gen que tenga
un oLac entre sus elementos subgenéticos.
"""

from enum import Enum
from typing import List, Optional

from pydantic import BaseModel, Field


class NivelRegulatorio(str, Enum):
    GENICO = "genico"
    EPIGENICO = "epigenico"
    TRANSCRIPCIONAL = "transcripcional"
    POST_TRANSCRIPCIONAL = "post_transcripcional"
    TRADUCCIONAL = "traduccional"
    POST_TRADUCCIONAL = "post_traduccional"
    PROTEICO = "proteico"
    METABOLICO = "metabolico"


class TipoInteraccion(str, Enum):
    ACTIVACION = "activacion"
    INHIBICION = "inhibicion"
    FOSFORILACION = "fosforilacion"
    DESFOSFORILACION = "desfosforilacion"
    METILACION = "metilacion"
    ACETILACION = "acetilacion"
    UBIQUITINACION = "ubiquitinacion"
    BINDING = "binding"
    CATALISIS = "catalisis"


class Interaccion(BaseModel):
    """Arista del grafo de interacciones génicas o proteicas."""
    origen: str                      # número de acceso del regulador
    destino: str                     # número de acceso del regulado
    tipo: TipoInteraccion
    nivel: NivelRegulatorio
    elemento: Optional[str] = None   # sitio donde actúa (ej.: "oLac")
    evidencia: List[str] = Field(default_factory=list)
