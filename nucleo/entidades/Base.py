"""
Piezas comunes a todas las entidades.

Coordenadas: SIEMPRE base 1 e inclusivas (convención GFF3 / UniProt).
"""

from datetime import datetime, timezone
from typing import List, Optional

from pydantic import BaseModel, Field


class Referencia(BaseModel):
    """Procedencia de un registro."""
    fuente: str
    id: str
    version: Optional[str] = None
    fecha_consulta: str = Field(
        default_factory=lambda: datetime.now(timezone.utc).isoformat(timespec="seconds"))


class Identificador(BaseModel):
    """Un nombre o ID alternativo (el que un investigador pudo usar en un paper)."""
    base: str
    id: str


class Caracteristica(BaseModel):
    """
    Subestructura opcional. Lo que no se conoce no está en la lista.

    `hijos` permite "subcosas", por ejemplo:
    promotor -> [caja TATA, caja CAAT]; ORF -> [exón 1, intrón 1].
    `tipo` usa términos de Sequence Ontology o el que informa la fuente.
    """
    tipo: str
    nombre: str = ""
    inicio: Optional[int] = None
    fin: Optional[int] = None
    hebra: Optional[str] = None          # "+" o "-"
    secuencia_ref: Optional[str] = None  # sobre qué secuencia valen las coordenadas
    descripcion: str = ""
    fuente: str = ""
    evidencia: List[str] = Field(default_factory=list)
    hijos: List["Caracteristica"] = Field(default_factory=list)


class Entidad(BaseModel):
    """Base común de todas las entidades."""
    tipo_entidad: str = "entidad"
    id: str
    simbolo: Optional[str] = None
    nombre: Optional[str] = None
    sinonimos: List[str] = Field(default_factory=list)
    identificadores: List[Identificador] = Field(default_factory=list)
    taxon_id: Optional[int] = None
    organismo: Optional[str] = None
    caracteristicas: List[Caracteristica] = Field(default_factory=list)
    referencias: List[Referencia] = Field(default_factory=list)
    grupo: Optional[int] = None  # registros equivalentes comparten número
