"""Modelo de proteína."""

from typing import List, Optional

from pydantic import Field

from nucleo.entidades.Base import Entidad


class Proteina(Entidad):
    tipo_entidad: str = "proteina"
    longitud: Optional[int] = None
    secuencia: Optional[str] = None
    familias: List[str] = Field(default_factory=list)
    anotaciones: List[dict] = Field(default_factory=list)  # GO, PTM, PDB...
