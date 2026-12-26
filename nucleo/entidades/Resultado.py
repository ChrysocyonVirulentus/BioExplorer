"""Salida de una búsqueda."""

from typing import List

from pydantic import BaseModel, Field, SerializeAsAny

from nucleo.entidades.Base import Entidad


class Resultado(BaseModel):
    consulta: str
    # SerializeAsAny conserva los campos propios de Gen, Proteina, etc.
    entidades: List[SerializeAsAny[Entidad]] = Field(default_factory=list)
    errores: dict = Field(default_factory=dict)   # {fuente: mensaje}
    avisos: List[str] = Field(default_factory=list)  # ej.: resultados recortados
