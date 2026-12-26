"""Modelo de transcrito (mRNA, tRNA, rRNA, ncRNA...)."""

from typing import Optional

from nucleo.entidades.Base import Entidad


class Transcrito(Entidad):
    tipo_entidad: str = "transcrito"
    longitud: Optional[int] = None
    tipo_molecula: Optional[str] = None
