"""Modelo de metabolito (todavía sin conector: PubChem será el primero)."""

from typing import Optional

from nucleo.entidades.Base import Entidad


class Metabolito(Entidad):
    tipo_entidad: str = "metabolito"
    inchi: Optional[str] = None
    inchikey: Optional[str] = None   # identificador para unificar
    smiles: Optional[str] = None
    formula: Optional[str] = None
    masa_molecular: Optional[float] = None
