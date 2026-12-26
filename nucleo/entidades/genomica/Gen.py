"""Modelo de gen (basado en la clase Gen de Gen.hpp)."""

from enum import Enum
from typing import List, Optional

from pydantic import Field

from nucleo.entidades.Base import Entidad
from nucleo.entidades.genomica.Regulacion import Interaccion


class TipoSubGenetico(str, Enum):
    """Tipos estrictos para usar en `Caracteristica.tipo` (match/case)."""
    PROMOTOR = "promoter"
    UTR_5 = "five_prime_UTR"
    ORF = "ORF"
    UTR_3 = "three_prime_UTR"
    TERMINADOR = "terminator"
    EXON = "exon"
    INTRON = "intron"
    ENHANCER = "enhancer"
    CAJA = "sequence_motif"
    RBS = "ribosome_entry_site"
    KOZAK = "kozak_sequence"
    SITIO_REGULACION_EPI = "epigenetically_modified_region"
    SITIO_REGULACION_RNAI = "miRNA_target_site"
    SITIO_FT = "TF_binding_site"


class TipoGen(str, Enum):
    """Definido según el tipo de transcrito y su función."""
    PROTEICO = "mRNA"
    ARN_RIBOSOMAL = "rRNA"
    ARN_TRANSFERENCIA = "tRNA"
    MICRO_ARN = "miRNA"
    LNC_ARN = "lncRNA"
    ARN_NUCLEAR = "snRNA"
    ARN_NUCLEOLAR = "snoRNA"
    ARN_PIWI = "piRNA"
    ARN_ENHANCER = "eRNA"
    PSEUDOGEN = "pseudogene"


class Gen(Entidad):
    tipo_entidad: str = "gen"
    cromosoma: Optional[str] = None
    tipo_gen: Optional[TipoGen] = None
    interacciones: List[Interaccion] = Field(default_factory=list)
