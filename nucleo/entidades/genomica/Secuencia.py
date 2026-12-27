"""Secuencia biológica inmutable, con operaciones de BioPython."""

from dataclasses import dataclass

from Bio.Data import CodonTable
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction
from Bio.SeqUtils.ProtParam import ProteinAnalysis


@dataclass(frozen=True)
class Secuencia:
    texto: str

    def __len__(self) -> int:
        return len(self.texto)

    def region(self, inicio: int, fin: int) -> "Secuencia":
        """Subsecuencia en base 1 e inclusiva."""
        if not 1 <= inicio <= fin <= len(self):
            raise ValueError(f"Región fuera de rango: {inicio}-{fin}")
        return Secuencia(self.texto[inicio - 1:fin])

    # --- Ácidos nucleicos ---
    def transcribir(self) -> "Secuencia":
        """ADN codificante -> ARN."""
        return Secuencia(str(Seq(self.texto).transcribe()))

    def retrotranscribir(self) -> "Secuencia":
        return Secuencia(str(Seq(self.texto).back_transcribe()))

    def complemento(self) -> "Secuencia":
        return Secuencia(str(Seq(self.texto).complement()))

    def reversa_complementaria(self) -> "Secuencia":
        return Secuencia(str(Seq(self.texto).reverse_complement()))

    def traducir(self, tabla: int = 1, inicio_codon: int = 1,
                 hasta_stop: bool = True) -> "Secuencia":
        """
        Args:
            tabla: código genético NCBI (1 estándar; 5 mitocondrial de invertebrados).
                   Usar el `transl_table` del registro, depende del organismo y del orgánulo
            inicio_codon: 1, 2 o 3 (`codon_start`, para CDS parciales)
            hasta_stop: cortar en el primer codón de parada
        """
        cuerpo = self.texto[inicio_codon - 1:]
        cuerpo = cuerpo[:len(cuerpo) - len(cuerpo) % 3]
        return Secuencia(str(Seq(cuerpo).translate(table=tabla, to_stop=hasta_stop)))

    @staticmethod
    def tablas_disponibles() -> dict:
        """{número: nombre} de los códigos genéticos de BioPython."""
        return {n: t.names[0] for n, t in sorted(CodonTable.unambiguous_dna_by_id.items())}

    def contenido_gc(self) -> float:
        """Fracción de G+C (0 a 1)."""
        return gc_fraction(self.texto)

    # --- Proteínas ---
    def peso_molecular(self) -> float:
        return ProteinAnalysis(self.texto).molecular_weight()

    def punto_isoelectrico(self) -> float:
        return ProteinAnalysis(self.texto).isoelectric_point()

    def fasta(self, nombre: str, ancho: int = 70) -> str:
        lineas = [self.texto[i:i + ancho] for i in range(0, len(self), ancho)]
        return "\n".join([f">{nombre}", *lineas]) + "\n"
