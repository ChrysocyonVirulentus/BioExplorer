"""Secuencia biológica inmutable."""

from dataclasses import dataclass

_COMPLEMENTO = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")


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

    def reversa_complementaria(self) -> "Secuencia":
        """Para ADN (una U se complementa como A)."""
        return Secuencia(self.texto.translate(_COMPLEMENTO)[::-1])
