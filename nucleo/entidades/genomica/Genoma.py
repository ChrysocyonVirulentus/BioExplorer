"""
Acceso perezoso (lazy) a un genoma FASTA: se indexa una vez, línea por línea,
y luego cada región se lee directo del disco sin cargar el cromosoma entero.
"""

from pathlib import Path

from nucleo.entidades.genomica.Secuencia import Secuencia


class Genoma:
    def __init__(self, ruta_fasta: Path):
        self.ruta = Path(ruta_fasta)
        self._indice = None

    @property
    def indice(self) -> dict:
        """{contig: [largo, byte_inicial, bases_por_linea, bytes_por_linea]}"""
        if self._indice is None:
            indice, actual, posicion, corta = {}, None, 0, False
            with open(self.ruta, "rb") as archivo:
                for linea in archivo:
                    posicion += len(linea)
                    if linea.startswith(b">"):
                        actual = linea[1:].split()[0].decode()
                        indice[actual] = [0, posicion, 0, 0]
                        corta = False
                    elif actual and linea.strip():
                        datos = indice[actual]
                        bases = len(linea.rstrip(b"\r\n"))
                        # Solo la última línea de un contig puede ser más corta
                        if corta or (datos[2] and bases > datos[2]):
                            raise ValueError(f"Líneas de largo desigual en {actual}")
                        if not datos[2]:
                            datos[2], datos[3] = bases, len(linea)
                        corta = bases < datos[2]
                        datos[0] += bases
            self._indice = indice
        return self._indice

    def region(self, contig: str, inicio: int, fin: int) -> Secuencia:
        """Región en base 1 e inclusiva."""
        largo, desde, bases, ancho = self.indice[contig]
        if not 1 <= inicio <= fin <= largo:
            raise ValueError(f"Región fuera de rango: {contig}:{inicio}-{fin}")
        byte = lambda p: desde + (p // bases) * ancho + p % bases
        with open(self.ruta, "rb") as archivo:
            archivo.seek(byte(inicio - 1))
            crudo = archivo.read(byte(fin - 1) - byte(inicio - 1) + 1)
        return Secuencia(crudo.replace(b"\r", b"").replace(b"\n", b"").decode())
