"""Ejemplo con las APIs reales: python ejemplo_uso.py"""

import asyncio

from bioexplorer import BioExplorer
from bioexplorer.nucleo.Exportar import exportar


async def main():
    async with BioExplorer() as bio:
        resultado = await bio.buscar("gba-1", especie="c_elegans", limite=10)
    for e in resultado.entidades:
        print(e.tipo_entidad, e.id, e.simbolo, e.organismo)
    print("Errores:", resultado.errores)
    for ruta in exportar(resultado, "resultados", "gba_1"):
        print("Generado:", ruta)


asyncio.run(main())
