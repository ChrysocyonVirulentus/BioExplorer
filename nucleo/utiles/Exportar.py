"""Exportación de resultados a .csv y .tsv."""

import csv
from pathlib import Path

from nucleo.entidades import Resultado

COLUMNAS = ["consulta", "grupo", "sinonimos", "tipo_entidad", "id", "simbolo", "nombre", "organismo",
            "taxon_id", "longitud", "fuentes"]
COLUMNAS_CARACTERISTICAS = ["id_entidad", "tipo", "inicio", "fin", "hebra",
                            "secuencia_ref", "descripcion", "fuente"]


COLUMNAS_IDS = ["id_entidad", "grupo", "base", "id"]


def _escribir(ruta: Path, columnas: list, filas: list, separador: str):
    with open(ruta, "w", newline="", encoding="utf-8") as archivo:
        escritor = csv.DictWriter(archivo, columnas, delimiter=separador,
                                  extrasaction="ignore")
        escritor.writeheader()
        escritor.writerows(filas)


def exportar(resultado: Resultado, carpeta: Path, nombre: str) -> list:
    """
    Args:
        resultado: salida de una búsqueda
        carpeta: destino (se crea si no existe)
        nombre: base del archivo, compatible con NTFS

    Returns:
        Rutas de los 6 archivos (entidades, características e identificadores)
    """
    if any(c in nombre for c in '<>:"/\\|?*'):
        raise ValueError(f"Nombre no válido en NTFS: {nombre}")
    carpeta = Path(carpeta)
    carpeta.mkdir(parents=True, exist_ok=True)

    entidades, caracteristicas, ids = [], [], []
    for e in resultado.entidades:
        fila = e.model_dump()
        fila["consulta"] = resultado.consulta
        fila["fuentes"] = ";".join(r.fuente for r in e.referencias)
        fila["sinonimos"] = ";".join(e.sinonimos)
        entidades.append(fila)
        ids += [{"id_entidad": e.id, "grupo": e.grupo, "base": i.base, "id": i.id}
                for i in e.identificadores]
        caracteristicas += [{"id_entidad": e.id, **c.model_dump()} for c in e.caracteristicas]

    rutas = []
    for extension, separador in (("csv", ","), ("tsv", "\t")):
        for sufijo, columnas, filas in (
                ("entidades", COLUMNAS, entidades),
                ("caracteristicas", COLUMNAS_CARACTERISTICAS, caracteristicas),
                ("identificadores", COLUMNAS_IDS, ids)):
            ruta = carpeta / f"{nombre}_{sufijo}.{extension}"
            _escribir(ruta, columnas, filas, separador)
            rutas.append(ruta)
    return rutas
