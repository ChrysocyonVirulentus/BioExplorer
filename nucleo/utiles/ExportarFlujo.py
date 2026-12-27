"""Exporta el grafo: tablas .csv/.tsv y secuencias .fasta."""

import json
from pathlib import Path

from nucleo.entidades.genomica.Secuencia import Secuencia
from nucleo.utiles.Exportar import _escribir

GENETICAS = ["id", "tipo", "simbolo", "locus_tag", "producto", "tipo_molecula",
             "organismo", "cepa", "cromosoma", "referencia", "inicio", "fin", "hebra",
             "n_exones", "exones", "n_transcritos", "tabla_genetica", "origen_secuencia", "orientacion"]


def exportar_flujo(flujo, carpeta: Path, nombre: str) -> list:
    grafo = flujo.grafo
    carpeta = Path(carpeta)
    carpeta.mkdir(parents=True, exist_ok=True)
    nodos, alias, regiones, notas = [], [], [], []
    for n in grafo.nodos.values():
        fila = {"id": n.id, "tipo": n.tipo, **n.atributos}
        if exones := n.atributos.get("exones"):
            fila["n_exones"] = len(exones)
            fila["exones"] = ";".join(f"{a}-{b}" for a, b in exones)
        if n.tipo == "gen":
            fila["n_transcritos"] = sum(s.tipo == "transcrito" for s in grafo.sucesores(n.id))
        nodos.append(fila)
        notas += [{"id_nodo": n.id, **a} for a in n.atributos.get("anotaciones", [])]
        alias += [{"id_nodo": n.id, "base": b, "id": i} for b, i in sorted(n.alias)]
        regiones += [{"id_proteina": n.id, **r} for r in n.atributos.get("regiones", [])]
    relaciones = [{"origen": o, "destino": d, "relacion": r, "fuente": f}
                  for (o, d, r), f in grafo.aristas.items()]

    tablas = {
        "anotaciones": (["id_nodo", "categoria", "id", "valor", "detalle"], notas),
        "caracteristicas_geneticas": (GENETICAS, nodos),
        "alias": (["id_nodo", "base", "id"], alias),
        "relaciones": (["origen", "destino", "relacion", "fuente"], relaciones),
        "dominios": (["id_proteina", "tipo", "nombre", "inicio", "fin", "descripcion",
                      "cruces"], regiones),
    }
    rutas = []
    for sufijo, (columnas, filas) in tablas.items():
        for extension, separador in (("csv", ","), ("tsv", "\t")):
            rutas.append(carpeta / f"{nombre}_{sufijo}.{extension}")
            _escribir(rutas[-1], columnas, filas, separador)

    for sufijo, tipo, clave in (("genes", "gen", "secuencia"),
                                ("transcritos", "transcrito", "secuencia"),
                                ("cds", "proteina", "secuencia_cds"),
                                ("proteinas", "proteina", "secuencia")):
        rutas.append(carpeta / f"{nombre}_{sufijo}.fasta")
        with open(rutas[-1], "w", encoding="utf-8") as archivo:
            for n in grafo.nodos.values():
                if n.tipo == tipo and n.atributos.get(clave):
                    archivo.write(Secuencia(n.atributos[clave]).fasta(n.id))
    rutas.append(carpeta / f"{nombre}_grafo.json")
    with open(rutas[-1], "w", encoding="utf-8") as archivo:
        json.dump(flujo.a_dict(), archivo, ensure_ascii=False, indent=1)
    return rutas
