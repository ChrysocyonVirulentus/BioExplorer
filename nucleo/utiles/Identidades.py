"""
Vincula registros equivalentes SIN borrar ninguno: así se conservan todas las
nomenclaturas. Comparten `grupo` las entidades del mismo tipo y especie con un
accession en común (incluye referencias cruzadas RefSeq) o secuencia idéntica.
"""


def _claves(e):
    ids = [e.id] + [i.id for i in e.identificadores if i.base == "RefSeq"]
    for i in ids:
        yield (e.tipo_entidad, e.taxon_id, i.split(".")[0])
    if secuencia := getattr(e, "secuencia", None):
        yield (e.tipo_entidad, e.taxon_id, "sec", secuencia)


def agrupar(entidades: list) -> list:
    """Asigna `grupo` (union-find) y devuelve la misma lista."""
    padre = list(range(len(entidades)))

    def raiz(i):
        while padre[i] != i:
            padre[i] = padre[padre[i]]
            i = padre[i]
        return i

    vistos = {}
    for i, e in enumerate(entidades):
        for clave in _claves(e):
            if clave in vistos:
                padre[raiz(i)] = raiz(vistos[clave])
            vistos[clave] = i
    numeros = {}
    for i, e in enumerate(entidades):
        e.grupo = numeros.setdefault(raiz(i), len(numeros) + 1)
    return entidades
