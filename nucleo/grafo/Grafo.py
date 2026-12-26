"""Grafo dirigido mínimo: nodos con muchos nombres y relaciones entre ellos."""

from dataclasses import dataclass, field


@dataclass
class Nodo:
    id: str
    tipo: str                                   # gen, transcrito, proteina
    alias: set = field(default_factory=set)     # {(base, id)}
    atributos: dict = field(default_factory=dict)


class Grafo:
    def __init__(self):
        self.nodos: dict = {}
        self.aristas: dict = {}  # {(origen, destino, relacion): fuente}

    def agregar_nodo(self, id: str, tipo: str, alias=(), **atributos) -> Nodo:
        """Crea el nodo o suma datos al existente."""
        nodo = self.nodos.setdefault(id, Nodo(id, tipo))
        nodo.alias.update(a for a in alias if a[1])
        nodo.atributos.update({k: v for k, v in atributos.items() if v not in (None, "")})
        return nodo

    def relacionar(self, origen: str, destino: str, relacion: str, fuente: str):
        if origen not in self.nodos or destino not in self.nodos:
            raise KeyError(f"Nodo inexistente: {origen} -> {destino}")
        self.aristas[(origen, destino, relacion)] = fuente

    def buscar(self, nombre: str) -> list:
        """Nodos que responden a un ID o alias (locus_tag, WBGene, símbolo...)."""
        n = nombre.lower()
        return [x for x in self.nodos.values()
                if n == x.id.lower() or any(n == a.lower() for _, a in x.alias)]

    def sucesores(self, id: str) -> list:
        return [self.nodos[d] for o, d, _ in self.aristas if o == id]
