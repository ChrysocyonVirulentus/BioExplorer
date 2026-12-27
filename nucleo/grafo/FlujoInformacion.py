"""
Modela el flujo Gen -> Transcrito -> Proteína. No todo transcrito tiene proteína.

Las secuencias salen SIEMPRE de una base de datos; solo si ninguna la tiene se
deriva localmente, y queda indicado en `origen_secuencia`.
"""

import re

from nucleo.conectores.Conector_Base import ErrorFuente
from nucleo.conectores.ncbi.GenBank import leer_proteinas, leer_region
from nucleo.entidades.genomica.Secuencia import Secuencia
from nucleo.grafo.Grafo import Grafo

MAX_REGION = 5_000_000  # bases; acota la memoria
MAX_PUBLICACIONES = 50


class FlujoInformacion:
    """El grafo y sus vistas: diccionario (web/JSON) y árbol de texto (CLI)."""

    def __init__(self):
        self.grafo = Grafo()
        self.avisos: list = []

    def _hijos(self, id: str) -> list:
        return sorted(self.grafo.sucesores(id), key=lambda n: (n.tipo, n.id))

    def _subpartes(self, nodo) -> dict:
        """Coordenadas genómicas; intrones y UTR se calculan a partir de exones y CDS."""
        a = nodo.atributos
        exones = a.get("exones", [])
        partes = {"exones": exones,
                  "intrones": [(x[1] + 1, y[0] - 1) for x, y in zip(exones, exones[1:])]}
        if nodo.tipo == "transcrito":
            cds = [h.atributos["exones"] for h in self._hijos(nodo.id)
                   if h.atributos.get("exones")]
            if cds:
                ini, fin = cds[0][0][0], cds[0][-1][1]
                antes = [(x, min(y, ini - 1)) for x, y in exones if x < ini]
                despues = [(max(x, fin + 1), y) for x, y in exones if y > fin]
                if a.get("hebra") == "-":
                    antes, despues = despues, antes
                partes.update(cds=cds[0], utr_5=antes, utr_3=despues)
        if nodo.tipo == "proteina":
            partes["dominios"] = a.get("regiones", [])
        return partes

    def nodo(self, nombre: str) -> dict:
        """
        Gen, transcrito o proteína (por cualquier ID o alias) como diccionario.
        Incluye sus descendientes en `hijos`.
        """
        encontrados = self.grafo.buscar(nombre)
        if not encontrados:
            raise KeyError(nombre)
        # Si un alias (locus_tag) es compartido, se prefiere el gen
        orden = ("gen", "transcrito", "proteina")
        return self._a_dict(min(encontrados, key=lambda n: orden.index(n.tipo)))

    def _a_dict(self, n) -> dict:
        a, ids = n.atributos, {}
        for base, valor in sorted(n.alias):
            ids.setdefault(base, []).append(valor)
        return {
            "id": n.id, "tipo": n.tipo,
            "nombre": a.get("simbolo") or a.get("producto") or n.id,
            "producto": a.get("producto"), "ids": ids,
            "posicion_genomica": {k: a.get(k) for k in
                                  ("referencia", "cromosoma", "inicio", "fin", "hebra")},
            "organismo": a.get("organismo"),
            "secuencia": a.get("secuencia"),
            "origen_secuencia": a.get("origen_secuencia"),
            "orientacion": a.get("orientacion"),
            "subpartes": self._subpartes(n),
            "anotaciones": a.get("anotaciones", []),
            "hijos": [self._a_dict(h) for h in self._hijos(n.id)],
        }

    def a_dict(self) -> dict:
        return {"genes": [self._a_dict(n) for n in self.grafo.nodos.values()
                          if n.tipo == "gen"], "avisos": self.avisos}

    def arbol(self) -> str:
        """Árbol de arriba hacia abajo con IDs principales y nombres."""
        lineas = []

        def pintar(d, prefijo, rama, sangria):
            p, ids = d["posicion_genomica"], d["ids"]
            extra = ""
            if d["tipo"] == "gen":
                locus = ",".join(ids.get("locus_tag", []))
                extra = f" {locus} {p['referencia']}:{p['inicio']}-{p['fin']} ({p['hebra']})"
            elif ids.get("UniProt"):
                extra = f" UniProt: {','.join(ids['UniProt'])}"
            largo = f" [{len(d['secuencia'])}]" if d["secuencia"] else ""
            lineas.append(f"{prefijo}{rama}{d['tipo']} {d['id']} {d['nombre']}{largo}{extra}")
            for i, hijo in enumerate(d["hijos"]):
                ultimo = i == len(d["hijos"]) - 1
                pintar(hijo, prefijo + sangria, "└── " if ultimo else "├── ",
                       "    " if ultimo else "│   ")

        for gen in self.a_dict()["genes"]:
            pintar(gen, "", "", "")
        return "\n".join(lineas)


def _leer_fasta(texto: str, avisos: list) -> dict:
    """Une líneas y revisa que el FASTA venga limpio."""
    salida = {}
    for registro in texto.split(">")[1:]:
        cabecera, *lineas = registro.splitlines()
        clave, seq = cabecera.split()[0], "".join("".join(lineas).split())
        if re.fullmatch(r"[A-Za-z*]+", seq):
            salida[clave] = seq
        else:
            avisos.append(f"{clave}: FASTA vacío o con caracteres inesperados; se descarta")
    return salida


def _empalmar(secuencia_gen: str, exones: list, inicio: int, fin: int, hebra: str) -> str:
    """Une los exones sobre la secuencia del gen (que ya está en sentido del gen)."""
    if hebra == "+":
        locales = [(a - inicio, b - inicio + 1) for a, b in exones]
    else:
        locales = [(fin - b, fin - a + 1) for a, b in reversed(exones)]
    return "".join(secuencia_gen[a:b] for a, b in locales)


async def agregar_gen(flujo: FlujoInformacion, ncbi, gen) -> None:
    """Suma un gen (entidad Gen de NCBI) con sus productos."""
    grafo = flujo.grafo
    ubicacion = next((c for c in gen.caracteristicas if c.secuencia_ref), None)
    if ubicacion is None:
        raise ErrorFuente("sin posición genómica en NCBI")
    if ubicacion.fin - ubicacion.inicio + 1 > MAX_REGION:
        raise ErrorFuente("región del gen demasiado grande")

    texto = await ncbi.efetch(
        "nuccore", [ubicacion.secuencia_ref], rettype="gbwithparts",
        seq_start=ubicacion.inicio, seq_stop=ubicacion.fin,
        strand=1 if ubicacion.hebra == "+" else 2)
    region = leer_region(texto, gen.id, ubicacion.inicio, ubicacion.fin, ubicacion.hebra)

    orientacion = "sentido del gen, igual a la referencia"
    if ubicacion.hebra == "-":
        orientacion = (f"sentido del gen: reverso complementario de {ubicacion.secuencia_ref} "
                       "(el gen está en la hebra complementaria)")
    comunes = {"cromosoma": region["fuente"].get("chromosome"),
               "cepa": region["fuente"].get("strain"), "organismo": gen.organismo,
               "referencia": ubicacion.secuencia_ref, "hebra": ubicacion.hebra}
    # Si la región no trae el rasgo "gene", se toman locus_tag y cruces del primer ARN
    info = region["gen"] or next(iter(region["arn"]), {})
    id_gen = f"GeneID:{gen.id}"
    grafo.agregar_nodo(
        id_gen, "gen",
        alias=[("simbolo", gen.simbolo), ("locus_tag", info.get("locus_tag"))]
        + [("sinonimo", s) for s in gen.sinonimos] + info.get("cruces", []),
        inicio=ubicacion.inicio, fin=ubicacion.fin, secuencia=region["secuencia"],
        origen_secuencia="ncbi_genbank", orientacion=orientacion,
        locus_tag=info.get("locus_tag"), simbolo=gen.simbolo, **comunes)

    def agregar_producto(item, tipo, **extra):
        exones = item["exones"]
        return grafo.agregar_nodo(
            item["id"], tipo, alias=item["cruces"] + [("locus_tag", item["locus_tag"])],
            producto=item["producto"], simbolo=item["simbolo"],
            locus_tag=item["locus_tag"], inicio=exones[0][0], fin=exones[-1][1],
            exones=exones, **comunes, **extra)

    for arn in region["arn"]:
        agregar_producto(arn, "transcrito", tipo_molecula=arn["tipo"])
        grafo.relacionar(id_gen, arn["id"], "se_transcribe_en", "ncbi")

    acc = [a["id"] for a in region["arn"] if a["id"][:3] in ("NM_", "XM_", "NR_", "XR_")]
    fasta = {}
    for i in range(0, len(acc), 100):
        fasta.update(_leer_fasta(
            await ncbi.efetch("nuccore", acc[i:i + 100], rettype="fasta"), flujo.avisos))
    for arn in region["arn"]:
        seq, origen = fasta.get(arn["id"]), "ncbi_fasta"
        if not seq:  # ninguna base la entrega: se arma con los exones del genoma
            seq = _empalmar(region["secuencia"], arn["exones"], ubicacion.inicio,
                            ubicacion.fin, ubicacion.hebra)
            origen = "derivada_del_genoma"
        grafo.nodos[arn["id"]].atributos.update(secuencia=seq, origen_secuencia=origen)

    ids = [c["id"] for c in region["cds"]]
    proteinas = {}
    for i in range(0, len(ids), 100):
        proteinas.update(leer_proteinas(
            await ncbi.efetch("protein", ids[i:i + 100], rettype="gp")))

    for cds in region["cds"]:
        p = proteinas.get(cds["id"], {})
        seq = p.get("secuencia") or cds["traduccion"]
        agregar_producto(
            cds, "proteina", secuencia=seq,
            origen_secuencia="ncbi_genpept" if seq else None,
            secuencia_cds=cds["secuencia"], regiones=p.get("regiones", []),
            tabla_genetica=cds["tabla"], inicio_codon=cds["inicio_codon"])
        origen = p.get("codificada_por")
        if origen in grafo.nodos:
            grafo.relacionar(origen, cds["id"], "se_traduce_en", "ncbi")
        else:  # sin /coded_by utilizable: se une al gen, sin adivinar transcrito
            grafo.relacionar(id_gen, cds["id"], "codifica", "ncbi")


async def agregar_uniprot(flujo, conectores: dict, gen, completo: bool) -> None:
    """Une UniProt a las proteínas por RefSeq; las no vinculadas cuelgan del gen."""
    grafo = flujo.grafo
    encontradas, _ = await conectores["uniprot"].buscar(
        "proteina", f"GeneID:{gen.id}", gen.taxon_id, None)
    for p in encontradas:
        anotaciones = list(p.anotaciones)
        if completo:
            for fuente in ("uniref", "ebi_proteins", "oma"):
                if fuente not in conectores:
                    continue
                try:
                    anotaciones += await conectores[fuente].anotar(p.id)
                except ErrorFuente as error:
                    flujo.avisos.append(f"{p.id}: sin datos de {fuente} ({error})")
        destinos = [i.id for i in p.identificadores
                    if i.base == "RefSeq" and i.id in grafo.nodos]
        if not destinos:
            grafo.agregar_nodo(p.id, "proteina", simbolo=p.simbolo, producto=p.nombre,
                               organismo=p.organismo, secuencia=p.secuencia,
                               origen_secuencia="uniprot")
            grafo.relacionar(f"GeneID:{gen.id}", p.id, "codifica", "uniprot")
            destinos = [p.id]
        for destino in destinos:
            nodo = grafo.agregar_nodo(
                destino, "proteina", alias=[("UniProt", p.id)]
                + [(i.base, i.id) for i in p.identificadores])
            a = nodo.atributos
            a.setdefault("anotaciones", []).extend(anotaciones)
            a.setdefault("secuencias_uniprot", {})[p.id] = p.secuencia
            if not a.get("secuencia") and p.secuencia:
                a.update(secuencia=p.secuencia, origen_secuencia="uniprot")


async def construir(bio, consulta: str, especie=None, limite: int = 5,
                    completo: bool = False) -> FlujoInformacion:
    """
    Args:
        bio: instancia de BioExplorer (necesita la fuente ncbi)
        completo: suma UniRef, coordenadas, ortólogos/homeólogos y PubMed
    """
    conectores = {c.nombre: c for c in bio.conectores}
    resultado = await bio.buscar_gen(consulta, especie, limite)
    flujo = FlujoInformacion()
    flujo.avisos += resultado.avisos + [f"{f}: {e}" for f, e in resultado.errores.items()]
    if not resultado.entidades:
        flujo.avisos.append(f"No se encontraron genes para {consulta}")
    for gen in resultado.entidades:  # de a uno: memoria y carga acotadas
        pasos = [("ncbi", lambda: agregar_gen(flujo, conectores["ncbi"], gen))]
        if "uniprot" in conectores:
            pasos.append(("uniprot", lambda: agregar_uniprot(flujo, conectores, gen, completo)))
        if completo:
            pasos.append(("pubmed", lambda: conectores["ncbi"].publicaciones(gen.id)))
        for nombre, paso in pasos:
            try:
                salida = await paso()
                if nombre == "pubmed":
                    anotaciones, total = salida
                    flujo.grafo.nodos[f"GeneID:{gen.id}"].atributos["anotaciones"] = anotaciones
                    if total > len(anotaciones):
                        flujo.avisos.append(f"PubMed: {len(anotaciones)} de {total} artículos")
            except Exception as error:
                flujo.avisos.append(f"{gen.simbolo or gen.id}/{nombre}: "
                                    f"{type(error).__name__}: {error}")
    # Último recurso: ninguna base entregó la proteína
    for n in flujo.grafo.nodos.values():
        a = n.atributos
        if n.tipo == "proteina" and not a.get("secuencia") and a.get("secuencia_cds"):
            a["secuencia"] = Secuencia(a["secuencia_cds"]).traducir(
                a["tabla_genetica"], a["inicio_codon"]).texto
            a["origen_secuencia"] = "traducida_localmente"
            flujo.avisos.append(f"{n.id}: proteína traducida localmente (tabla {a['tabla_genetica']})")
    return flujo
