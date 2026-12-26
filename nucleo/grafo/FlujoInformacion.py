"""
Modela el flujo Gen -> Transcrito -> Proteína. No todo transcrito tiene proteína.

Peticiones por gen: región GenBank (1), GenPept de sus proteínas (1) y FASTA de
sus transcritos (1), más una consulta a UniProt. Todas respetan el límite de
cada fuente y quedan en caché.
"""

from nucleo.conectores.Conector_Base import ErrorFuente
from nucleo.conectores.ncbi.GenBank import leer_proteinas, leer_region
from nucleo.entidades.genomica.Secuencia import Secuencia
from nucleo.grafo.Grafo import Grafo

MAX_REGION = 5_000_000  # bases; acota la memoria


def _leer_fasta(texto: str) -> dict:
    partes = [r.splitlines() for r in texto.split(">")[1:]]
    return {p[0].split()[0]: "".join(p[1:]) for p in partes}


async def agregar_gen(grafo: Grafo, ncbi, gen) -> None:
    """Suma al grafo un gen (entidad Gen de NCBI) con sus productos."""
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

    comunes = {"cromosoma": region["fuente"].get("chromosome"),
               "cepa": region["fuente"].get("strain"), "organismo": gen.organismo,
               "referencia": ubicacion.secuencia_ref, "hebra": ubicacion.hebra}
    info = region["gen"]
    id_gen = f"GeneID:{gen.id}"
    grafo.agregar_nodo(
        id_gen, "gen",
        alias=[("simbolo", gen.simbolo), ("locus_tag", info.get("locus_tag"))]
        + [("sinonimo", s) for s in gen.sinonimos] + info.get("cruces", []),
        inicio=ubicacion.inicio, fin=ubicacion.fin, secuencia=region["secuencia"],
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

    # Secuencias de referencia de los transcritos (pueden diferir del genoma)
    acc = [a["id"] for a in region["arn"] if a["id"][:3] in ("NM_", "XM_", "NR_", "XR_")]
    for i in range(0, len(acc), 100):
        fasta = await ncbi.efetch("nuccore", acc[i:i + 100], rettype="fasta")
        for clave, seq in _leer_fasta(fasta).items():
            if clave in grafo.nodos:
                grafo.nodos[clave].atributos["secuencia"] = seq

    ids = [c["id"] for c in region["cds"]]
    proteinas = {}
    for i in range(0, len(ids), 100):
        proteinas.update(leer_proteinas(
            await ncbi.efetch("protein", ids[i:i + 100], rettype="gp")))

    for cds in region["cds"]:
        p = proteinas.get(cds["id"], {})
        calculada = Secuencia(cds["secuencia"]).traducir(cds["tabla"], cds["inicio_codon"]).texto
        agregar_producto(
            cds, "proteina", secuencia=p.get("secuencia") or cds["traduccion"],
            secuencia_cds=cds["secuencia"], regiones=p.get("regiones", []),
            tabla_genetica=cds["tabla"],
            traduccion_coincide=calculada == cds["traduccion"])
        origen = p.get("codificada_por")
        if origen in grafo.nodos:
            grafo.relacionar(origen, cds["id"], "se_traduce_en", "ncbi")
        else:  # sin /coded_by utilizable: se une al gen, sin adivinar transcrito
            grafo.relacionar(id_gen, cds["id"], "codifica", "ncbi")


async def agregar_uniprot(grafo: Grafo, uniprot, gen) -> None:
    """Une cada accession de UniProt al nodo proteína que cita en RefSeq."""
    encontradas, _ = await uniprot.buscar("proteina", f"GeneID:{gen.id}", gen.taxon_id, None)
    for p in encontradas:
        for ref in (i.id for i in p.identificadores if i.base == "RefSeq"):
            if ref in grafo.nodos:
                grafo.agregar_nodo(ref, "proteina", alias=[("UniProt", p.id)]
                                   + [(i.base, i.id) for i in p.identificadores])


async def construir(bio, consulta: str, especie=None, limite: int = 5) -> tuple:
    """
    Args:
        bio: instancia de BioExplorer (necesita la fuente ncbi)

    Returns:
        (Grafo, avisos)
    """
    conectores = {c.nombre: c for c in bio.conectores}
    resultado = await bio.buscar_gen(consulta, especie, limite)
    avisos = resultado.avisos + [f"{f}: {e}" for f, e in resultado.errores.items()]
    grafo = Grafo()
    if not resultado.entidades:
        avisos.append(f"No se encontraron genes para {consulta}")
    for gen in resultado.entidades:  # de a uno: memoria y carga acotadas
        try:
            await agregar_gen(grafo, conectores["ncbi"], gen)
            if "uniprot" in conectores:
                await agregar_uniprot(grafo, conectores["uniprot"], gen)
        except Exception as error:
            avisos.append(f"{gen.simbolo or gen.id}: {type(error).__name__}: {error}")
    return grafo, avisos
