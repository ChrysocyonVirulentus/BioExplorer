"""
Lectura de registros GenBank/GenPept.

Se pide la REGIÓN del gen una sola vez: trae mRNA, CDS, exones, locus_tag
(ej.: CELE_C33C12.3) y cruces (GeneID, WormBase, Xenbase).
"""

import re
from io import StringIO

from Bio import SeqIO

TIPOS_ARN = ("mRNA", "tRNA", "rRNA", "ncRNA", "misc_RNA", "precursor_RNA")


def _uno(rasgo, clave, defecto=""):
    return rasgo.qualifiers.get(clave, [defecto])[0]


def leer_region(texto: str, id_gen: str, inicio: int, fin: int, hebra: str) -> dict:
    """
    Args:
        texto: GenBank de la región, pedido en la orientación del gen
        id_gen: GeneID; se descartan los genes vecinos que caen en la región
        inicio, fin, hebra: posición del gen en el cromosoma (base 1)

    Returns:
        dict con datos de fuente, del gen, lista de arn y lista de cds.
        Las coordenadas de exones son genómicas.
    """
    registro = SeqIO.read(StringIO(texto), "genbank")

    def genomicas(rasgo):
        tramos = []
        for p in rasgo.location.parts:
            a, b = int(p.start) + 1, int(p.end)
            tramos.append((inicio + a - 1, inicio + b - 1) if hebra == "+"
                          else (fin - b + 1, fin - a + 1))
        return sorted(tramos)

    datos = {"fuente": {}, "gen": {}, "arn": [], "cds": [],
             "secuencia": str(registro.seq)}
    for rasgo in registro.features:
        if rasgo.type == "source":
            datos["fuente"] = {k: _uno(rasgo, k) for k in
                               ("organism", "strain", "chromosome", "mol_type")}
            continue
        cruces = rasgo.qualifiers.get("db_xref", [])
        if f"GeneID:{id_gen}" not in cruces:
            continue
        comun = {"cruces": [tuple(c.split(":", 1)) for c in cruces],
                 "locus_tag": _uno(rasgo, "locus_tag"), "simbolo": _uno(rasgo, "gene"),
                 "producto": _uno(rasgo, "product")}
        if rasgo.type == "gene":
            datos["gen"] = comun
        elif rasgo.type in TIPOS_ARN:
            exones = genomicas(rasgo)
            datos["arn"].append({**comun, "tipo": rasgo.type, "exones": exones,
                                 "id": _uno(rasgo, "transcript_id")
                                 or f"{rasgo.type}_{id_gen}_{exones[0][0]}"})
        elif rasgo.type == "CDS" and _uno(rasgo, "protein_id"):
            datos["cds"].append({**comun, "id": _uno(rasgo, "protein_id"),
                                 "exones": genomicas(rasgo),
                                 "secuencia": str(rasgo.extract(registro.seq)),
                                 "tabla": int(_uno(rasgo, "transl_table", "1")),
                                 "inicio_codon": int(_uno(rasgo, "codon_start", "1")),
                                 "traduccion": _uno(rasgo, "translation")})
    return datos


def leer_proteinas(texto: str) -> dict:
    """
    GenPept de una o varias proteínas.

    Returns:
        {id: {"secuencia", "codificada_por", "regiones"}}; `codificada_por`
        sale de /coded_by y une cada proteína con SU transcrito.
    """
    salida = {}
    for registro in SeqIO.parse(StringIO(texto), "genbank"):
        datos = {"secuencia": str(registro.seq), "codificada_por": None, "regiones": []}
        for rasgo in registro.features:
            if rasgo.type == "CDS" and (origen := _uno(rasgo, "coded_by")):
                if m := re.search(r"[A-Z]{2}_?\d+(\.\d+)?", origen):
                    datos["codificada_por"] = m[0]
            elif rasgo.type in ("Region", "Site"):
                datos["regiones"].append({
                    "tipo": rasgo.type,
                    "nombre": _uno(rasgo, "region_name") or _uno(rasgo, "site_type"),
                    "inicio": int(rasgo.location.start) + 1, "fin": int(rasgo.location.end),
                    "descripcion": _uno(rasgo, "note"),
                    "cruces": ";".join(rasgo.qualifiers.get("db_xref", []))})
        salida[registro.id] = datos
    return salida
