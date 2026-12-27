"""
Extrae de una entrada UniProtKB (la misma respuesta de la búsqueda, sin más
peticiones): GO, localización, PTM, keywords, PDB, familias/dominios cruzados,
ortología (grupos) y publicaciones.

Cada anotación es {"categoria", "id", "valor", "detalle"}.
"""

FAMILIAS = {"Pfam", "PRINTS", "InterPro", "SMART", "PROSITE", "SUPFAM", "Gene3D",
            "PANTHER", "CDD"}
GRUPOS_ORTOLOGIA = {"OrthoDB", "OMA", "eggNOG", "OrthoInspector", "TreeFam", "HOGENOM"}
RASGOS_PTM = {"Initiator methionine", "Signal", "Transit peptide", "Propeptide", "Chain",
              "Peptide", "Modified residue", "Lipidation", "Glycosylation",
              "Disulfide bond", "Cross-link"}


def _a(categoria, id="", valor="", detalle=""):
    return {"categoria": categoria, "id": id, "valor": valor, "detalle": detalle}


def anotar(registro: dict) -> list:
    salida = []
    for x in registro.get("uniProtKBCrossReferences", []):
        base = x.get("database")
        p = {d["key"]: d["value"] for d in x.get("properties", [])}
        if base == "GO":
            salida.append(_a("go", x["id"], p.get("GoTerm", ""), p.get("GoEvidenceType", "")))
        elif base == "PDB":
            salida.append(_a("pdb", x["id"], p.get("Method", ""),
                             f"{p.get('Resolution', '')} {p.get('Chains', '')}".strip()))
        elif base in FAMILIAS:
            salida.append(_a("familia_dominio", x["id"], p.get("EntryName", ""), base))
        elif base in GRUPOS_ORTOLOGIA:
            salida.append(_a("grupo_ortologia", x["id"], base))
    for c in registro.get("comments", []):
        if c.get("commentType") == "SUBCELLULAR LOCATION":
            salida += [_a("localizacion", s["location"].get("id", ""), s["location"]["value"])
                       for s in c.get("subcellularLocations", []) if "location" in s]
        elif c.get("commentType") in ("PTM", "FUNCTION", "SIMILARITY"):
            salida += [_a(c["commentType"].lower(), valor=t["value"]) for t in c.get("texts", [])]
    for f in registro.get("features", []):
        if f["type"] in RASGOS_PTM:
            lugar = f["location"]
            salida.append(_a("procesamiento_ptm", "", f["type"],
                             f"{lugar['start'].get('value')}-{lugar['end'].get('value')} "
                             f"{f.get('description', '')}"))
    salida += [_a("keyword", k.get("id", ""), k["name"], k.get("category", ""))
               for k in registro.get("keywords", [])]
    for r in registro.get("references", []):
        cita = r.get("citation", {})
        ids = {c["database"]: c["id"] for c in cita.get("citationCrossReferences", [])}
        salida.append(_a("publicacion", ids.get("PubMed", ""), cita.get("title", ""),
                         f"{cita.get('journal', '')} {cita.get('publicationDate', '')} "
                         f"{ids.get('DOI', '')}".strip()))
    return salida
