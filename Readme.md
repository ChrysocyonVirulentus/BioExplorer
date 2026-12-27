# BioExplorer

Consultas simultáneas a bases de datos biológicas.

## Instalación (dentro del entorno virtual)

    pip install -e ".[pruebas]"
    python -m pytest pruebas

## Uso

    bioexplorer buscar fry.L -e x_laevis
    bioexplorer buscar fry.L fry.S -e x_laevis --limite 5
    bioexplorer corregir "xenopus laevs"

Genera entidades, características e identificadores en .csv y .tsv.
Los registros equivalentes comparten la columna `grupo`; no se borra ninguno.

## Flujo gen -> transcrito -> proteína

    bioexplorer flujo gba-1 -e c_elegans

Genera características genéticas (posición, hebra, exones), alias, relaciones y
dominios (.csv y .tsv) y secuencias de genes, transcritos, CDS y proteínas (.fasta).

`flujo` muestra el árbol en la terminal y guarda `_grafo.json` para la web.
Con `--completo` suma UniRef, coordenadas, ortólogos/homeólogos y PubMed.

## Secuencias

    bioexplorer tablas
    bioexplorer secuencia ATGAAA -o traducir --taxon 6239
