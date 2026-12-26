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
