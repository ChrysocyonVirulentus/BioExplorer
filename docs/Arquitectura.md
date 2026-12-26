# Arquitectura

    cli/  web/          interfaces
    nucleo/BioExplorer  clase maestra
    nucleo/buscadores   un buscador por entidad
    nucleo/conectores   una clase por fuente (ncbi/Entrez.py: E-utilities)
    nucleo/entidades    modelos (genomica/: Gen, Genoma, Secuencia, Regulacion)
    nucleo/utiles       exportación y vínculo de identidades

## Sumar una fuente
Crear una clase que herede de `Conector`, definir `nombre`, `entidades`,
`taxones` y `buscar`, decorarla con `@registrar_fuente` e importarla en
`nucleo/BioExplorer.py`.

## C++ / Cython
No se usa por ahora: el tiempo se va en la red. `Gen.hpp` se tradujo a modelos
de Python; reconsiderar solo con un cuello de botella medido.
