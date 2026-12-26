"""
Registro de conectores.

Para sumar una base (FlyBase, miRBase, Gusanomics...) alcanza con crear la clase
y decorarla con @registrar_fuente: los buscadores la descubren solos.
"""

FUENTES: dict = {}


def registrar_fuente(clase):
    """Decorador que agrega un conector al registro según su `nombre`."""
    if clase.nombre in FUENTES:
        raise ValueError(f"Fuente duplicada: {clase.nombre}")
    FUENTES[clase.nombre] = clase
    return clase
