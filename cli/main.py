"""Línea de comandos de BioExplorer."""

import asyncio

import click

from nucleo import BioExplorer
from nucleo.entidades.genomica.Secuencia import Secuencia
from nucleo.grafo.FlujoInformacion import construir
from nucleo.utiles.ExportarFlujo import exportar_flujo
from nucleo.utiles.Exportar import exportar


@click.group()
def cli():
    """Consultas a bases de datos biológicas."""


@cli.command()
@click.argument("consultas", nargs=-1, required=True)
@click.option("--especie", "-e", help="x_laevis, x_tropicalis, c_elegans, humano o un taxID")
@click.option("--limite", "-l", type=click.IntRange(min=1),
              help="Máximo por fuente y entidad (sin esto: todos, hasta 500)")
@click.option("--salida", "-s", default="resultados", help="Carpeta de salida")
def buscar(consultas, especie, limite, salida):
    """Busca uno o varios IDs, símbolos o sinónimos."""
    async def tarea():
        async with BioExplorer() as bio:
            n = 0
            async for r in bio.buscar_lote(list(consultas), especie, limite):
                n += 1
                nombre = f"busqueda_{n}_" + "".join(c if c.isalnum() else "_" for c in r.consulta)[:40]
                click.echo(f"{r.consulta}: {len(r.entidades)} registros")
                for aviso in r.avisos:
                    click.echo(f"  Aviso: {aviso}")
                for fuente, error in r.errores.items():
                    click.echo(f"  Error en {fuente}: {error}")
                for ruta in exportar(r, salida, nombre):
                    click.echo(f"  Generado: {ruta}")
    asyncio.run(tarea())


@cli.command()
@click.argument("consulta")
@click.option("--especie", "-e", help="Especie o taxID")
@click.option("--limite", "-l", type=click.IntRange(min=1), default=5,
              show_default=True, help="Máximo de genes a procesar")
@click.option("--salida", "-s", default="resultados", help="Carpeta de salida")
@click.option("--completo", is_flag=True,
              help="Suma UniRef, coordenadas, ortólogos/homeólogos y PubMed")
def flujo(consulta, especie, limite, salida, completo):
    """Gen -> transcrito -> proteína, con secuencias y posición genómica."""
    async def tarea():
        async with BioExplorer() as bio:
            resultado = await construir(bio, consulta, especie, limite, completo)
        click.echo(resultado.arbol())
        for aviso in resultado.avisos:
            click.echo(f"Aviso: {aviso}")
        nombre = "flujo_" + "".join(c if c.isalnum() else "_" for c in consulta)[:40]
        for ruta in exportar_flujo(resultado, salida, nombre):
            click.echo(f"Generado: {ruta}")
    asyncio.run(tarea())


@cli.command()
@click.argument("termino")
def corregir(termino):
    """Sugerencia ortográfica de NCBI (ESpell)."""
    async def tarea():
        async with BioExplorer(fuentes=["ncbi"]) as bio:
            click.echo(await bio.conectores[0].espell(termino) or "Sin sugerencias")
    asyncio.run(tarea())


@cli.command()
def tablas():
    """Lista los códigos genéticos de BioPython."""
    for numero, nombre in Secuencia.tablas_disponibles().items():
        click.echo(f"{numero}\t{nombre}")


@cli.command()
@click.argument("secuencia")
@click.option("--operacion", "-o", required=True, type=click.Choice(
    ["complemento", "reversa_complementaria", "transcribir", "traducir"]))
@click.option("--tabla", "-t", type=int, help="Código genético (ver `tablas`)")
@click.option("--taxon", type=int, help="Toma el código del organismo desde NCBI")
@click.option("--mitocondrial", is_flag=True)
def secuencia(secuencia, operacion, tabla, taxon, mitocondrial):
    """Herramientas manuales sobre una secuencia."""
    async def codigo():
        async with BioExplorer(fuentes=["ncbi"]) as bio:
            return await bio.conectores[0].codigo_genetico(taxon)

    s = Secuencia("".join(secuencia.split()))
    if operacion != "traducir":
        click.echo(getattr(s, operacion)().texto)
        return
    if tabla is None:
        if taxon is None:
            raise click.UsageError("Para traducir indique --tabla o --taxon")
        tabla = asyncio.run(codigo())["mitocondrial" if mitocondrial else "nuclear"]
    if tabla not in Secuencia.tablas_disponibles():
        raise click.UsageError(f"Tabla no disponible: {tabla}")
    click.echo(s.traducir(tabla).texto)


if __name__ == "__main__":
    cli()
