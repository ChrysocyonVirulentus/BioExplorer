"""
Clase base de los conectores: HTTP asíncrono, límite de llamadas, reintentos y
caché en disco (cada consulta se descarga una sola vez y luego se lee de caché).
"""

import asyncio
import hashlib
import json
import threading
import time
from pathlib import Path
from typing import Optional

import httpx


class ErrorFuente(Exception):
    """Fallo al consultar o interpretar una fuente."""


class Conector:
    """
    Clase base de conectores.

    Atributos de clase:
        nombre: identificador de la fuente
        entidades: qué puede buscar ("gen", "transcrito", "proteina")
        taxones: especies cubiertas; None significa sin límite
        por_segundo: máximo de llamadas por segundo
    """
    nombre = "conector_base"
    entidades: tuple = ()
    taxones: Optional[tuple] = None
    por_segundo = 3.0
    # Compartido por todas las instancias: {fuente: próximo turno libre}
    _turnos: dict = {}
    _candado = threading.Lock()
    max_seguro = 500  # tope por fuente cuando no se pide límite

    def __init__(self, cliente: httpx.AsyncClient, carpeta_cache: Optional[Path] = None,
                 dias_cache: float = 7):
        self.cliente = cliente
        self.carpeta_cache = Path(carpeta_cache) if carpeta_cache else None
        self.dias_cache = dias_cache

    def cubre(self, entidad: str, taxon_id: Optional[int]) -> bool:
        """
        Indica si la fuente sirve para esa entidad y especie.

        Nota: con `taxones` definidos se compara el taxID exacto (sin subárbol).
        """
        sirve_taxon = self.taxones is None or taxon_id in self.taxones
        return entidad in self.entidades and sirve_taxon

    async def buscar(self, entidad: str, consulta: str, taxon_id: Optional[int],
                     limite: Optional[int]) -> tuple:
        """
        Args:
            entidad: "gen", "transcrito" o "proteina"
            consulta: ID, símbolo o sinónimo
            taxon_id: NCBI taxID o None
            limite: máximo de registros; None trae todos hasta max_seguro

        Returns:
            (lista de entidades, total disponible en la fuente)
        """
        raise NotImplementedError("Subclases deben implementar buscar")

    async def _esperar_turno(self):
        """Pausa entre llamadas (como time.sleep, pero sin bloquear a las demás tareas)."""
        with self._candado:
            turno = max(time.monotonic(), self._turnos.get(self.nombre, 0.0))
            self._turnos[self.nombre] = turno + 1 / self.por_segundo
        await asyncio.sleep(max(0.0, turno - time.monotonic()))

    async def _pedir(self, url: str, parametros: Optional[dict] = None,
                     formato: str = "json", metodo: str = "GET", cachear: bool = True) -> tuple:
        """
        Petición con caché, límite de frecuencia y hasta 3 intentos.

        Args:
            formato: "json" o "text"
            metodo: "GET" o "POST" (para listas largas de IDs)

        Returns:
            (contenido, cabeceras útiles: version, total, siguiente)
        """
        # La API key y el email no forman parte de la clave de caché
        visibles = {k: v for k, v in (parametros or {}).items() if k not in ("api_key", "email")}
        ruta = None
        if self.carpeta_cache and cachear:
            clave = json.dumps([url, visibles, formato, metodo], sort_keys=True)
            ruta = (self.carpeta_cache / "v2" / self.nombre /
                    f"{hashlib.sha256(clave.encode()).hexdigest()}.json")
            if ruta.exists() and time.time() - ruta.stat().st_mtime < self.dias_cache * 86400:
                guardado = json.loads(ruta.read_text(encoding="utf-8"))
                return guardado["datos"], guardado["cabeceras"]

        envio = {"data" if metodo == "POST" else "params": parametros}
        for intento in range(3):
            await self._esperar_turno()
            try:
                respuesta = await self.cliente.request(metodo, url, **envio)
                if respuesta.status_code == 429 or respuesta.status_code >= 500:
                    raise httpx.TransportError(f"HTTP {respuesta.status_code}")
                respuesta.raise_for_status()
                datos = respuesta.json() if formato == "json" else respuesta.text
                break
            except httpx.TransportError as error:
                if intento == 2:
                    raise ErrorFuente(f"{self.nombre} no responde: {error}") from error
                await asyncio.sleep(2 ** intento)
            except (httpx.HTTPStatusError, ValueError) as error:
                raise ErrorFuente(f"{self.nombre}: respuesta inválida ({error})") from error

        cabeceras = {
            "version": respuesta.headers.get("x-uniprot-release"),
            "total": respuesta.headers.get("x-total-results"),
            "siguiente": respuesta.links.get("next", {}).get("url"),
        }
        if ruta:
            ruta.parent.mkdir(parents=True, exist_ok=True)
            ruta.write_text(json.dumps({"datos": datos, "cabeceras": cabeceras}), encoding="utf-8")
        return datos, cabeceras
