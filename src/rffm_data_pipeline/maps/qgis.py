"""Run QGIS processing algorithms: headless through ``qgis_process``, or in-process.

The command line runs inside the official QGIS Docker image (see ``docker/Dockerfile``),
where ``qgis_process`` provides the GRASS, GDAL and QGIS native providers; parameters go
as JSON on stdin and results come back as JSON (:class:`QgisProcess`). Inside QGIS
itself, the ``rffm`` processing provider runs the same steps with
:class:`QgisInProcess`, which calls ``processing.run`` as child algorithms.
"""

from __future__ import annotations

import json
import logging
import os
import shutil
import subprocess
from collections.abc import Mapping
from typing import Any, Protocol

log = logging.getLogger(__name__)

PROVIDER_PLUGINS = ("grassprovider", "gdalprovider", "qgisprovider")


class QgisProcessError(RuntimeError):
    """``qgis_process`` is missing or an algorithm failed."""


class Runner(Protocol):
    """Runs a processing algorithm by id and returns its outputs."""

    def run(self, algorithm: str, params: Mapping[str, Any]) -> dict[str, Any]: ...

    def version(self) -> str: ...


class QgisProcess:
    """Thin wrapper around the ``qgis_process`` command-line tool."""

    def __init__(self, executable: str | None = None, timeout: float | None = None) -> None:
        self.executable = executable or os.environ.get("QGIS_PROCESS", "qgis_process")
        self.timeout = timeout
        self._env = dict(os.environ)
        self._env.setdefault("QT_QPA_PLATFORM", "offscreen")
        self._plugins_checked = False

    def available(self) -> bool:
        return shutil.which(self.executable) is not None

    def _call(self, args: list[str], stdin: str | None = None) -> subprocess.CompletedProcess:
        if not self.available():
            raise QgisProcessError(
                f"'{self.executable}' not found: run the map preparation in the QGIS "
                "Docker image (docker/Dockerfile) or set QGIS_PROCESS"
            )
        return subprocess.run(
            [self.executable, *args],
            input=stdin,
            capture_output=True,
            text=True,
            env=self._env,
            timeout=self.timeout,
            check=False,
        )

    def ensure_providers(self) -> None:
        """Enable the GRASS, GDAL and QGIS providers once (they ship disabled)."""
        if self._plugins_checked:
            return
        for plugin in PROVIDER_PLUGINS:
            self._call(["plugins", "enable", plugin])
        self._plugins_checked = True

    def version(self) -> str:
        out = self._call(["--version"])
        return out.stdout.splitlines()[0] if out.stdout else ""

    def run(self, algorithm: str, params: Mapping[str, Any]) -> dict[str, Any]:
        """Run ``algorithm`` with ``params`` and return its outputs."""
        self.ensure_providers()
        payload = json.dumps({"inputs": {k: _jsonable(v) for k, v in params.items()}})
        log.info("qgis_process run %s", algorithm)
        log.debug("  %s", payload)
        proc = self._call(["--json", "run", algorithm, "-"], stdin=payload)
        if proc.returncode != 0:
            tail = "\n".join((proc.stderr or proc.stdout).strip().splitlines()[-25:])
            raise QgisProcessError(f"{algorithm} failed (exit {proc.returncode}):\n{tail}")
        try:
            start = proc.stdout.index("{")
            result = json.loads(proc.stdout[start:])
        except ValueError as exc:
            raise QgisProcessError(f"{algorithm}: unreadable output: {proc.stdout[-500:]}") from exc
        return result.get("results", {})


def _jsonable(value: Any) -> Any:
    if isinstance(value, os.PathLike):
        return os.fspath(value)
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    return value


class QgisInProcess:
    """Run algorithms inside a running QGIS (Desktop, ``qgis_process`` or a script).

    ``context`` and ``feedback`` are those of the calling algorithm, so child steps report
    progress and honour cancelling; without them, fresh ones are made.
    """

    def __init__(self, context: Any = None, feedback: Any = None) -> None:
        self.context = context
        self.feedback = feedback

    def run(self, algorithm: str, params: Mapping[str, Any]) -> dict[str, Any]:
        import processing
        from qgis.core import QgsProcessingContext, QgsProcessingException

        context = self.context if self.context is not None else QgsProcessingContext()
        inputs = {k: _jsonable(v) for k, v in params.items()}
        log.info("processing.run %s", algorithm)
        try:
            return processing.run(
                algorithm,
                inputs,
                context=context,
                feedback=self.feedback,
                is_child_algorithm=True,
            )
        except QgsProcessingException as exc:
            raise QgisProcessError(f"{algorithm} failed: {exc}") from exc

    def version(self) -> str:
        from qgis.core import Qgis

        return f"QGIS {Qgis.version()} (in-process)"
