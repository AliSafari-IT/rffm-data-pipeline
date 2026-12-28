"""The settings of a project: ``maps.toml`` with the choices of the website laid over it.

``maps.toml`` belongs to the person who wrote it and is never changed. What somebody chose
in a step on the website (``rffm-maps step``) is kept beside it in ``maps.choices.json``, as
``{"terrain.stream_threshold": 200, ...}``. Every command reads both, so they all work with
the same settings.
"""

from __future__ import annotations

import json
import tomllib
from pathlib import Path
from typing import Any

CONFIG_NAME = "maps.toml"
CHOICES_NAME = "maps.choices.json"


def toml_path(project: str | Path) -> Path:
    path = Path(project)
    return path / CONFIG_NAME if path.is_dir() else path


def read_project(path: str | Path) -> dict[str, Any]:
    """The settings as one dict. Raises FileNotFoundError or ``tomllib.TOMLDecodeError``."""
    path = Path(path)
    raw = tomllib.loads(path.read_text(encoding="utf-8"))
    for key, value in read_choices(path).items():
        put(raw, key, value)
    return raw


def read_choices(path: str | Path) -> dict[str, Any]:
    """The choices beside the settings file ``path``."""
    # Only maps.toml has them: another TOML file in the folder is another project.
    if Path(path).name != CONFIG_NAME:
        return {}
    file = Path(path).with_name(CHOICES_NAME)
    try:
        choices = json.loads(file.read_text(encoding="utf-8"))
    except FileNotFoundError:
        return {}
    except ValueError as exc:
        raise ValueError(f"{file} is damaged ({exc}); remove it to use maps.toml alone") from None
    if not isinstance(choices, dict):
        raise ValueError(f"{file} is damaged; remove it to use maps.toml alone")
    return choices


def write_choices(path: str | Path, choices: dict[str, Any]) -> None:
    file = Path(path).with_name(CHOICES_NAME)
    if choices:
        new = file.with_name(file.name + ".new")
        new.write_text(json.dumps(choices, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        new.replace(file)
    else:
        file.unlink(missing_ok=True)


def put(raw: dict[str, Any], key: str, value: Any) -> None:
    """Set ``section.key``; a number in the key counts the tables of an array from 0."""
    *path, last = key.split(".")
    here: Any = raw
    for n, part in enumerate(path):
        if isinstance(here, list):
            while len(here) <= int(part):
                here.append({})
            here = here[int(part)]
        else:
            follows = (path[n + 1 :] + [last])[0]
            here = here.setdefault(part, [] if follows.isdigit() else {})
    here[last] = value


def get(raw: dict[str, Any], key: str) -> Any:
    """The value of ``section.key``, or None."""
    here: Any = raw
    for part in key.split("."):
        if isinstance(here, list) and part.isdigit():
            here = here[int(part)] if int(part) < len(here) else None
        elif isinstance(here, dict):
            here = here.get(part)
        else:
            return None
    return here
