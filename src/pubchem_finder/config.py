"""Where pubchem-finder keeps its data.

The data directory defaults to the platform's user data directory
(``~/.local/share/pubchem-finder`` on Linux, ``~/Library/Application Support/
pubchem-finder`` on macOS, ``%LOCALAPPDATA%\\pubchem-finder`` on Windows) and can
be overridden with ``PUBCHEM_FINDER_HOME`` or an explicit path.
"""

import math
import os
from pathlib import Path

from platformdirs import user_data_dir

from .core.exceptions import PubChemFinderError

HOME_ENV = "PUBCHEM_FINDER_HOME"
INDEX_MODE_ENV = "PUBCHEM_FINDER_INDEX_MODE"
CACHE_ENV = "PUBCHEM_FINDER_CACHE"
CACHE_MAX_MB_ENV = "PUBCHEM_FINDER_CACHE_MAX_MB"
DEMO_ENV = "PUBCHEM_FINDER_DEMO"


def resolve_home(explicit: Path | str | None = None) -> Path:
    """Return the data directory: explicit path, then ``$PUBCHEM_FINDER_HOME``,
    then the platform default. Relative paths use the process working directory.
    The directory is not created."""
    if explicit is not None and not str(explicit).strip():
        explicit = None  # an empty path would otherwise resolve to the CWD
    value = explicit if explicit is not None else os.environ.get(HOME_ENV)
    if not value:
        return default_home()
    return Path(value).expanduser().resolve()


def relative_home_warning(value: Path | str | None) -> str | None:
    """A diagnostic for launchers using a relative data directory, without output."""
    if value is None or not str(value):
        return None
    path = Path(value).expanduser()
    if path.is_absolute():
        return None
    return (
        f"The relative data directory {str(value)!r} resolves to {path.resolve()} "
        "against the process working directory. Use an absolute path for "
        "--home or PUBCHEM_FINDER_HOME, especially in an MCP client."
    )


def default_home() -> Path:
    """The platform's user data directory for pubchem-finder."""
    return Path(user_data_dir("pubchem-finder", appauthor=False))


def cache_enabled() -> bool:
    """The PubChem response cache is on unless ``PUBCHEM_FINDER_CACHE`` is 0/false/off."""
    return _flag(CACHE_ENV)


def demo_enabled() -> bool:
    """Local searches fall back to the built-in demo index when no PubChem index is
    built, unless ``PUBCHEM_FINDER_DEMO`` is 0/false/off."""
    return _flag(DEMO_ENV)


def _flag(name: str) -> bool:
    return os.environ.get(name, "1").strip().lower() not in {"0", "false", "no", "off"}


def cache_path(home: Path | str | None = None) -> Path:
    """Location of the PubChem response cache inside the data directory."""
    return resolve_home(home) / "cache" / "pubchem-http.sqlite"


def cache_max_bytes() -> float:
    """The response cache's size limit in bytes (default 256 MB), set in megabytes
    with ``PUBCHEM_FINDER_CACHE_MAX_MB``. ``inf`` means no limit; an unreadable
    or negative value falls back to the default."""
    from .data.cache import DEFAULT_MAX_BYTES

    raw = os.environ.get(CACHE_MAX_MB_ENV)
    if raw is None:
        return DEFAULT_MAX_BYTES
    try:
        mb = float(raw)
    except ValueError:
        return DEFAULT_MAX_BYTES
    if math.isnan(mb) or mb < 0:
        return DEFAULT_MAX_BYTES
    if math.isinf(mb):
        return math.inf  # "no limit"; keep as a float so nothing overflows
    return round(mb * 1_000_000)


def data_dir_error(exc: OSError, home: Path | str | None = None) -> PubChemFinderError:
    """A clear error for a data directory that cannot be created, naming the path
    and, when that path is the one ``PUBCHEM_FINDER_HOME`` sets, the setting."""
    resolved = resolve_home(home)
    env = os.environ.get(HOME_ENV)
    # Name the variable only when the failed directory is the one it points to,
    # not merely because it happens to be set (an explicit --home can override it).
    from_env = bool(env and resolved == Path(env).expanduser().resolve())
    via = f" (from ${HOME_ENV})" if from_env else ""
    return PubChemFinderError(
        f"cannot create the data directory {resolved}{via}: {exc.strerror or exc}"
    )
