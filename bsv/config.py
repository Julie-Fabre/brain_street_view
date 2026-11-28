"""Session-wide default paths, so they do not have to be passed to every call."""
import os

_paths = {'atlas': None, 'cache': None}

_ENV_VARS = {
    'atlas': ('BSV_ATLAS_PATH', 'ALLEN_ATLAS_PATH'),
    'cache': ('BSV_CACHE_PATH', 'BSV_SAVE_LOCATION'),
}
_DEFAULT_CACHE = os.path.join('~', '.brain_street_view', 'cache')


def set_paths(atlas=None, cache=None):
    """Set the default atlas and cache folders for this Python session.

    Parameters
    ----------
    atlas : str, optional
        Allen CCF atlas directory (the atlas files are downloaded there on
        first use if missing).
    cache : str, optional
        Directory where downloaded experiments are cached.

    Returns
    -------
    dict
        The paths now in effect (see :func:`get_paths`).

    Notes
    -----
    The environment variables ``BSV_ATLAS_PATH`` and ``BSV_CACHE_PATH`` are
    used when a path has not been set here, which makes the setting permanent
    across sessions.
    """
    if atlas is not None:
        _paths['atlas'] = os.path.expanduser(str(atlas))
    if cache is not None:
        _paths['cache'] = os.path.expanduser(str(cache))
    return get_paths()


def get_paths():
    """Return the default paths in effect as ``{'atlas': ..., 'cache': ...}``.

    A value is ``None`` when it has been set neither with :func:`set_paths`
    nor through an environment variable (the cache then falls back to
    ``~/.brain_street_view/cache``).
    """
    return {key: _lookup(key) for key in _paths}


def _lookup(key):
    if _paths[key]:
        return _paths[key]
    for var in _ENV_VARS[key]:
        if os.environ.get(var):
            return os.path.expanduser(os.environ[var])
    return None


def resolve_atlas_path(atlas=None):
    """Return *atlas* if given, else the configured default; raise if neither."""
    path = os.path.expanduser(str(atlas)) if atlas else _lookup('atlas')
    if not path:
        raise ValueError(
            "No atlas path set. Call bsv.set_paths(atlas='/path/to/allenCCF'), "
            "set the BSV_ATLAS_PATH environment variable, or pass atlas=...")
    return path


def resolve_cache_path(cache=None):
    """Return *cache* if given, else the configured default, else ``~/.brain_street_view/cache``."""
    path = os.path.expanduser(str(cache)) if cache else _lookup('cache')
    return path or os.path.expanduser(_DEFAULT_CACHE)
