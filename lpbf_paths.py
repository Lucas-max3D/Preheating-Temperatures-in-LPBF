"""Where the data lives.

Every app and script in this repository asks this module, so there is one place to
point at a dataset and no absolute path anywhere else. Each location can be overridden
by an environment variable, and each falls back to a directory inside the repository.

    LPBF_DATA    the master recordings and their sidecar files
                 default: <repo>/data/masters
    LPBF_SIM     the Abaqus runs, one directory per condition
                 default: <repo>/data/simulations
    LPBF_FAMILY  further layers of the same builds, if you have them
                 default: unset; the apps then offer the master files only
    LPBF_CALIB   the count-to-temperature tables
                 default: <repo>/calibration
    LPBF_CACHE   where converted simulation fields are cached (large, write-heavy)
                 default: %LOCALAPPDATA%\\LpbfPreheatCache, or ~/.cache/lpbf-preheat

The recordings themselves are not in this repository — they are far too large. Fetch
them from the Zenodo deposit named in the top-level README and unpack them into
LPBF_DATA, beside the sidecar files already there. Nothing here ever writes to
LPBF_DATA or LPBF_SIM except the apps' own result files, which land beside the
recording they describe.
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def _dir(env, *default):
    v = os.environ.get(env)
    return v if v else os.path.join(HERE, *default)


def _cache():
    v = os.environ.get("LPBF_CACHE")
    if v:
        return v
    local = os.environ.get("LOCALAPPDATA")
    if local:
        return os.path.join(local, "LpbfPreheatCache")
    return os.path.join(os.path.expanduser("~"), ".cache", "lpbf-preheat")


DATA_DIR = _dir("LPBF_DATA", "data", "masters")
SIM_DIR = _dir("LPBF_SIM", "data", "simulations")
FAMILY_DIR = os.environ.get("LPBF_FAMILY", "")
CALIB_DIR = _dir("LPBF_CALIB", "calibration")
CACHE_DIR = _cache()
ANALYSIS_DIR = _dir("LPBF_ANALYSIS", "data", "analysis")


def add_repo_to_path():
    """Let a script in a subdirectory import this module and its siblings."""
    _share()
    return HERE


def _share():
    """Put the repository's own importable directories on sys.path.

    The modules are shared across the tree — the pre-heat viewer reads simulation runs
    through `analysis/simset.py`, and the analysis scripts reuse the tracker's readers
    through `apps/tracker/app.py` — so importing this module makes all of them findable
    wherever the script that imported it happens to sit. A script's own directory still
    takes priority, as Python always gives it.
    """
    import sys
    for d in (HERE, os.path.join(HERE, "analysis"), os.path.join(HERE, "apps", "tracker")):
        if os.path.isdir(d) and d not in sys.path:
            sys.path.append(d)


_share()


if __name__ == "__main__":
    for k in ("DATA_DIR", "SIM_DIR", "FAMILY_DIR", "CALIB_DIR", "CACHE_DIR",
              "ANALYSIS_DIR"):
        v = globals()[k]
        print("%-12s %s%s" % (k, v or "(unset)",
                              "" if not v or os.path.isdir(v) else "   [missing]"))
