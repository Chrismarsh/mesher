"""Track the projected DEM independently of mesh and parameter reuse."""

import json
import os

from osgeo import gdal

from . import mpi_resume


def _files(paths):
    """Include GDAL sidecars, nested VRT sources and cutline components.

    A timestamp check avoids reading the entire DEM on a parameter-only run.
    Include ctime so a replacement with a preserved mtime still invalidates
    the warp. Virtual datasets without local metadata always get a new warp.
    """
    try:
        files = mpi_resume.input_files(paths)
        if any(stamp is None for stamp in files.values()):
            return None
        for name, stamp in files.items():
            stamp.append(os.stat(name).st_ctime_ns)
        return files
    except (OSError, ValueError, RuntimeError):
        return None


def recipe(dem, cutline, extent, wkt, fill, smooth, iterations, scale):
    """Key only inputs that influence the projected and smoothed samples."""
    paths = [dem] + ([cutline] if cutline else [])
    sources = _files(paths)
    if sources is None:
        return None
    return dict(version=1, gdal=gdal.VersionInfo(), paths=list(map(os.path.realpath, paths)),
                sources=sources, extent=None if extent is None else list(map(float, extent)),
                projection=wkt, fill=bool(fill),
                smoothing=[int(iterations), float(scale)] if smooth else None)


def reusable(marker, key, outputs):
    if key is None:
        return False
    try:
        saved = json.loads(marker.read_text())
    except (OSError, ValueError):
        return False
    if not isinstance(saved, dict) or saved.get('recipe') != key:
        return False
    # Check both grids. With smoothing, the initial cell area still determines
    # the default min_area, while the final grid supplies the vertex heights.
    return bool(saved.get('outputs')) and saved['outputs'] == _files(outputs)


def publish(marker, key, outputs):
    """The marker is written only once every required raster can be opened."""
    if key is not None:
        files = _files(outputs)
        if files is not None:
            mpi_resume.write_marker(marker, dict(recipe=key, outputs=files))
