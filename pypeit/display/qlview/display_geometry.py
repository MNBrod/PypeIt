"""
Map calibrations onto the quicklook viewer's display image.

Calibrations (e.g., slit traces and wavelength images) are in the frame of the
detector or mosaic they were reduced with, identified by its name (e.g.,
``DET01`` or ``MSC02``).  The display image is built by the spectrograph's
``qlview_display_image`` method, and the transforms returned by its
``qlview_display_transforms`` method map each detector or mosaic into it.  A
calibration directory may mix detectors and mosaics; for example, DEIMOS
calibrations reduced with ``detnum = 1, (2,6), (3,7), (4,8)`` hold ``DET01``,
``MSC02``, ``MSC03``, and ``MSC04`` files.

This module does not import ginga, so that it can be used and tested outside
the viewer.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Dict, Optional, Tuple

import numpy as np

from pypeit.calibframe import CalibFrame
from pypeit.core import transform
from pypeit.core.mosaic import build_image_mosaic
from pypeit.images.detector_container import DetectorContainer
from pypeit.images.mosaic import Mosaic
from pypeit.slittrace import SlitTraceSet
from pypeit.spectrographs.spectrograph import Spectrograph

logger = logging.getLogger(__name__)


def calib_detname(path: str | Path) -> str:
    """
    Return the detector or mosaic name from a calibration file name.

    Parameters
    ----------
    path : str or `Path`_
        Calibration file, named following the PypeIt convention (e.g.
        ``Slits_A_0_DET01.fits.gz``).

    Returns
    -------
    str
        The detector or mosaic name (e.g. ``'DET01'``).
    """
    calib_key = CalibFrame.parse_key_dir(str(path), from_filename=True)[0]
    return CalibFrame.parse_calib_key(calib_key)[2]


def load_slits(path: str | Path) -> Dict[str, SlitTraceSet]:
    """
    Load the slit traces in a calibration directory.

    Parameters
    ----------
    path : str or `Path`_
        Directory to search for ``Slits_*.fits*`` files; usually the
        ``Calibrations/`` directory of a reduction.

    Returns
    -------
    dict
        Mapping of detector or mosaic name (e.g. ``'DET01'``, ``'MSC02'``) to
        its :class:`~pypeit.slittrace.SlitTraceSet`, sorted by name.  Empty if
        there are no slit files.
    """
    slits = {}
    for slit_file in sorted(Path(path).glob('Slits_*.fits*')):
        slittrace = SlitTraceSet.from_file(slit_file)
        # The name recorded in the file is authoritative; the file name is a
        # fallback for files without it.
        detname = calib_detname(slit_file) if slittrace.detname is None else slittrace.detname
        slits[detname] = slittrace
    return dict(sorted(slits.items()))


def slit_key(detname: str, spat_id: int) -> str:
    """
    Return the key that identifies a slit in the viewer.

    SPAT_IDs are only unique within one detector or mosaic, so the key
    includes its name: e.g., ``'MSC03:S406'``.  The key is used for the slit
    overlay, the slit list, the reductions list, and the slit-name lookup.

    Parameters
    ----------
    detname : str
        Detector or mosaic name (e.g. ``'DET01'``, ``'MSC02'``).
    spat_id : int
        SPAT_ID of the slit in that detector or mosaic.

    Returns
    -------
    str
        The slit key, ``'<detname>:S<spat_id>'``.
    """
    return f'{detname}:S{int(spat_id)}'


def parse_slit_key(key: str) -> Tuple[str, int]:
    """
    Return the detector or mosaic name and the SPAT_ID from a slit key.

    This is the inverse of :func:`slit_key`.

    Parameters
    ----------
    key : str
        Slit key, e.g. ``'MSC03:S406'``.

    Returns
    -------
    tuple
        ``(detname, spat_id)``, e.g. ``('MSC03', 406)``.

    Raises
    ------
    ValueError
        Raised if *key* is not of the form ``'<detname>:S<spat_id>'``.
    """
    detname, sep, slit = key.partition(':')
    if sep != ':' or len(detname) == 0 or not slit.startswith('S') or not slit[1:].isdigit():
        raise ValueError(f'Invalid slit key {key!r}; expected <detname>:S<spat_id>.')
    return detname, int(slit[1:])


def to_display(
    tform: np.ndarray, spec: np.ndarray | float, spat: np.ndarray | float
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Map detector or mosaic pixel coordinates to the display image.

    Parameters
    ----------
    tform : `numpy.ndarray`_
        Transform for the detector or mosaic, from ``qlview_display_transforms``.
    spec, spat : array-like or float
        Spectral and spatial pixel coordinates in the detector or mosaic.

    Returns
    -------
    x, y : `numpy.ndarray`_
        Column and row in the display image, with the shape of the broadcast
        input coordinates.
    """
    spec, spat = np.broadcast_arrays(np.asarray(spec, dtype=float),
                                     np.asarray(spat, dtype=float))
    coo = transform.coordinate_transform_2d(np.column_stack((spec.ravel(), spat.ravel())), tform)
    return coo[:,1].reshape(spec.shape), coo[:,0].reshape(spec.shape)


def from_display(
    tform: np.ndarray, x: np.ndarray | float, y: np.ndarray | float
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Map display-image coordinates to detector or mosaic pixel coordinates.

    This is the inverse of :func:`to_display`.

    Parameters
    ----------
    tform : `numpy.ndarray`_
        Transform for the detector or mosaic, from ``qlview_display_transforms``.
    x, y : array-like or float
        Column and row in the display image.

    Returns
    -------
    spec, spat : `numpy.ndarray`_
        Spectral and spatial pixel coordinates in the detector or mosaic, with
        the shape of the broadcast input coordinates.
    """
    x, y = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(y, dtype=float))
    coo = transform.coordinate_transform_2d(np.column_stack((y.ravel(), x.ravel())), tform,
                                            inverse=True)
    return coo[:,0].reshape(x.shape), coo[:,1].reshape(x.shape)


def display_slits(
    slittracesets: Dict[str, SlitTraceSet], transforms: Dict[str, np.ndarray]
) -> Dict[str, SlitTraceSet]:
    """
    Select the slit traces that can be shown on the display image.

    Parameters
    ----------
    slittracesets : dict
        Slit traces keyed by detector or mosaic name; see :func:`load_slits`.
    transforms : dict
        Transforms from ``qlview_display_transforms``.

    Returns
    -------
    dict
        The entries of *slittracesets* with a transform.  A warning is logged
        for each one without.
    """
    shown = {}
    for detname, slits in slittracesets.items():
        if detname not in transforms:
            logger.warning(f'{detname} is not part of the display image; its slits are not shown.')
            continue
        shown[detname] = slits
    return shown


def slit_outline(
    slits: SlitTraceSet, tform: np.ndarray, index: int, sampling: int = 1
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Return the outline of one slit in display-image coordinates.

    The outline runs up the left edge and back down the right edge, using
    the initial edge traces (``left_init`` and ``right_init``).

    Parameters
    ----------
    slits : :class:`~pypeit.slittrace.SlitTraceSet`
        Slit traces.
    tform : `numpy.ndarray`_
        Transform for the detector or mosaic of *slits*.
    index : int
        Index of the slit in *slits*.
    sampling : int, optional
        Use every *sampling*-th spectral row.

    Returns
    -------
    x, y : `numpy.ndarray`_
        Columns and rows of the outline vertices in the display image.
    """
    spec = np.arange(slits.nspec)[::sampling]
    spat = np.concatenate((slits.left_init[::sampling,index],
                           slits.right_init[::sampling,index][::-1]))
    return to_display(tform, np.concatenate((spec, spec[::-1])), spat)


def find_slit(
    slittracesets: Dict[str, SlitTraceSet], transforms: Dict[str, np.ndarray], x: float,
    y: float
) -> Optional[Tuple[str, int, float, float]]:
    """
    Find the slit that contains a display-image position.

    Parameters
    ----------
    slittracesets : dict
        Slit traces keyed by detector or mosaic name; see :func:`load_slits`.
    transforms : dict
        Transforms from ``qlview_display_transforms``.  Slit traces without a
        transform are ignored.
    x, y : float
        Column and row in the display image.

    Returns
    -------
    tuple or None
        ``(detname, index, spec, spat)``: the detector or mosaic name, the
        index of the slit in its :class:`~pypeit.slittrace.SlitTraceSet`, and
        the position in the frame of that detector or mosaic.  None if the
        position is not inside any slit (i.e., between its initial left and
        right edges).
    """
    for detname, slits in slittracesets.items():
        if slits is None or detname not in transforms:
            continue
        spec, spat = from_display(transforms[detname], x, y)
        spec, spat = float(spec), float(spat)
        row = int(np.round(spec))
        if row < 0 or row >= slits.nspec:
            continue
        inside = (slits.left_init[row] < spat) & (spat < slits.right_init[row])
        if np.any(inside):
            return detname, int(np.flatnonzero(inside)[0]), spec, spat
    return None


def manual_extract_det(spectrograph: Spectrograph, detname: str) -> str:
    """
    Return the detector identifier used in a manual-extraction string.

    Manual extraction apertures (``det:spat:spec:fwhm``; see
    :func:`~pypeit.core.parse.parse_image_location`) identify a single
    detector by its number and a mosaic by its tuple of detector numbers.

    Parameters
    ----------
    spectrograph : :class:`~pypeit.spectrographs.spectrograph.Spectrograph`
        Spectrograph of the data.
    detname : str
        Detector or mosaic name (e.g. ``'DET01'``, ``'MSC02'``).

    Returns
    -------
    str
        E.g. ``'1'`` for ``DET01`` or ``'(2,6)'`` for the DEIMOS ``MSC02``.
    """
    if detname.startswith(Mosaic.name_prefix):
        mosaic = spectrograph.allowed_mosaics[Mosaic.parse_name(detname) - 1]
        return '(' + ','.join(str(det) for det in mosaic) + ')'
    return str(DetectorContainer.parse_name(detname))


def place_in_display(
    image: np.ndarray, tform: np.ndarray, display: np.ndarray, order: int = 0
) -> None:
    """
    Resample a detector or mosaic image into the display image, in place.

    Only the part of *display* covered by *image* is computed and replaced.

    Parameters
    ----------
    image : `numpy.ndarray`_
        Image in the frame of a detector or mosaic.
    tform : `numpy.ndarray`_
        Transform for the detector or mosaic, from ``qlview_display_transforms``.
    display : `numpy.ndarray`_
        Display image to fill.  Pixels covered by *image* are replaced.
    order : int, optional
        Order of the interpolation; see
        :func:`~pypeit.core.mosaic.build_image_mosaic`.  The default (nearest
        pixel) copies *image* exactly when *tform* is an integer shift.
    """
    # Bounding box of the transformed image, limited to the display image
    nspec, nspat = image.shape
    corners = np.array([[-0.5, -0.5], [nspec - 0.5, -0.5], [nspec - 0.5, nspat - 0.5],
                        [-0.5, nspat - 0.5]])
    tc = transform.coordinate_transform_2d(corners, tform)
    lo = np.clip(np.floor(np.amin(tc, axis=0) + 0.5).astype(int), 0, display.shape)
    hi = np.clip(np.ceil(np.amax(tc, axis=0) - 0.5).astype(int) + 1, 0, display.shape)
    if np.any(hi <= lo):
        return

    # Resample into the bounding box only
    window = transform.affine_transform_series([dict(translation=(-lo[0], -lo[1]))]) @ tform
    data, _, npix, _ = build_image_mosaic(
        [image], [window], mosaic_shape=tuple(hi - lo), order=order
    )
    sub = display[lo[0]:hi[0],lo[1]:hi[1]]
    sub[npix > 0] = data[npix > 0]
