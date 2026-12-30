"""
Utilities for loading and assembling wavelength images from PypeIt calibration
files for display in the quicklook plugin.

The primary entry points are:

* :func:`find_triplets` — discover matching WaveCalib/Tilts/Slits file triplets
  in a Calibrations directory.
* :func:`build_waveimg_mosaic` — load or compute the wavelength image for
  each triplet (a single detector or a mosaic) and place them into a single
  array in the frame of the display image produced by the spectrograph's
  ``qlview_display_image`` method.
"""

from __future__ import annotations

import glob
import logging
import os
import re
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Dict, List, Optional, Tuple

import numpy as np

from .display_geometry import calib_detname, place_in_display, slit_key

logger = logging.getLogger(__name__)

# Type alias for a calibration triplet: (suffix, wv_file, tilt_file, slit_file)
Triplet = Tuple[str, str, str, str]


def _calib_suffix(filename: str) -> str:
    """Return the ``_{setup}_{calib_id}_{det}`` suffix from a calibration filename.

    Parameters
    ----------
    filename : str
        Basename or full path to a calibration file whose name begins with
        ``WaveCalib``, ``Tilts``, or ``Slits``.

    Returns
    -------
    str
        The suffix string (e.g. ``"_A_01_MSC01"``), or an empty string if the
        pattern is not found.
    """
    m = re.match(r'(?:WaveCalib|Tilts|Slits)(_[^.]+)', os.path.basename(filename))
    return m.group(1) if m else ""


def find_triplets(cal_path: str) -> List[Triplet]:
    """Find all matched WaveCalib/Tilts/Slits file triplets in *cal_path*.

    Parameters
    ----------
    cal_path : str
        Path to a ``Calibrations`` directory produced by ``run_pypeit``.

    Returns
    -------
    list of tuple
        Each element is ``(suffix, wv_file, tilt_file, slit_file)`` sorted by
        suffix so multi-MSC instruments are assembled in detector order.  Returns
        an empty list if no complete triplets are found.
    """
    wv_files   = sorted(glob.glob(os.path.join(cal_path, "WaveCalib_*.fits*")))
    tilt_files = sorted(glob.glob(os.path.join(cal_path, "Tilts_*.fits*")))
    slit_files = sorted(glob.glob(os.path.join(cal_path, "Slits_*.fits*")))

    tilt_by_suffix = {_calib_suffix(f): f for f in tilt_files}
    slit_by_suffix = {_calib_suffix(f): f for f in slit_files}

    triplets = sorted(
        [
            (sfx, wv_file, tilt_by_suffix[sfx], slit_by_suffix[sfx])
            for wv_file in wv_files
            if (sfx := _calib_suffix(wv_file)) in tilt_by_suffix
            and sfx in slit_by_suffix
        ],
        key=lambda t: t[0],
    )
    return triplets


def _build_one_mosaic(
    sfx: str,
    wv_file: str,
    tilt_file: str,
    slit_file: str,
    cal_path: str,
    log: Optional[logging.Logger] = None,
) -> Tuple[str, np.ndarray, list]:
    """Load or compute the wavelength image for a single mosaic.

    Checks for a pre-computed ``WaveImage{suffix}.fits`` file alongside the
    other calibration files.  If found it is loaded directly, which is much
    faster than rebuilding from WaveCalib + Tilts + Slits.  Falls back to
    computing on the fly when the file is absent.

    Parameters
    ----------
    sfx : str
        Calibration key suffix shared by all files in this triplet.
    wv_file : str
        Path to the ``WaveCalib`` FITS file.
    tilt_file : str
        Path to the ``Tilts`` FITS file.
    slit_file : str
        Path to the ``Slits`` FITS file.
    cal_path : str
        Calibrations directory; used to locate the pre-computed WaveImage file.
    log : logging.Logger, optional
        Logger instance.  Falls back to the module-level logger when omitted.

    Returns
    -------
    tuple
        ``(sfx, waveimg, rms_list)`` where *waveimg* is a float32 ndarray and
        *rms_list* is a list of ``(spat_id, rms_or_None)`` pairs.
    """
    from pypeit.wavecalib import WaveCalib
    from pypeit.wavetilts import WaveTilts
    from pypeit.slittrace import SlitTraceSet
    from astropy.io import fits as astropy_fits

    log = log or logger

    precomputed = os.path.join(cal_path, f"WaveImage{sfx}.fits")
    wvcalib = WaveCalib.from_file(wv_file)

    if os.path.exists(precomputed):
        log.info(f"Loading pre-computed wavelength image: {precomputed}")
        with astropy_fits.open(precomputed) as hdul:
            waveimg = hdul[0].data.astype(np.float32)
    else:
        log.info(f"No pre-computed wavelength image for {sfx}; building on the fly.")
        wavetilts = WaveTilts.from_file(tilt_file)
        slits = SlitTraceSet.from_file(slit_file)
        slitmask = slits.slit_img()
        tilts = wavetilts.fit2tiltimg(slitmask, flexure=wavetilts.spat_flexure)
        waveimg = wvcalib.build_waveimg(tilts, slits).astype(np.float32)

    rms_list = []
    if wvcalib.spat_ids is not None and wvcalib.wv_fits is not None:
        for spat_id, wvfit in zip(wvcalib.spat_ids, wvcalib.wv_fits):
            rms = None if (wvfit is None or wvfit.rms is None) else wvfit.rms
            rms_list.append((int(spat_id), rms))

    return sfx, waveimg, rms_list


def build_waveimg_mosaic(
    cal_path: str,
    matched_triplets: List[Triplet],
    transforms: Dict[str, np.ndarray],
    shape: Tuple[int, int],
    log: Optional[logging.Logger] = None,
) -> Tuple[np.ndarray, list]:
    """Build the wavelength image for the display image from a list of calibration triplets.

    Each triplet is processed concurrently (one thread per detector or mosaic),
    then each resulting wavelength image is placed in the display image using
    the transform of its detector or mosaic (see
    :func:`~pypeit.display.qlview.display_geometry.place_in_display`).  This
    matches the display image layout produced by the spectrograph's
    ``qlview_display_image`` method, including for calibration directories that
    mix single detectors and mosaics.

    Parameters
    ----------
    cal_path : str
        Calibrations directory; forwarded to :func:`_build_one_mosaic`.
    matched_triplets : list of tuple
        Sorted list of ``(suffix, wv_file, tilt_file, slit_file)`` as returned
        by :func:`find_triplets`.
    transforms : dict
        Transforms from the spectrograph's ``qlview_display_transforms``
        method, keyed by detector or mosaic name.  Triplets whose detector or
        mosaic has no transform are skipped with a warning.
    shape : tuple
        Shape of the display image.
    log : logging.Logger, optional
        Logger instance.

    Returns
    -------
    waveimg : numpy.ndarray
        Float32 wavelength image in the same coordinate frame as the display
        image; zero where there is no wavelength calibration.
    rms_data : list of tuple
        Flat list of ``(slit_key, rms_or_None)`` pairs from all placed
        triplets.  The slit key includes the detector or mosaic name (see
        :func:`~pypeit.display.qlview.display_geometry.slit_key`), because
        SPAT_IDs repeat across detectors.
    """
    log = log or logger

    shown = []
    for triplet in matched_triplets:
        detname = calib_detname(triplet[3])
        if detname not in transforms:
            log.warning(f'{detname} is not part of the display image; its wavelengths are '
                        'not shown.')
            continue
        shown += [(detname, triplet)]
    waveimg = np.zeros(shape, dtype=np.float32)
    if len(shown) == 0:
        return waveimg, []

    results: dict = {}
    with ThreadPoolExecutor(max_workers=len(shown)) as executor:
        futures = [
            executor.submit(_build_one_mosaic, sfx, wv, tilt, slit, cal_path, log)
            for _, (sfx, wv, tilt, slit) in shown
        ]
        for future in as_completed(futures):
            sfx, img, rms_list = future.result()
            results[sfx] = (img, rms_list)

    # Place each image in sorted order, matching the order of the RMS list.
    rms_data = []
    for detname, (sfx, _, _, _) in shown:
        img, rms_list = results[sfx]
        place_in_display(img, transforms[detname], waveimg)
        rms_data.extend((slit_key(detname, spat_id), rms) for spat_id, rms in rms_list)
    return waveimg, rms_data
