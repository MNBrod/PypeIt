"""
Tests for placing calibrations on the quicklook viewer's display image, in
particular for calibration directories that mix single detectors and mosaics
(e.g., DEIMOS reduced with ``detnum = 1, (2,6), (3,7), (4,8)``).
"""
import os
# The viewer tests build Qt objects; let Qt initialize without a display.  This
# must be set before any Qt import.
os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

import logging
from pathlib import Path
import threading

from astropy.io import fits
import ginga.toolkit
import numpy as np
import pytest

# Choose the Ginga toolkit before any Ginga widgets are imported; see
# test_qlview_spectrographs.py.
ginga.toolkit.use('qt')

from pypeit.core import parse
from pypeit.core import transform
from pypeit.display.qlview import display_geometry
from pypeit.display.qlview import wavelength_image
from pypeit.display.qlview.state import QLViewState
from pypeit.manual_extract import ManualExtractionObj
from pypeit.slittrace import SlitTraceSet
from pypeit.spectrographs.util import load_spectrograph

_LOGGER = logging.getLogger(__name__)

# Shapes of the DEIMOS calibrations reduced with detnum = 1, (2,6), (3,7), (4,8)
# (unbinned); DET01 is a single detector, so it is narrower than the MSC01
# strip of the display image.
DEIMOS_CALIB_SHAPES = {'DET01': (4096, 2048), 'MSC02': (8214, 2057), 'MSC03': (8212, 2050),
                       'MSC04': (8207, 2053)}

# Columns at which the unbinned DEIMOS mosaics start in the display image,
# i.e. the cumulative widths of the MSC01-MSC04 display mosaics.
DEIMOS_STRIP_STARTS = {'MSC01': 0, 'MSC02': 2066, 'MSC03': 4123, 'MSC04': 6173}

# Two narrow, vertical slits per detector/mosaic: (left, right) edges.  They
# are narrower than the 18-pixel error of the previous offsets, and their
# SPAT_IDs differ between detectors.
DEIMOS_SLIT_EDGES = {'DET01': [(400., 410.), (1000., 1012.)],
                     'MSC02': [(300., 310.), (1500., 1510.)],
                     'MSC03': [(700., 714.), (1200., 1210.)],
                     'MSC04': [(200., 212.), (1800., 1810.)]}


def _fake_slits(detname, shape, edges, pyp_spec='keck_deimos'):
    nspec, nspat = shape
    left = np.column_stack([np.full(nspec, l) for l, _ in edges])
    right = np.column_stack([np.full(nspec, r) for _, r in edges])
    return SlitTraceSet(left, right, 'MultiSlit', detname=detname, nspec=nspec, nspat=nspat,
                        PYP_SPEC=pyp_spec)


def _write_calibrations(cal_dir, slits, detname_in_file=True):
    for detname, s in slits.items():
        if not detname_in_file:
            s.detname = None
        s.set_paths(cal_dir, 'A', '0', detname)
        s.to_file(overwrite=True)


@pytest.fixture
def deimos_mixed_calibs(tmp_path):
    """A setup directory with a DEIMOS Calibrations folder holding DET01 and
    MSC02-MSC04 slits."""
    setup_dir = tmp_path / 'keck_deimos_A'
    cal_dir = setup_dir / 'Calibrations'
    cal_dir.mkdir(parents=True)
    slits = {d: _fake_slits(d, DEIMOS_CALIB_SHAPES[d], DEIMOS_SLIT_EDGES[d])
             for d in DEIMOS_CALIB_SHAPES}
    _write_calibrations(cal_dir, slits)
    return setup_dir, cal_dir


# ---------------------------------------------------------------------------
# Loading and labeling slits
# ---------------------------------------------------------------------------

def test_load_slits_mixed_layout(deimos_mixed_calibs):
    _, cal_dir = deimos_mixed_calibs
    assert sorted(p.name for p in cal_dir.glob('Slits_*')) == \
        ['Slits_A_0_DET01.fits.gz', 'Slits_A_0_MSC02.fits.gz', 'Slits_A_0_MSC03.fits.gz',
         'Slits_A_0_MSC04.fits.gz'], 'fixture should write the mixed DET/MSC slit files'
    slits = display_geometry.load_slits(cal_dir)
    assert list(slits) == ['DET01', 'MSC02', 'MSC03', 'MSC04'], \
        'slits should be keyed by the detector/mosaic name in the files, not by index'
    assert slits['DET01'].nspat == 2048, 'DET01 slits are for a single detector'


def test_load_slits_name_from_filename(tmp_path):
    slits = {'DET01': _fake_slits('DET01', (100, 50), [(10., 20.)]),
             'MSC02': _fake_slits('MSC02', (100, 50), [(10., 20.)])}
    _write_calibrations(tmp_path, slits, detname_in_file=False)
    loaded = display_geometry.load_slits(tmp_path)
    assert list(loaded) == ['DET01', 'MSC02'], \
        'without a detname in the file, the name should come from the file name'
    assert display_geometry.calib_detname('/a/b/WaveCalib_B_1-3_MSC04.fits') == 'MSC04', \
        'the name is the last element of the calibration key'


def test_load_slits_single_detector(tmp_path):
    _write_calibrations(tmp_path, {'DET01': _fake_slits('DET01', (100, 50), [(10., 20.)],
                                                        pyp_spec='keck_mosfire')})
    assert list(display_geometry.load_slits(tmp_path)) == ['DET01'], \
        'single-detector calibrations should keep their DET name'


@pytest.mark.parametrize('name, detname, expected', [
    ('keck_deimos', 'DET01', '1'), ('keck_deimos', 'DET05', '5'),
    ('keck_deimos', 'MSC02', '(2,6)'), ('keck_deimos', 'MSC04', '(4,8)'),
    ('keck_mosfire', 'DET01', '1'), ('keck_lris_red_mark4', 'DET01', '1')])
def test_manual_extract_det(name, detname, expected):
    spec = load_spectrograph(name)
    det = display_geometry.manual_extract_det(spec, detname)
    assert det == expected, f'{detname} should be written as {expected} in a manual aperture'
    # pypeit_ql must interpret it as the same detector/mosaic
    parsed = ManualExtractionObj.by_fitstbl_input('a.fits', f'{det}:10.0:20.0:3.0', spec)
    assert parsed.detname[0] == detname, 'the manual aperture should round-trip to its detector'


# ---------------------------------------------------------------------------
# Display transforms
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('name', ['keck_mosfire', 'keck_lris_red_mark4'])
def test_single_detector_transforms(name):
    transforms = load_spectrograph(name).qlview_display_transforms()
    assert list(transforms) == ['DET01'], 'only the first detector is displayed by default'
    assert np.array_equal(transforms['DET01'], np.identity(3)), \
        'the default display image is the first detector itself'


def test_deimos_strip_offsets():
    transforms = load_spectrograph('keck_deimos').qlview_display_transforms()
    for msc, start in DEIMOS_STRIP_STARTS.items():
        expected = transform.affine_transform_series([dict(translation=(0, start))])
        assert np.allclose(transforms[msc], expected), \
            f'{msc} should start at column {start}, set by the widths of the display mosaics'
    # The offsets do not depend on the calibrations: with a DET01 Slits file
    # (2048 pixels wide), the MSC02 strip still starts after the 2066 pixels
    # of the MSC01 display mosaic.
    assert DEIMOS_STRIP_STARTS['MSC02'] - DEIMOS_CALIB_SHAPES['DET01'][1] == 18, \
        'the previous offsets were 18 pixels short'


def test_deimos_detector_transforms():
    spec = load_spectrograph('keck_deimos')
    transforms = spec.qlview_display_transforms()
    assert sorted(transforms) == [f'DET0{i}' for i in range(1, 9)] \
                                 + [f'MSC0{i}' for i in range(1, 5)], \
        'every DEIMOS detector and mosaic should be placed'
    # DET01 is mapped into the MSC01 frame with the mosaic transform:
    # it is shifted and slightly rotated, not just offset.
    x, y = display_geometry.to_display(transforms['DET01'], [0., 4095.], [0., 0.])
    assert np.allclose(x, [0.91, 14.98], atol=0.01), \
        'DET01 should be rotated into the MSC01 frame (spatial)'
    assert np.allclose(y, [7.87, 4102.87], atol=0.01), \
        'DET01 should be shifted into the MSC01 frame (spectral)'
    # DET02 sits in the MSC02 strip
    assert 2066 < float(display_geometry.to_display(transforms['DET02'], 0., 0.)[0]) < 4123, \
        'DET02 should be in the MSC02 strip'


def test_display_coordinates_round_trip():
    tform = load_spectrograph('keck_deimos').qlview_display_transforms()['DET01']
    rng = np.random.default_rng(42)
    spec, spat = rng.uniform(0, 4096, 20), rng.uniform(0, 2048, 20)
    x, y = display_geometry.to_display(tform, spec, spat)
    _spec, _spat = display_geometry.from_display(tform, x, y)
    assert np.allclose(_spec, spec) and np.allclose(_spat, spat), \
        'from_display should invert to_display'


def _fake_deimos_raw(path, chip_shape=(48, 24), noscan=4, block=3):
    """Write a small DEIMOS-like raw file; chip n has a block of value 1000+n."""
    nspec, nspat = chip_shape
    primary = fits.PrimaryHDU()
    primary.header.update({'BINNING': '1,1', 'AMPMODE': 'SINGLE:B', 'MJD-OBS': 57868.,
                           'POSTPIX': noscan, 'PRECOL': 0})
    hdus = [primary]
    for chip in range(1, 9):
        data = np.zeros((nspec, nspat + noscan), dtype=np.float32)
        data[10:10+block,5:5+block] = 1000 + chip
        hdu = fits.ImageHDU(data)
        hdu.header['DATASEC'] = f'[1:{nspat},1:{nspec}]'
        hdu.header['DETSEC'] = f'[1:{nspat},1:{nspec}]'
        hdus += [hdu]
    fits.HDUList(hdus).writeto(path)
    return 11, 6  # center of the block


def test_deimos_transforms_match_display_image(tmp_path):
    spec = load_spectrograph('keck_deimos')
    raw = tmp_path / 'fake_deimos.fits'
    row, col = _fake_deimos_raw(raw)
    image = spec.qlview_display_image(raw)
    transforms = spec.qlview_display_transforms(raw)

    # The mosaics follow one another in the display image
    starts = [transforms[f'MSC0{i}'][1,2] for i in range(1, 5)]
    assert starts[0] == 0 and np.all(np.diff(starts) > 0), 'mosaics should be concatenated'
    # Each chip's marker is where its transform says
    for chip in range(1, 9):
        x, y = display_geometry.to_display(transforms[f'DET0{chip}'], row, col)
        assert image[int(np.round(y)),int(np.round(x))] == 1000 + chip, \
            f'DET0{chip} transform should locate its pixels in the display image'


# ---------------------------------------------------------------------------
# Finding and drawing slits
# ---------------------------------------------------------------------------

def _display_x(transforms, detname, spat, spec=2000.):
    return float(display_geometry.to_display(transforms[detname], spec, spat)[0])


def test_find_slit_mixed_layout(deimos_mixed_calibs):
    slits = display_geometry.load_slits(deimos_mixed_calibs[1])
    transforms = load_spectrograph('keck_deimos').qlview_display_transforms()
    for detname, edges in DEIMOS_SLIT_EDGES.items():
        for i, (left, right) in enumerate(edges):
            center = (left + right) / 2
            x = _display_x(transforms, detname, center)
            y = float(display_geometry.to_display(transforms[detname], 2000., center)[1])
            found = display_geometry.find_slit(slits, transforms, x, y)
            assert found is not None and found[:2] == (detname, i), \
                f'click on slit {i} of {detname} should find it'
            assert np.isclose(found[2], 2000.) and np.isclose(found[3], center), \
                'the position should be returned in the frame of the detector/mosaic'

    # With the previous offsets (cumulative nspat of the calibrations), the
    # MSC02 slits would be drawn 18 pixels to the left; nothing is there.
    x_old = DEIMOS_CALIB_SHAPES['DET01'][1] + 305.
    assert display_geometry.find_slit(slits, transforms, x_old, 2000.) is None, \
        'the previous, offset position of an MSC02 slit should not be inside a slit'
    # DET01 covers only the bottom half of the MSC01 strip
    x = _display_x(transforms, 'DET01', 405.)
    assert display_geometry.find_slit(slits, transforms, x, 6000.) is None, \
        'the part of the MSC01 strip from DET05 should not select a DET01 slit'


def test_slit_outline_mixed_layout(deimos_mixed_calibs):
    slits = display_geometry.load_slits(deimos_mixed_calibs[1])
    transforms = load_spectrograph('keck_deimos').qlview_display_transforms()
    x, y = display_geometry.slit_outline(slits['MSC02'], transforms['MSC02'], 0, sampling=100)
    assert np.allclose(np.unique(x), [2066 + 300., 2066 + 310.]), \
        'MSC02 slits should be offset by the width of the MSC01 display mosaic'
    assert y.min() == 0 and y.max() == 8200, 'mosaic slits are not shifted in rows'
    x, y = display_geometry.slit_outline(slits['DET01'], transforms['DET01'], 0, sampling=100)
    rows = np.arange(0, 4096, 100)
    expected = display_geometry.to_display(
        transforms['DET01'], np.concatenate((rows, rows[::-1])),
        np.concatenate((np.full(rows.size, 400.), np.full(rows.size, 410.)))
    )
    assert np.allclose(x, expected[0]) and np.allclose(y, expected[1]), \
        'DET01 slits should be drawn in the MSC01 frame'


def test_display_slits_skips_unknown(caplog):
    slits = {'DET01': _fake_slits('DET01', (100, 50), [(10., 20.)]),
             'DET02': _fake_slits('DET02', (100, 50), [(10., 20.)])}
    with caplog.at_level(logging.WARNING):
        shown = display_geometry.display_slits(slits, {'DET01': np.identity(3)})
    assert list(shown) == ['DET01'], 'slits of detectors not in the display are not shown'
    assert 'DET02 is not part of the display image' in caplog.text, 'skipping should be logged'


class _Canvas:
    def __init__(self): self.objects = []
    def add(self, obj, redraw=True): self.objects.append(obj)
    def update_canvas(self, whence=0): pass


def test_slit_overlay_mixed_layout(deimos_mixed_calibs):
    from pypeit.display.qlview.slit_overlay import SlitOverlay
    slits = display_geometry.load_slits(deimos_mixed_calibs[1])
    transforms = load_spectrograph('keck_deimos').qlview_display_transforms()
    polys = SlitOverlay(None).build(slits, transforms, _Canvas())
    assert len(polys) == 8, 'all slits of all detectors/mosaics should be drawn'
    for detname, edges in DEIMOS_SLIT_EDGES.items():
        for left, right in edges:
            key = display_geometry.slit_key(detname, int(np.round((left + right) / 2)))
            x = np.array([p[0] for p in polys[key].points])
            y = np.array([p[1] for p in polys[key].points])
            # First vertex: the left edge in the first spectral row
            x0, y0 = display_geometry.to_display(transforms[detname], 0., left)
            assert np.isclose(x[0], x0) and np.isclose(y[0], y0), \
                f'{key} of {detname} should be drawn at its place in the display image'


# ---------------------------------------------------------------------------
# Wavelength image
# ---------------------------------------------------------------------------

def test_build_waveimg_mixed_layout(monkeypatch):
    # Small images and transforms: a rotated, shifted single detector and an
    # offset mosaic.
    det = np.full((20, 10), 5000., dtype=np.float32)
    msc = np.full((30, 12), 7000., dtype=np.float32)
    transforms = {
        'DET01': transform.affine_transform_series([dict(rotation=np.radians(0.5)),
                                                    dict(translation=(3, 2))]),
        'MSC02': transform.affine_transform_series([dict(translation=(0, 15))]),
    }

    def _build(sfx, wv, tilt, slit, cal_path, log):
        img = det if 'DET01' in sfx else msc
        return sfx, img, [(int(img[0,0]), 0.1)]
    monkeypatch.setattr(wavelength_image, '_build_one_mosaic', _build)

    triplets = [(f'_A_0_{d}', f'WaveCalib_A_0_{d}.fits', f'Tilts_A_0_{d}.fits',
                 f'Slits_A_0_{d}.fits.gz') for d in ['DET01', 'MSC02', 'MSC05']]
    waveimg, rms = wavelength_image.build_waveimg_mosaic('.', triplets, transforms, (32, 30))
    assert waveimg.shape == (32, 30) and waveimg.dtype == np.float32, \
        'the wavelength image should have the shape of the display image'
    assert np.array_equal(waveimg[:30,15:27], msc), 'MSC02 should be copied to its offset'
    assert np.all(waveimg[:,27:] == 0) and np.all(waveimg[30:,15:] == 0), \
        'uncovered pixels should be zero'
    expected = np.zeros((32, 30), dtype=np.float32)
    display_geometry.place_in_display(det, transforms['DET01'], expected)
    assert np.array_equal(waveimg[:,:15], expected[:,:15]), \
        'DET01 should be resampled with its transform'
    assert waveimg[13,7] == 5000. and waveimg[1,7] == 0, \
        'DET01 should be shifted down by its transform'
    assert rms == [('DET01:S5000', 0.1), ('MSC02:S7000', 0.1)], \
        'RMS values should be keyed by slit key; MSC05 is not displayed, so it is skipped'


# ---------------------------------------------------------------------------
# The viewer: clicks, manual extraction and reductions
# ---------------------------------------------------------------------------

class _Text:
    def __init__(self, text=''): self.text = text
    def get_text(self): return self.text
    def set_text(self, text): self.text = text


class _Check:
    def __init__(self, state=False): self.state = state
    def get_state(self): return self.state


class _Combo:
    def __init__(self): self.index = None
    def set_index(self, index): self.index = index


class _Backend:
    def __init__(self):
        self.args = None
        self.submitted = threading.Event()
    def submit(self, args):
        self.args = args
        self.submitted.set()


class _FV:
    def gui_do(self, fn, *args, **kwargs): fn(*args, **kwargs)


def _viewer(spec_name, setup_dir, cal_dir, raw, redux, transforms=None):
    """A stand-in plugin with the slit-selection, manual-extraction and
    reduction machinery of the viewer."""
    qlview = pytest.importorskip('pypeit.display.qlview.qlview')
    Q = qlview.QLView

    class _Plugin:
        _display_transforms = Q._display_transforms
        _unique_run_dir = staticmethod(Q._unique_run_dir)
        _update_manual_extract = Q._update_manual_extract
        canvas_clicked_cb = Q.canvas_clicked_cb
        reduce_slit_cb = Q.reduce_slit_cb
        logger = _LOGGER

        def __init__(self):
            self.spectrograph = load_spectrograph(spec_name)
            self.state = QLViewState(raw_filepath=str(raw), redux_path=str(redux))
            self.state.slittracesets = Q.open_slits_files(self, str(cal_dir))
            # The raw file is a placeholder, so provide the transforms for it
            self._display_transforms_cache = (
                str(raw), self.spectrograph.qlview_display_transforms()
                if transforms is None else transforms
            )
            self.manual_extract_mode = False
            self._manual_lock = threading.Lock()
            self._manual_x = self._manual_y = None
            self._manual_spat_det = self._manual_slit_key = None
            self.fwhm_box = _Text('4.0')
            self.manual_extract_params_entry = _Text()
            self.slit_list_box = _Combo()
            self._slit_combo_keys = sorted(
                display_geometry.slit_key(d, i) for d, s in self.state.slittracesets.items()
                for i in s.spat_id
            )
            self.slit_canvas = None
            self.raw_text_entry = _Text()
            self.SNR_box = _Text('10')
            self.coadd2d_box = _Check(False)
            self.reduction_backend = _Backend()
            self.fv = _FV()
            self.rows = []

        def _draw_manual_extract_marker(self, x, y, fwhm): pass
        def _current_calib_dirs(self): return Path(setup_dir), Path(cal_dir)
        def _make_reduction_row(self, redux_id, *args, **kwargs): self.rows.append(redux_id)
        def _register_reduction_timer(self, *args, **kwargs): pass

        def reduce(self, slit_key):
            self.slit_list_box.get_text = lambda: slit_key
            self.reduction_backend.submitted.clear()
            self.reduce_slit_cb(None)
            assert self.reduction_backend.submitted.wait(10), 'the reduction should be submitted'
            return self.reduction_backend.args

    return _Plugin()


def _arg(args, flag):
    return args[args.index(flag) + 1] if flag in args else None


@pytest.fixture
def deimos_viewer(deimos_mixed_calibs, tmp_path):
    setup_dir, cal_dir = deimos_mixed_calibs
    raw = tmp_path / 'DE.20170425.50487.fits'
    raw.touch()
    redux = tmp_path / 'redux'
    redux.mkdir()
    return _viewer('keck_deimos', setup_dir, cal_dir, raw, redux)


@pytest.mark.parametrize('detname, spat_id', [
    ('DET01', 405), ('DET01', 1006), ('MSC02', 305), ('MSC03', 707), ('MSC04', 1805)])
def test_reduce_slitspatnum_mixed_layout(deimos_viewer, detname, spat_id):
    args = deimos_viewer.reduce(display_geometry.slit_key(detname, spat_id))
    assert _arg(args, '--slitspatnum') == f'{detname}:{spat_id}', \
        'the reduction should use the detector/mosaic name of the calibrations'
    assert deimos_viewer.rows[-1].startswith(f'{detname}_{spat_id}_'), \
        'the reduction directory should be named after the detector/mosaic'
    # pypeit_ql must reduce this detector/mosaic
    expected = 1 if detname == 'DET01' else \
        deimos_viewer.spectrograph.allowed_mosaics[int(detname[-1]) - 1]
    assert deimos_viewer.spectrograph.select_detectors(subset=_arg(args, '--slitspatnum')) \
        == [expected], 'pypeit_ql should select the calibrated detector/mosaic'


def test_click_selects_slit_mixed_layout(deimos_viewer):
    transforms = deimos_viewer._display_transforms()
    for detname, spat, key in [('DET01', 1006., 'DET01:S1006'), ('MSC02', 1505., 'MSC02:S1505'),
                               ('MSC04', 205., 'MSC04:S206')]:
        x, y = display_geometry.to_display(transforms[detname], 3000., spat)
        deimos_viewer.canvas_clicked_cb(None, None, float(x), float(y))
        assert deimos_viewer.state.active_slit_key == key, f'click should select {key}'
        assert deimos_viewer._slit_combo_keys[deimos_viewer.slit_list_box.index] == key, \
            'the slit list should follow the click'


def test_manual_extract_mixed_layout(deimos_viewer):
    transforms = deimos_viewer._display_transforms()

    # Click in a DET01 slit: the aperture is in the DET01 frame
    x, y = display_geometry.to_display(transforms['DET01'], 2500., 403.)
    deimos_viewer._update_manual_extract(float(x), float(y))
    assert deimos_viewer.state.manual_extract_str == '1:403.0:2500.0:4.0', \
        'the DET01 aperture should be given for detector 1, in its own frame'
    args = deimos_viewer.reduce('MSC02:S1505')    # the selected slit is ignored
    assert _arg(args, '--slitspatnum') == 'DET01:405', 'the clicked slit should be reduced'
    assert _arg(args, '--manual_extract') == '1:403.0:2500.0:4.0', \
        'the aperture should be passed to pypeit_ql'

    # Click in an MSC03 slit: the aperture is for the mosaic
    x, y = display_geometry.to_display(transforms['MSC03'], 5000., 1203.)
    deimos_viewer._update_manual_extract(float(x), float(y))
    assert deimos_viewer.state.manual_extract_str == '(3,7):1203.0:5000.0:4.0', \
        'the MSC03 aperture should identify the mosaic by its detectors'
    args = deimos_viewer.reduce('DET01:S405')
    assert _arg(args, '--slitspatnum') == 'MSC03:1205', 'the clicked slit should be reduced'
    loc = parse.parse_image_location(_arg(args, '--manual_extract'), deimos_viewer.spectrograph)
    assert loc[:4] == (False, 'MSC03', 1203., 5000.), \
        'pypeit_ql should read the aperture as being in MSC03'


def test_reduce_single_detector(tmp_path):
    setup_dir = tmp_path / 'keck_mosfire_A'
    cal_dir = setup_dir / 'Calibrations'
    cal_dir.mkdir(parents=True)
    _write_calibrations(cal_dir, {'DET01': _fake_slits('DET01', (2048, 2048), [(500., 520.)],
                                                       pyp_spec='keck_mosfire')})
    raw = tmp_path / 'MF.fits'
    raw.touch()
    redux = tmp_path / 'redux'
    redux.mkdir()
    viewer = _viewer('keck_mosfire', setup_dir, cal_dir, raw, redux)
    assert _arg(viewer.reduce('DET01:S510'), '--slitspatnum') == 'DET01:510', \
        'single-detector spectrographs should still reduce DET01'
    viewer._update_manual_extract(512., 1000.)
    assert viewer.state.manual_extract_str == '1:512.0:1000.0:4.0', \
        'single-detector manual apertures are unchanged'


def test_display_transforms_cached_per_raw_file(deimos_viewer, monkeypatch):
    calls = []
    original = deimos_viewer.spectrograph.qlview_display_transforms

    def _transforms(raw_path=None):
        calls.append(raw_path)
        return original()
    monkeypatch.setattr(deimos_viewer.spectrograph, 'qlview_display_transforms', _transforms)
    deimos_viewer._display_transforms()
    assert calls == [], 'transforms for the displayed raw file should be reused'
    deimos_viewer.state.raw_filepath = 'other.fits'
    deimos_viewer._display_transforms()
    deimos_viewer._display_transforms()
    assert calls == ['other.fits'], 'transforms should be recomputed once for a new raw file'


# ---------------------------------------------------------------------------
# SPAT_IDs repeated on different detectors/mosaics
# ---------------------------------------------------------------------------

# As in real DEIMOS calibrations, some SPAT_IDs are on more than one
# detector/mosaic: S406 on DET01 and MSC03, and S1856 on DET01, MSC02 and MSC04.
DEIMOS_DUPLICATE_EDGES = {'DET01': [(400., 412.), (1850., 1862.)],
                          'MSC02': [(1850., 1862.)],
                          'MSC03': [(400., 412.), (900., 910.)],
                          'MSC04': [(1850., 1862.)]}

DEIMOS_DUPLICATE_KEYS = ['DET01:S406', 'DET01:S1856', 'MSC02:S1856', 'MSC03:S406', 'MSC03:S905',
                         'MSC04:S1856']


def test_slit_key_round_trip():
    assert display_geometry.slit_key('MSC03', np.int64(406)) == 'MSC03:S406', \
        'the slit key should give the detector/mosaic name and the SPAT_ID'
    assert display_geometry.parse_slit_key('MSC03:S406') == ('MSC03', 406), \
        'parsing a slit key should return the detector/mosaic name and the SPAT_ID'
    for key in ['S406', 'MSC03:406', ':S406', 'MSC03:Sx']:
        with pytest.raises(ValueError):
            display_geometry.parse_slit_key(key)


@pytest.fixture
def deimos_duplicate_calibs(tmp_path):
    """A DEIMOS Calibrations folder whose slits share SPAT_IDs across
    detectors/mosaics."""
    setup_dir = tmp_path / 'keck_deimos_A'
    cal_dir = setup_dir / 'Calibrations'
    cal_dir.mkdir(parents=True)
    slits = {d: _fake_slits(d, DEIMOS_CALIB_SHAPES[d], e)
             for d, e in DEIMOS_DUPLICATE_EDGES.items()}
    _write_calibrations(cal_dir, slits)
    return setup_dir, cal_dir


@pytest.fixture
def deimos_duplicate_viewer(deimos_duplicate_calibs, tmp_path):
    setup_dir, cal_dir = deimos_duplicate_calibs
    raw = tmp_path / 'DE.20170425.50487.fits'
    raw.touch()
    redux = tmp_path / 'redux'
    redux.mkdir()
    return _viewer('keck_deimos', setup_dir, cal_dir, raw, redux)


def test_slit_overlay_duplicate_spat_ids(deimos_duplicate_calibs):
    from pypeit.display.qlview.slit_overlay import SlitOverlay
    slits = display_geometry.load_slits(deimos_duplicate_calibs[1])
    transforms = load_spectrograph('keck_deimos').qlview_display_transforms()
    canvas = _Canvas()
    overlay = SlitOverlay(None)
    polys = overlay.build(slits, transforms, canvas, show_labels=True)
    assert sorted(polys, key=display_geometry.parse_slit_key) == DEIMOS_DUPLICATE_KEYS, \
        'every slit should have its own key, even if its SPAT_ID is on another detector'
    for detname, edges in DEIMOS_DUPLICATE_EDGES.items():
        for left, right in edges:
            key = display_geometry.slit_key(detname, int(np.round((left + right) / 2)))
            x0, y0 = display_geometry.to_display(transforms[detname], 0., left)
            assert np.isclose(polys[key].points[0][0], x0) \
                and np.isclose(polys[key].points[0][1], y0), \
                f'{key} should be drawn on {detname}'
            assert overlay.slit_labels[key].text == key, 'the label should name the detector'
    assert len(canvas.objects) == 2 * len(DEIMOS_DUPLICATE_KEYS), \
        'all polygons and labels should be added to the canvas'


def test_slit_names_duplicate_spat_ids(deimos_duplicate_calibs):
    from astropy.table import Table
    qlview = pytest.importorskip('pypeit.display.qlview.qlview')
    slits = display_geometry.load_slits(deimos_duplicate_calibs[1])
    for i, (detname, s) in enumerate(slits.items()):
        s.maskdef_id = 100 * i + np.arange(s.nslits)
        s.maskdef_designtab = Table(
            {'MASKDEF_ID': s.maskdef_id, 'OBJNAME': [f'{detname}_obj{j}' for j in range(s.nslits)]}
        )
    names = qlview.QLView._build_slit_names(None, slits)
    assert names['DET01:S1856'] == 'DET01_obj1' and names['MSC02:S1856'] == 'MSC02_obj0' \
        and names['MSC04:S1856'] == 'MSC04_obj0', \
        'each slit with a repeated SPAT_ID should keep the name from its own mask design'
    assert len(names) == len(DEIMOS_DUPLICATE_KEYS), 'no slit name should be overwritten'


@pytest.mark.parametrize('key', DEIMOS_DUPLICATE_KEYS)
def test_click_and_reduce_duplicate_spat_ids(deimos_duplicate_viewer, key):
    viewer = deimos_duplicate_viewer
    detname, spat_id = display_geometry.parse_slit_key(key)
    x, y = display_geometry.to_display(viewer._display_transforms()[detname], 3000., spat_id)
    viewer.canvas_clicked_cb(None, None, float(x), float(y))
    assert viewer.state.active_slit_key == key, f'the click should select {key}'
    assert viewer._slit_combo_keys[viewer.slit_list_box.index] == key, \
        'the slit list should select the slit on the clicked detector'
    args = viewer.reduce(key)
    assert _arg(args, '--slitspatnum') == f'{detname}:{spat_id}', \
        f'{key} should be reduced on {detname}'
    assert viewer.rows[-1].startswith(f'{detname}_{spat_id}_'), \
        'the reduction directory should be named after the detector of the slit'


def test_reduce_rejects_unknown_slit(deimos_duplicate_viewer):
    viewer = deimos_duplicate_viewer
    for key in ['MSC02:S406', 'S406']:
        viewer.slit_list_box.get_text = lambda: key
        viewer.reduce_slit_cb(None)
        assert len(viewer.rows) == 0, f'{key} is not a loaded slit, so it should not be reduced'
