r"""
Extract the sky spectra of multi-slit spectrographs and combine the slits.

This does for Keck/LRIS red what :mod:`maui_wowie.sky_model.extract` and
:mod:`maui_wowie.sky_model.stitch` do for the echelle spectrographs, and uses the
same functions for the pixels of a slit.  The steps, for each exposure, are:

    1. Extract the sky of every slit that reaches into the wavelength range,
       away from the object.  Alignment boxes and the slits that PypeIt rejected
       are left out.
    2. Measure the offset of the wavelengths from the airglow lines of the
       combined HIRES sky model, and correct it.  PypeIt's own correction for
       flexure is included in its wavelengths, but it fails in some exposures.
       The offset is measured in several windows.  If they disagree by more than a
       quarter of the resolution, the wavelengths are distorted and the slit is
       not used.
    3. Divide by the size of a pixel, which gives electrons per second per
       Angstrom per pixel along the slit.  There is no blaze to divide by; the
       response of the instrument, e.g., the dichroic, is still in the spectrum.
    4. Scale the airglow lines of the slits to each other, and take the median
       over the slits; see :func:`maui_wowie.sky_model.combine.combine`.
    5. Measure the resolution from the airglow lines.
    6. Look for the Maui Wowie signal and mask it; see :func:`find_excess`.

At this resolution the signal is one blended feature, and the continuum and the
airglow lines cannot be separated by eye.  The sky at 6490-6950 Angstroms,
without the range of the signal, is therefore fitted with a smooth continuum plus
the lines of the combined HIRES model at the resolution of the exposure.  What is
left in the range of the signal is the excess.  Its zero point and its noise are
measured at 6610-6820 Angstroms, where there are hardly any airglow lines.

The lines of a nebula at the target are masked as in
:mod:`maui_wowie.sky_model.excess`.

Output, in the folder of the spectrograph:

    - ``exposures/sky_<exposure>.fits``: table ``SPEC`` with the spectrum of every
      slit, with the columns of :mod:`maui_wowie.sky_model.extract` and with
      ``DET`` and ``SLIT`` (the ``spat_id`` of PypeIt) instead of ``ORDER``; and
      table ``SLITS``, one row per slit, with the offset (``SHIFT``), the largest
      deviation between the windows (``SPREAD``) and whether the slit is used
      (``USED``).
    - ``stitched/sky_<exposure>.fits``: the median over the slits, in the format of
      :mod:`maui_wowie.sky_model.stitch`.
    - ``signal_regions.ecsv``: the regions that are masked; see
      :mod:`maui_wowie.sky_model.excess`.  An exposure without an excess has one
      row with ``kind`` = ``none``.  The feature at 6553 Angstroms (see
      :data:`UNKNOWN_LINE`) has ``kind`` = ``unknown``, and its own column
      ``UNKNOWN`` in the stitched files.

Run :mod:`maui_wowie.sky_model.combine` for ``keck_hires`` first, and for
``keck_lris_red`` afterwards.

Usage::

    conda run -n pypeit14 python -m maui_wowie.sky_model.multislit
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

from astropy.io import fits
from astropy.table import Table
import numpy as np
from scipy.ndimage import label

from pypeit.spec2dobj import AllSpec2DObj

from maui_wowie.sky_model.combine import combine, QUIET_RANGE, running_continuum
from maui_wowie.sky_model.excess import describe, mask_nebula, NEBULAR_LINES, REGION_KEYS
from maui_wowie.sky_model.extract import (
    choose_slit, exposure_header, extract_order, find_exposures, order_wavelengths, PRODUCTS,
    slit_profiles, smooth_resample, SPECTROGRAPHS
)
from maui_wowie.sky_model.run_devsuite import LRIS_DISPERSION
from maui_wowie.sky_model.signal_mask import matched_filter

#: Windows in which to measure the offset of the wavelengths (Angstroms).  All
#: have bright airglow lines; the range of the signal is left out.
OFFSET_WINDOWS = [
    (5540., 5620.), (5860., 5970.), (6230., 6400.), (6460., 6660.), (6820., 6990.),
    (7230., 7440.)
]

#: Range of the fit that separates the signal from the airglow (Angstroms)
FIT_RANGE = (6490., 6950.)

#: Feature of unknown origin in the exposures with the Mark4 detector (vacuum,
#: Angstroms).  It fills the slit and varies within minutes, unlike airglow.
UNKNOWN_LINE = 6553.

#: Width of the slits (arcseconds), from the names of the long slits.  Those of
#: the masks are not in the headers.
SLIT_WIDTHS = {'long_1.0': 1.0, 'long_0.7': 0.7}


def get_parser():
    """
    Construct the command-line argument parser.

    Returns
    -------
    parser : :class:`argparse.ArgumentParser`
        The parser.
    """
    parser = argparse.ArgumentParser(
        description='Extract the sky spectra of a multi-slit spectrograph.'
    )
    parser.add_argument(
        '--spectrograph', choices=['keck_lris_red'], default='keck_lris_red',
        help='Spectrograph to extract.'
    )
    parser.add_argument('--root', type=Path, default=PRODUCTS, help='Folder with the products.')
    parser.add_argument(
        '--wave_range', type=float, nargs=2, default=[5000., 7500.], metavar=('WMIN', 'WMAX'),
        help='Wavelength range to extract.'
    )
    parser.add_argument(
        '--signal_range', type=float, nargs=2, default=[6675., 6745.], metavar=('WMIN', 'WMAX'),
        help='Wavelength range of the signal.'
    )
    parser.add_argument(
        '--nebular', type=str, nargs='*',
        default=[
            'LR.20061029.52010', 'LR.20160905.28862', 'LR.20181206.40617', 'LR.20181206.42496',
            'LR.20181206.44368', 'LR.20181206.46231'
        ],
        help='Exposures in which to mask the lines of a nebula: those with H-alpha and [N II] or '
             '[S II] above the airglow.'
    )
    parser.add_argument(
        '--unknown', type=str, nargs='*',
        default=['r211011_00142', 'r211011_00143', 'r211011_00144', 'r230417_01033'],
        help='Exposures in which to mask the feature of unknown origin at 6553 Angstroms.'
    )
    parser.add_argument('--nproc', type=int, default=8, help='Number of parallel processes.')
    return parser


def wave_step(header):
    """
    Get the width of the wavelength bins, which is the same for a whole setup.

    Parameters
    ----------
    header : :class:`astropy.io.fits.Header`
        Primary header of a ``spec2d`` file.

    Returns
    -------
    step : :obj:`float`
        Nominal size of a pixel (Angstroms).
    """
    step = LRIS_DISPERSION[header['DISPNAME'].split('/')[0]]
    step *= int(header['BINNING'].split(',')[0])
    if header['PYP_SPEC'] == 'keck_lris_red_orig':
        # Pixels of 24 and not 15 microns
        step *= 24. / 15.
    return round(step, 2)


def setup_name(header, folder):
    """
    Construct the name of a setup.

    Parameters
    ----------
    header : :class:`astropy.io.fits.Header`
        Primary header of a ``spec2d`` file.
    folder : :obj:`str`
        Name of the folder of the setup in the development suite.

    Returns
    -------
    name : :obj:`str`
        The name of the folder; for the original and Mark4 detectors of LRIS it
        starts with ``orig_`` and ``mark4_``, because the folders of the
        detectors share names.
    """
    prefix = header['PYP_SPEC'].replace('keck_lris_red', '').strip('_')
    return folder if prefix == '' else f'{prefix}_{folder}'


def load_lines(path):
    """
    Load the lines of the combined HIRES model.

    Parameters
    ----------
    path : :class:`pathlib.Path`
        The model.

    Returns
    -------
    model : :obj:`tuple`
        Wavelengths, flux above the continuum and resolving power.
    """
    with fits.open(path) as hdu:
        return (
            hdu['WAVELENGTH'].data.astype(float),
            (hdu['FLUX'].data - hdu['CONTINUUM'].data).astype(float), hdu[0].header['RESOLVE']
        )


def blend_lines(model, wave, fwhm):
    """
    Get the airglow lines at the resolution of a spectrum.

    Parameters
    ----------
    model : :obj:`tuple`
        The output of :func:`load_lines`.
    wave : :class:`numpy.ndarray`
        Wavelengths.
    fwhm : :obj:`float`
        Resolution (Angstroms).

    Returns
    -------
    lines : :class:`numpy.ndarray`
        The lines.  Unlike in :func:`~maui_wowie.sky_model.combine.convolved_lines`,
        the blend of unresolved lines is not removed.  It is 0 outside of the
        range of the model.
    """
    fine, lines, power = model
    kernel = np.sqrt(np.maximum(fwhm**2 - (wave / power)**2, 0.)) / 2.355
    everywhere = np.ones(fine.size, dtype=bool)
    return smooth_resample(fine, lines, np.zeros(fine.size), everywhere, wave, kernel)[0]


def match(data, lines, degree=2):
    """
    Measure how well the airglow lines match a part of a spectrum.

    Parameters
    ----------
    data : :class:`numpy.ndarray`
        Spectrum.
    lines : :class:`numpy.ndarray`
        The airglow lines at the same wavelengths; shape is (nshift, nwave).
    degree : :obj:`int`, optional
        Degree of the polynomial for the continuum.

    Returns
    -------
    score : :class:`numpy.ndarray`
        Correlation coefficient for each row of ``lines``, after removing a
        polynomial from both.
    """
    grid = np.linspace(-1., 1., data.size)
    basis = np.linalg.qr(np.vander(grid, degree + 1))[0]
    data = data - basis @ (basis.T @ data)
    lines = lines - (lines @ basis) @ basis.T
    norm = np.sqrt(np.sum(lines**2, axis=1) * np.sum(data**2))
    return lines @ data / np.maximum(norm, 1e-30)


def measure_offset(wave, sky, good, fwhm, model, limit=40., min_score=0.85):
    """
    Measure the offset of the wavelengths of a slit from the airglow.

    The offset is first found from all windows together, and then refined in each
    window.

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Evenly spaced wavelengths.
    sky : :class:`numpy.ndarray`
        Sky spectrum.
    good : :class:`numpy.ndarray`
        Boolean array, True for the good bins.
    fwhm : :obj:`float`
        Resolution (Angstroms).
    model : :obj:`tuple`
        The output of :func:`load_lines`.
    limit : :obj:`float`, optional
        Largest offset considered (Angstroms).
    min_score : :obj:`float`, optional
        Lowest correlation coefficient for which a window is used.

    Returns
    -------
    offset : :obj:`float`
        Median over the windows of the measured minus the true wavelengths
        (Angstroms).
    spread : :obj:`float`
        Largest deviation of a window from the median (Angstroms).  For two
        windows, it is half of the difference.
    number : :obj:`int`
        Number of windows used; 0 if the offset could not be measured.
    """
    grid = np.arange(4900., 7600., 0.1)
    lines = blend_lines(model, grid, fwhm)
    shifts = np.arange(-limit, limit + 0.05, 0.2)
    windows, total = [], np.zeros(shifts.size)
    for start, end in OFFSET_WINDOWS:
        inside = (wave > start) & (wave < end)
        # The window has to be covered, also after the shift
        if np.sum(inside & good) < 0.95 * (end - start) / (wave[1] - wave[0]):
            continue
        inside &= good
        shifted = np.array([np.interp(wave[inside] - x, grid, lines) for x in shifts])
        score = match(sky[inside], shifted)
        windows.append(inside)
        total += np.clip(score, 0., None)
    if len(windows) == 0:
        return 0., 0., 0
    first = shifts[np.argmax(total)]
    # A finer grid around the common offset
    shifts = first + np.arange(-1.5 * fwhm, 1.5 * fwhm, 0.02)
    offsets = []
    for inside in windows:
        shifted = np.array([np.interp(wave[inside] - x, grid, lines) for x in shifts])
        score = match(sky[inside], shifted)
        best = np.argmax(score)
        if score[best] > min_score and 0 < best < shifts.size - 1:
            offsets.append(shifts[best])
    if len(offsets) == 0:
        return 0., 0., 0
    offset = float(np.median(offsets))
    return offset, float(np.amax(np.absolute(np.array(offsets) - offset))), len(offsets)


def extract_slits(path, wave_range, step, model, bad_slits, nspat=24, max_spread=0.25):
    """
    Extract the sky spectra of all slits of an exposure.

    Parameters
    ----------
    path : :class:`pathlib.Path`
        PypeIt ``spec2d`` file.
    wave_range : :obj:`list` of :obj:`float`
        Wavelength range to extract.
    step : :obj:`float`
        Width of the wavelength bins (Angstroms).
    model : :obj:`tuple`
        The output of :func:`load_lines`.
    bad_slits : :obj:`dict`
        For each detector, the ``spat_id`` of the slits not to use.
    nspat : :obj:`int`, optional
        Number of bins along the slit used to locate the object.
    max_spread : :obj:`float`, optional
        Largest deviation between the windows in which the offset is measured, in
        units of the resolution, for a slit to be used.

    Returns
    -------
    specs : :obj:`list` of :class:`astropy.table.Table`
        The spectrum of each slit.
    infos : :obj:`list` of :obj:`dict`
        The entries of the ``SLITS`` table.
    """
    all_spec2d = AllSpec2DObj.from_fits(path, chk_version=False)
    exptime = float(fits.getheader(path, 0)['EXPTIME'])
    specs, infos = [], []
    for det in all_spec2d.detectors:
        spec2d = all_spec2d[det]
        for slit in spec2d.slits.spat_id[spec2d.slits.mask == 0]:
            wave, _, width = order_wavelengths(spec2d, slit)
            if wave.size == 0 or wave[0] > wave_range[1] - 50. or wave[-1] < wave_range[0] + 50.:
                continue
            # The slits are independent, unlike the orders of an echelle
            # spectrograph, so each is given on its own
            regions, limits = choose_slit([slit_profiles(spec2d, slit, nspat, step=step)])
            if not np.any(regions[0]):
                continue
            spec, info = extract_order(spec2d, slit, exptime, wave_range, step, regions[0])
            if spec is None:
                continue
            offset, spread, number = measure_offset(
                spec['WAVE'].data, spec['SKY'].data.astype(float), spec['MASK'].data == 0,
                info['FWHM'], model
            )
            if number > 0:
                spec, info = extract_order(
                    spec2d, slit, exptime, wave_range, step, regions[0], shift=offset
                )
            spec['DET'], spec['SLIT'] = det, int(slit)
            spec.remove_column('ORDER')
            info.pop('ORDER')
            infos.append({
                'DET': det, 'SLIT': int(slit), 'WIDTH': width, 'OBJ_LIMIT': limits[0], **info,
                'SHIFT': offset, 'SPREAD': spread, 'NWINDOW': number,
                'PIXSIZE': spec2d.detector.platescale * int(spec2d.detector.binning.split(',')[1]),
                'USED': (
                    number > 0 and spread < max_spread * info['FWHM']
                    and slit not in bad_slits.get(det, ())
                )
            })
            specs.append(spec)
    return specs, infos


def continuum_width(fwhm):
    """
    Choose the width of the running median for the continuum.

    Parameters
    ----------
    fwhm : :obj:`float`
        Resolution (Angstroms).

    Returns
    -------
    width : :obj:`float`
        The width (Angstroms).
    """
    return max(40., round(12. * fwhm, -1))


def combine_slits(specs, wave, width, header):
    """
    Take the median of the slits of an exposure.

    Parameters
    ----------
    specs : :obj:`list` of :class:`astropy.table.Table`
        The spectra of the slits to use.
    wave : :class:`numpy.ndarray`
        Wavelengths of the result.
    width : :obj:`float`
        Width of the running median for the continuum (Angstroms).
    header : :class:`astropy.io.fits.Header`
        Header of the exposure.

    Returns
    -------
    result : :obj:`dict`
        The output of :func:`~maui_wowie.sky_model.combine.combine`; ``NEXP`` is
        the number of slits.
    """
    items = []
    for spec in specs:
        first = int(np.round((spec['WAVE'][0] - wave[0]) / (wave[1] - wave[0])))
        part = slice(first, first + len(spec))
        flux, sigma = np.zeros(wave.size), np.zeros(wave.size)
        good = np.zeros(wave.size, dtype=bool)
        good[part] = spec['MASK'] == 0
        flux[part] = spec['SKY'] / spec['DISP']
        sigma[part] = spec['SIGMA'] / spec['DISP']
        base = running_continuum(wave, flux, good, width)
        items.append({
            'header': header, 'wave': wave, 'base': base, 'sigma': np.where(good, sigma, 0.),
            'lines': np.where(good, flux - base, 0.), 'mask': np.where(good, 0, 1),
            'signal': np.zeros(wave.size, dtype=bool), 'nebular': np.zeros(wave.size, dtype=bool)
        })
    # Scale the lines of the slits to their median.  The slits differ in width
    # and throughput, and do not cover the same wavelengths.
    scale = np.ones(len(items))
    for _ in range(5):
        stack = np.ma.MaskedArray(
            [item['lines'] / x for item, x in zip(items, scale)],
            mask=[item['mask'] != 0 for item in items]
        )
        reference = np.ma.median(stack, axis=0).filled(0.)
        for i, item in enumerate(items):
            good = item['mask'] == 0
            scale[i] = np.sum((item['lines'] * reference)[good]) / np.sum(reference[good]**2)
        scale /= np.median(scale)
    for item, x in zip(items, scale):
        item['lines'] = item['lines'] / x
        item['sigma'] = item['sigma'] / x
    return combine(items, ['slits'] * len(items))


def fit_airglow(wave, flux, use, lines, fwhm, degree=3):
    """
    Fit a spectrum with a continuum and the airglow lines.

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Wavelengths.
    flux : :class:`numpy.ndarray`
        Spectrum.
    use : :class:`numpy.ndarray`
        Boolean array, True for the bins to fit.
    lines : :class:`numpy.ndarray`
        The airglow lines; see :func:`blend_lines`.
    fwhm : :obj:`float`
        Resolution (Angstroms).
    degree : :obj:`int`, optional
        Degree of the polynomial for the continuum.

    Returns
    -------
    base : :class:`numpy.ndarray`
        The continuum.
    airglow : :class:`numpy.ndarray`
        The scaled lines.  The scale is linear in wavelength, because the
        ratios of the OH bands vary.
    """
    grid = (wave - np.mean(FIT_RANGE)) / (FIT_RANGE[1] - FIT_RANGE[0]) * 2.
    # The lines of nebulae are not in the model, and H-alpha varies
    for line in NEBULAR_LINES:
        use = use & (np.absolute(wave - line) > fwhm)
    norm = np.amax(np.absolute(lines[use]))
    smooth = np.vander(grid, degree + 1)
    basis = np.column_stack([smooth, lines / norm, grid * lines / norm])
    keep = use.copy()
    for _ in range(5):
        coeff = np.linalg.lstsq(basis[keep], flux[keep], rcond=None)[0]
        resid = flux - basis @ coeff
        scatter = 1.4826 * np.median(np.absolute(resid[keep]))
        # Residuals at the bright lines are larger than elsewhere
        airglow = basis[:,degree+1:] @ coeff[degree+1:]
        keep = use & (np.absolute(resid) < 5. * scatter + 0.1 * np.absolute(airglow))
    return smooth @ coeff[:degree+1], airglow


def measure_fwhm(wave, flux, good, fwhm, model, signal_range):
    """
    Measure the resolution from the airglow lines.

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Wavelengths.
    flux : :class:`numpy.ndarray`
        Spectrum.
    good : :class:`numpy.ndarray`
        Boolean array, True for the good bins.
    fwhm : :obj:`float`
        Resolution from the arc lines (Angstroms), as the first guess.
    model : :obj:`tuple`
        The output of :func:`load_lines`.
    signal_range : :obj:`list` of :obj:`float`
        Wavelength range of the signal, which is left out.

    Returns
    -------
    best : :obj:`float`
        Resolution for which the HIRES model fits best (Angstroms).
    """
    use = (
        good & (wave > FIT_RANGE[0]) & (wave < FIT_RANGE[1])
        & ((wave < signal_range[0] - fwhm) | (wave > signal_range[1] + fwhm))
    )
    trial = fwhm * np.arange(0.7, 1.61, 0.03)
    scatter = []
    for value in trial:
        base, airglow = fit_airglow(wave, flux, use, blend_lines(model, wave, value), fwhm)
        clean = use & np.all([np.absolute(wave - x) > fwhm for x in NEBULAR_LINES], axis=0)
        scatter.append(np.sum((flux - base - airglow)[clean]**2))
    return float(trial[np.argmin(scatter)])


def find_excess(
    wave, flux, sigma, good, fwhm, model, signal_range, threshold=5., edge=1.5, line_error=0.15
):
    """
    Find the excess over the airglow in the range of the signal.

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Evenly spaced wavelengths.
    flux, sigma : :class:`numpy.ndarray`
        Spectrum and its error.
    good : :class:`numpy.ndarray`
        Boolean array, True for the good bins.
    fwhm : :obj:`float`
        Resolution (Angstroms).
    model : :obj:`tuple`
        The output of :func:`load_lines`.
    signal_range : :obj:`list` of :obj:`float`
        Where to look for the signal.
    threshold : :obj:`float`, optional
        Lowest signal-to-noise ratio of an excess.
    edge : :obj:`float`, optional
        Signal-to-noise ratio at which the masked region ends.
    line_error : :obj:`float`, optional
        Uncertainty of the height of the airglow lines.

    Returns
    -------
    result : :obj:`dict`
        Arrays ``base``, ``airglow``, ``excess``, ``error`` and ``snr``; the
        ``scale`` of the airglow lines at the center of the range; and
        ``regions``, a list of boolean arrays that select the bins of each region.
        None if the exposure does not cover both sides of the range.
    """
    # The wings of the signal reach out of its range
    pad = 1.5 * fwhm
    fit = good & (wave > FIT_RANGE[0]) & (wave < FIT_RANGE[1])
    below, above = wave < signal_range[0] - pad, wave > signal_range[1] + pad
    step = wave[1] - wave[0]
    if min(np.sum(fit & below), np.sum(fit & above)) * step < 50.:
        return None
    lines = blend_lines(model, wave, fwhm)
    base, airglow = fit_airglow(wave, flux, fit & (below | above), lines, fwhm)
    # The continuum next to the signal
    quiet = good & (below | above) & (wave > QUIET_RANGE[0]) & (wave < QUIET_RANGE[1])
    if min(np.sum(quiet & below), np.sum(quiet & above)) > 2:
        base = base + np.polyval(
            np.polyfit(wave[quiet] - 6700., (flux - base - airglow)[quiet], 1), wave - 6700.
        )
    excess = np.where(good, flux - base - airglow, 0.)
    noise = np.where(good, sigma, np.median(sigma[good]))
    smooth, snr = matched_filter(excess, noise, fwhm / 2.355 / step)
    smooth_error = np.where(snr != 0., smooth / np.where(snr != 0., snr, 1.), np.median(noise))
    # The scatter about the fit, at the resolution, includes errors of the fit
    # and of the sky subtraction that are not in the noise
    scatter = 1.4826 * np.median(np.absolute(smooth[quiet])) if np.any(quiet) else 0.
    error = np.sqrt(smooth_error**2 + scatter**2 + (line_error * airglow)**2)
    snr = smooth / error
    regions = []
    labels, number = label((snr > edge) & np.logical_not(below | above))
    for i in range(1, number + 1):
        part = labels == i
        if np.amax(snr[part]) > threshold:
            # One resolution element more on both sides
            grow = 2 * int(np.ceil(fwhm / step)) + 1
            regions.append(np.convolve(part, np.ones(grow), mode='same') > 0.5)
    middle = np.argmin(np.absolute(wave - np.mean(signal_range)))
    peak = np.argmax(np.where(np.logical_not(below | above), lines, 0.))
    return {
        'base': base, 'airglow': airglow, 'excess': excess, 'error': error, 'snr': snr,
        'scale': float(airglow[peak] / lines[peak]), 'regions': regions,
        'level': float(base[middle])
    }


def process_exposure(
    path, wave_range, signal_range, nebular, unknown, bad_slits, model_file, folder
):
    """
    Extract an exposure, combine its slits and mask the signal.

    Parameters
    ----------
    path : :class:`pathlib.Path`
        PypeIt ``spec2d`` file.
    wave_range, signal_range : :obj:`list` of :obj:`float`
        Wavelength range to extract, and that of the signal.
    nebular : :obj:`list` of :obj:`str`
        Exposures in which to mask the lines of a nebula.
    unknown : :obj:`list` of :obj:`str`
        Exposures in which to mask :data:`UNKNOWN_LINE`.
    bad_slits : :obj:`dict`
        For each folder, the slits not to use; see :func:`extract_slits`.
    model_file : :class:`pathlib.Path`
        The combined HIRES sky model.
    folder : :class:`pathlib.Path`
        Folder of the spectrograph, for the output.

    Returns
    -------
    rows : :obj:`list` of :obj:`dict`
        The entries for the table of regions.  Empty if no slit can be used.
    text : :obj:`str`
        Summary of the exposure.
    """
    model = load_lines(model_file)
    source = fits.getheader(path, 0)
    step = wave_step(source)
    setup = setup_name(source, path.parents[1].name)
    specs, infos = extract_slits(
        path, wave_range, step, model, bad_slits.get(path.parents[1].name, {})
    )
    used = [info['USED'] for info in infos]
    if not any(used):
        return [], f'{path.parents[1].name}: no slit at {wave_range} A with good wavelengths'
    header = exposure_header(path, step)
    header['SETUP'] = setup
    for key in ['DISPNAME', 'CENWAVE', 'DICHROIC']:
        header[key] = source[key]
    header['SLITWID'] = SLIT_WIDTHS.get(header['DECKER'], 0.), 'Arcseconds; 0 if unknown'
    header['PIXSIZE'] = infos[0]['PIXSIZE'], 'Pixel along the slit, arcsec'
    header['NSLIT'] = sum(used), 'Number of slits used'
    columns = {key: np.concatenate([x[key].data for x in specs]) for key in specs[0].colnames}
    fits.HDUList([
        fits.PrimaryHDU(header=header),
        fits.BinTableHDU(Table(columns), name='SPEC'),
        fits.BinTableHDU(Table(rows=infos), name='SLITS')
    ]).writeto(folder / 'exposures' / f'sky_{header["KOAID"]}.fits', overwrite=True)

    # Median over the slits
    nwave = int(np.floor((wave_range[1] - wave_range[0]) / step + 1e-6))
    wave = wave_range[0] + step * (np.arange(nwave) + 0.5)
    arc_fwhm = float(np.median([x['FWHM'] for x in infos if x['USED']]))
    result = combine_slits(
        [spec for spec, x in zip(specs, used) if x], wave, continuum_width(arc_fwhm), header
    )
    flux, good = result['FLUX'], result['NEXP'] > 0
    # The actual scatter between the bins
    chi = max(float(np.median([x['CHI'] for x in infos if x['USED']])), 1.)
    sigma = result['SIGMA'] * chi
    fwhm = measure_fwhm(wave, flux, good, arc_fwhm, model, signal_range)

    # The signal
    common = {
        'koaid': header['KOAID'], 'setup': setup, 'target': header['TARGET'],
        'date': header['DATE-OBS'], 'ut': header['UT'], 'exptime': header['EXPTIME'],
        'nslit': sum(used), 'fwhm': fwhm
    }
    masks = {name: np.zeros(nwave, dtype=bool) for name in ['SIGNAL', 'NEBULAR', 'UNKNOWN']}
    found = find_excess(wave, flux, sigma, good, fwhm, model, signal_range)
    nebula = header['KOAID'] in nebular
    rows = []
    empty = {key: 0. for key in REGION_KEYS}
    if found is None:
        rows.append({**common, 'kind': 'not covered', **empty, 'snr': 0.})
    else:
        for part in found['regions']:
            peak = wave[part][np.argmax(found['excess'][part])]
            if nebula and np.amin(np.absolute(np.array(NEBULAR_LINES) - peak)) < 0.5 * fwhm:
                # A line of the nebula, which is measured below
                masks['NEBULAR'] |= part
                continue
            masks['SIGNAL'] |= part
            rows.append({
                **common, 'kind': 'signal',
                **describe(wave, found['excess'], found['base'], found['error'], part),
                'snr': np.amax(found['snr'][part])
            })
        if not np.any(masks['SIGNAL']):
            inside = (wave > signal_range[0]) & (wave < signal_range[1])
            rows.append({
                **common, 'kind': 'none', **empty, 'snr': np.amax(found['snr'][inside])
            })
    if nebula:
        # The airglow is subtracted with the scale of the range of the signal
        scale = 0. if found is None else found['scale']
        regions, excess, base, error = mask_nebula(
            wave, flux - scale * blend_lines(model, wave, fwhm), sigma, good, fwhm,
            continuum_width(fwhm)
        )
        # The He I line cannot be told from the wing of the signal
        regions = [x for x in regions if not x[0][np.argmin(np.absolute(wave - 6679.99))]]
        for part, _ in regions:
            masks['NEBULAR'] |= part
        # The regions of neighboring lines overlap
        labels, number = label(masks['NEBULAR'])
        for i in range(1, number + 1):
            part = labels == i
            snr = [x[1] for x in regions if np.any(x[0] & part)]
            rows.append({
                **common, 'kind': 'nebular', **describe(wave, excess, base, error, part),
                'snr': max(snr, default=0.)
            })

    if header['KOAID'] in unknown and found is not None:
        part = np.absolute(wave - UNKNOWN_LINE) < 2. * fwhm
        masks['UNKNOWN'] |= part
        rows.append({
            **common, 'kind': 'unknown',
            **describe(wave, found['excess'], found['base'], found['error'], part),
            'snr': np.amax(found['snr'][part])
        })

    table = Table({
        'WAVE': wave, 'FLUX': flux.astype(np.float32), 'SIGMA': sigma.astype(np.float32),
        'NSLIT': result['NEXP'].astype(np.int16), **masks,
        'MASK': np.where(good, 0, 1).astype(np.int16)
    })
    table['WAVE'].unit = 'Angstrom'
    header['SKYUNIT'] = 'electron / (s Angstrom pixel)', 'Pixels along the slit'
    header['FWHM'] = round(fwhm, 2), 'Resolution from the airglow, Angstroms'
    header['ARCFWHM'] = round(arc_fwhm, 2), 'Resolution from the arc lines, Angstroms'
    header['CONTWID'] = continuum_width(fwhm), 'Running median for the continuum, Angstroms'
    # One row with the resolution, for combine
    summary = Table(rows=[{'WAVEMIN': 6690., 'WAVEMAX': 6745., 'FWHM': fwhm}])
    fits.HDUList([
        fits.PrimaryHDU(header=header), fits.BinTableHDU(table, name='SPEC'),
        fits.BinTableHDU(summary, name='ORDERS')
    ]).writeto(folder / 'stitched' / f'sky_{header["KOAID"]}.fits', overwrite=True)
    shifts = [x['SHIFT'] for x in infos if x['USED']]
    text = (
        f'{header["KOAID"]} {setup}: {sum(used)} of {len(used)} slits, shifts '
        f'{min(shifts):.1f} to {max(shifts):.1f} A, FWHM {fwhm:.1f} (arc {arc_fwhm:.1f}) A'
    )
    return rows, text


def main(args):
    """
    Process all exposures.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    """
    settings = SPECTROGRAPHS[args.spectrograph]
    files = find_exposures(
        settings['redux'], args.root / 'devsuite_inventory.ecsv',
        spectrographs=settings['names'], exclude=settings['exclude']
    )
    folder = args.root / args.spectrograph
    for name in ['exposures', 'stitched']:
        (folder / name).mkdir(parents=True, exist_ok=True)
    func = partial(
        process_exposure, wave_range=args.wave_range, signal_range=args.signal_range,
        nebular=args.nebular, unknown=args.unknown, bad_slits=settings['bad_slits'], folder=folder,
        model_file=args.root / 'keck_hires' / 'models' / 'sky_model_combined.fits'
    )
    rows = []
    with ProcessPoolExecutor(max_workers=args.nproc) as pool:
        for new, text in pool.map(func, files):
            rows += new
            print(text)
    table = Table(rows=rows)
    for name in ['center', 'peak', 'wmin', 'wmax', 'ew', 'ew_err', 'fwhm']:
        table[name].info.format = '.2f'
        table[name].unit = 'Angstrom'
    table['height'].info.format = '.3e'
    table['height'].unit = 'electron / (Angstrom pixel s)'
    table['snr'].info.format = '.1f'
    outfile = folder / 'signal_regions.ecsv'
    table.write(outfile, format='ascii.ecsv', overwrite=True)
    table[
        'koaid', 'setup', 'kind', 'center', 'peak', 'wmin', 'wmax', 'ew', 'ew_err', 'snr'
    ].pprint(max_lines=-1, max_width=-1)
    print(f'Wrote: {outfile}')


if __name__ == '__main__':
    main(get_parser().parse_args())
