r"""
Extract the sky spectra of Keck/HIRES and Keck/ESI exposures reduced with PypeIt.

For every exposure and every echelle order that reaches into the wavelength
range, the pixels of the slit that are good and away from the object are binned
in wavelength.  Two spectra are recorded:

    - ``SKY``: the data, i.e., the science image minus the object model; and
    - ``SKYMODEL``: PypeIt's sky model, averaged over the same pixels.

``SKY`` is the spectrum to use.  The model is a smooth fit, which failed in
some orders; those have ``MODEL_OK`` set to False.

Wavelengths are vacuum wavelengths in the observatory frame: PypeIt's
heliocentric correction is removed.  The offset of each order from the airglow
lines of the Paranal sky atlas is measured, and corrected if significant.

There is one FITS file per exposure, with two binary tables:

    - ``SPEC``, one row per order and wavelength bin: ``ORDER``; ``WAVE``
      (Angstroms); ``SKY``, ``SKYMODEL`` and ``SIGMA`` (electrons per second
      per detector pixel); ``DISP``, the size of a pixel (Angstroms); ``NPIX``,
      the number of pixels averaged; ``COVER``, the fraction of the slit with
      good data; and ``MASK``, which is 0 for good bins, with bit 1 set where
      there are too few pixels (the spectra are then 0) and bit 2 where the
      slit coverage is too small.
    - ``ORDERS``, one row per order; see :func:`extract_order`.  ``OBJ_LIMIT``
      is the limit on the object model used by :func:`choose_slit`.
      ``OFFSET``, ``OFFSET_ERR`` and ``OFFSET_N`` are from
      :func:`airglow_offset`, and ``SHIFT`` and ``SHIFT_SRC`` from
      :func:`choose_shifts`.

The bins of all orders are on one grid, so that orders can be combined without
interpolation.  The metadata of the exposure are in the primary header.

The functions that are shared with the other scripts are also here, and the
settings that depend on the spectrograph; see :data:`SPECTROGRAPHS`.

Run :mod:`maui_wowie.sky_model.inventory` and
:mod:`maui_wowie.sky_model.run_devsuite` first.

Usage::

    conda run -n pypeit14 python -m maui_wowie.sky_model.extract --spectrograph keck_esi
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
import numpy as np
from numpy.polynomial import Polynomial
from scipy.ndimage import find_objects, label, median_filter
from scipy.signal import find_peaks

from pypeit.spec2dobj import AllSpec2DObj

#: Resolving power of the Paranal atlas, from the width of its airglow lines.
ATLAS_POWER = 37000.

#: Where the products and the PypeIt reductions are
PRODUCTS = Path('/Users/xavier/Astronomy/data/MauiWowie/sky_model')
REDUX_OUT = Path('/Users/xavier/Projects/PypeIt/PypeIt-development-suite/REDUX_OUT')

#: Settings that depend on the spectrograph:
#:
#:     - ``names``: names in the inventory; the detector of HIRES before 2004 is
#:       ``keck_hires_orig``.
#:     - ``redux``: folders with the reduced setups, in order of preference.  An
#:       exposure found in more than one folder is read from the first.
#:     - ``exclude``: exposures to leave out.  For ESI, those of WR 104 and
#:       WR 125, which have light of the star in the sky.
#:     - ``step``: width of the wavelength bins (Angstroms).  If None, the median
#:       size of a pixel of the exposure.
#:     - ``continuum``: width of the running median for the continuum
#:       (Angstroms).
#:     - ``resolved``: whether the airglow lines are at least as narrow as in the
#:       Paranal atlas.  If not, the atlas is smoothed to the resolution of the
#:       exposure.
#:     - ``max_error``, ``min_offset``: see :func:`choose_shifts`.
#:     - ``background``: whether to subtract the light between the orders before
#:       the orders are stitched.  For ESI, PypeIt already subtracts a model of
#:       the scattered light, and what is left between the orders is several times
#:       brighter than what is left in them.
#:     - ``min_blaze``: use an order only where its blaze is above this fraction of
#:       the peak, if another order covers the wavelength.  The orders of ESI
#:       overlap so much that nothing is lost.
#:
#: The multi-slit spectrographs (LRIS) are extracted by
#: :mod:`maui_wowie.sky_model.multislit`, which needs only some of these.  There
#: the width for the continuum depends on the resolution.
SPECTROGRAPHS = {
    'keck_hires': {
        'names': ('keck_hires', 'keck_hires_orig'),
        'redux': [
            PRODUCTS / 'REDUX_EXTRA' / 'keck_hires', REDUX_OUT / 'keck_hires',
            REDUX_OUT / 'keck_hires_orig'
        ],
        'exclude': (), 'step': None, 'continuum': 12., 'resolved': True, 'max_error': 0.01,
        'min_offset': 0.01, 'background': True, 'min_blaze': 0.
    },
    'keck_esi': {
        'names': ('keck_esi',), 'redux': [REDUX_OUT / 'keck_esi'],
        'exclude': ('ES.20210605.44946', 'ES.20210605.49525'), 'step': 0.25, 'continuum': 40.,
        'resolved': False, 'max_error': 0.04, 'min_offset': 0.03, 'background': False,
        'min_blaze': 0.35
    },
    'keck_lris_red': {
        'names': ('keck_lris_red', 'keck_lris_red_orig', 'keck_lris_red_mark4'),
        'redux': [
            root / name for root in [PRODUCTS / 'REDUX_EXTRA', REDUX_OUT]
            for name in ['keck_lris_red', 'keck_lris_red_orig', 'keck_lris_red_mark4']
        ],
        # Twilight, and the two 600/10000 long-slit setups, which start at 7300 A
        'exclude': (
            'LR.20061121.58034', 'LR.20051030.56068', 'r161027_0045', 'r220127_00123'
        ),
        'step': None, 'continuum': None, 'resolved': False,
        # Slits with poor wavelengths, by folder and detector (``spat_id``)
        'bad_slits': {
            'multi_400_8500_d560': {
                'DET01': (511, 561, 723, 927), 'DET02': (16, 90, 194, 268, 350, 527, 561)
            }
        }
    }
}


def get_parser():
    """
    Construct the command-line argument parser.

    Returns
    -------
    parser : :class:`argparse.ArgumentParser`
        The parser.
    """
    data = Path('/Users/xavier/Astronomy/data/MauiWowie')
    pypeit = Path('/Users/xavier/Projects/PypeIt')
    parser = argparse.ArgumentParser(
        description='Extract the sky spectra of exposures reduced with PypeIt.'
    )
    parser.add_argument(
        '--spectrograph', choices=['keck_hires', 'keck_esi'], default='keck_hires',
        help='Spectrograph to extract.'
    )
    parser.add_argument(
        '-s', '--setups', type=str, nargs='+', default=['all'],
        help='Setups to extract, given by the start of the folder names, or "all".'
    )
    parser.add_argument(
        '--redux', type=Path, nargs='+', default=None,
        help='Folders with the reduced setups.  An exposure found in more than one folder is '
             'read from the first.  Default depends on the spectrograph.'
    )
    parser.add_argument(
        '--reference', type=Path,
        default=data / 'HIRES' / '1997-05-09_Q1645+5520' / 'keck_hires_orig_A',
        help='PypeIt reduction folder of the night in which the signal was first seen (HIRES).'
    )
    parser.add_argument(
        '--inventory', type=Path, default=data / 'sky_model' / 'devsuite_inventory.ecsv',
        help='Inventory of the development-suite frames.'
    )
    parser.add_argument(
        '--paranal', type=Path,
        default=pypeit / 'PypeIt' / 'pypeit' / 'data' / 'sky_spec' / 'paranal_sky.fits',
        help='Paranal sky atlas.'
    )
    parser.add_argument(
        '--wave_range', type=float, nargs=2, default=[5000., 7500.], metavar=('WMIN', 'WMAX'),
        help='Wavelength range to extract.'
    )
    parser.add_argument(
        '--step', type=float, default=None,
        help='Width of the wavelength bins (Angstroms).  Default is 0.25 for ESI, and for HIRES '
             'the median pixel size of the exposure, to the nearest 0.01.'
    )
    parser.add_argument('--nproc', type=int, default=8, help='Number of parallel processes.')
    parser.add_argument(
        '--outdir', type=Path, default=None,
        help='Output folder.  Default is <spectrograph>/exposures in the products folder.'
    )
    return parser


def koa_id(path):
    """
    Get the KOA identifier of an exposure from the name of a PypeIt file.

    Parameters
    ----------
    path : :class:`pathlib.Path`
        PypeIt ``spec2d`` or ``spec1d`` file.

    Returns
    -------
    koaid : :obj:`str`
        The identifier, e.g., ``HI.20151102.33523``, or the name of the raw
        file if that is not from KOA, e.g., ``r170320_2084``.
    """
    return path.name.split('_', maxsplit=1)[1].split('-')[0]


def find_exposures(redux, inventory, spectrographs=('keck_hires',), exclude=()):
    """
    Find the ``spec2d`` files of the science exposures.

    Parameters
    ----------
    redux : :obj:`list` of :class:`pathlib.Path`
        Folders with the reduced setups, in order of preference.
    inventory : :class:`pathlib.Path`
        Inventory of the development-suite frames.
    spectrographs : :obj:`tuple` of :obj:`str`, optional
        Names of the spectrographs in the inventory; the detector of HIRES
        before 2004 is ``keck_hires_orig``.
    exclude : :obj:`tuple` of :obj:`str`, optional
        KOA identifiers of the exposures to leave out.

    Returns
    -------
    files : :obj:`list` of :class:`pathlib.Path`
        One file per exposure, sorted by KOA identifier and thus by time.
    """
    tbl = Table.read(inventory)
    # Science frames only: standards are flagged by frame type or by pointing
    use = (
        np.isin(tbl['spectrograph'], spectrographs) & (tbl['frametype'] == 'science')
        & np.logical_not(tbl['archive_std'])
    )
    science = {Path(name).name.split('.fits')[0] for name in tbl['filename'][use]}
    files = {}
    for root in redux:
        for path in sorted(root.glob('*/Science/spec2d_*.fits')):
            koaid = koa_id(path)
            if koaid in science and koaid not in files and koaid not in exclude:
                files[koaid] = path
    return [files[key] for key in sorted(files, key=lambda k: k.split('.')[1:])]


def continuum(spec, step, width=12.):
    """
    Estimate the continuum with a running median.

    Parameters
    ----------
    spec : :class:`numpy.ndarray`
        Spectrum on an even wavelength grid.
    step : :obj:`float`
        Step of the grid (Angstroms).
    width : :obj:`float`, optional
        Width of the running median (Angstroms).

    Returns
    -------
    base : :class:`numpy.ndarray`
        The continuum.
    """
    return median_filter(spec, size=min(int(width / step), spec.size), mode='nearest')


def load_contrast(path, wave):
    """
    Load the Paranal atlas as the contrast of the lines to the continuum.

    Parameters
    ----------
    path : :class:`pathlib.Path`
        The atlas; vacuum wavelengths.
    wave : :class:`numpy.ndarray`
        Evenly spaced wavelengths at which to sample the contrast.

    Returns
    -------
    contrast : :class:`numpy.ndarray`
        Height above the local continuum divided by the continuum.
    """
    with fits.open(path) as hdu:
        flux, atlas_wave = hdu[0].data.astype(float), hdu[1].data.astype(float)
    flux = np.interp(wave, atlas_wave, flux)
    base = continuum(flux, wave[1] - wave[0])
    return flux / base - 1.


def find_ghosts(wave, contrast, min_width=1., max_contrast=100., pad=0.3):
    """
    Find the instrumental ghosts in the Paranal atlas.

    The atlas has a broad bump, about 1.3 Angstroms wide, once per echelle
    order of the spectrograph (UVES) with which it was made, e.g., at 6617.9,
    6690.7 and 6765.1 Angstroms.  They are not airglow, which is narrow.

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Evenly spaced wavelengths.
    contrast : :class:`numpy.ndarray`
        Contrast of the atlas; see :func:`load_contrast`.
    min_width : :obj:`float`, optional
        Smallest width of a ghost at a contrast of 0.5 (Angstroms).
    max_contrast : :obj:`float`, optional
        Largest contrast of a ghost.  Only the airglow line at 5578.9
        Angstroms is brighter; it is so bright that its wings are broad.
    pad : :obj:`float`, optional
        Width to add on both sides (Angstroms).

    Returns
    -------
    ghosts : :obj:`list` of :obj:`tuple`
        First and last wavelength of each ghost.
    """
    regions, number = label(contrast > 0.5)
    ghosts = []
    for region in find_objects(regions, max_label=number):
        part = contrast[region[0]]
        if part.size * (wave[1] - wave[0]) > min_width and np.amax(part) < max_contrast:
            ghosts.append((wave[region[0]][0] - pad, wave[region[0]][-1] + pad))
    return ghosts


def smooth_resample(wave, flux, sigma, good, out_wave, kernel, min_weight=0.5):
    """
    Smooth a spectrum with a Gaussian and sample it on another grid.

    Bins that are not good are left out of the weighted mean.

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Evenly spaced wavelengths.
    flux, sigma : :class:`numpy.ndarray`
        Spectrum and its error.
    good : :class:`numpy.ndarray`
        Boolean array, True for the bins to use.
    out_wave : :class:`numpy.ndarray`
        Wavelengths of the result.
    kernel : :class:`numpy.ndarray`
        Standard deviation of the Gaussian at ``out_wave`` (Angstroms).
        Where it is below 0.4 bins, the spectrum is interpolated linearly.
    min_weight : :obj:`float`, optional
        Smallest fraction of the weight that has to be in good bins.

    Returns
    -------
    out_flux, out_sigma : :class:`numpy.ndarray`
        Spectrum and its error; 0 in the bad bins.  The error ignores that
        neighboring bins become correlated.
    out_good : :class:`numpy.ndarray`
        Boolean array of the bins with data.
    """
    step = wave[1] - wave[0]
    position = (out_wave - wave[0]) / step
    nearest = np.round(position).astype(int)
    smooth = kernel > 0.4 * step
    half = max(int(np.ceil(4. * np.amax(kernel) / step)), 1)
    total, norm, var, full = (np.zeros(out_wave.size) for _ in range(4))
    for offset in range(-half, half + 1):
        indx = nearest + offset
        inside = (indx >= 0) & (indx < wave.size)
        indx = np.clip(indx, 0, wave.size - 1)
        distance = np.absolute(indx - position)
        weight = np.where(
            smooth, np.exp(-0.5 * (distance * step / np.maximum(kernel, 1e-6))**2),
            np.maximum(1. - distance, 0.)
        )
        full += weight
        weight = weight * (inside & good[indx])
        total += weight * flux[indx]
        var += weight**2 * sigma[indx]**2
        norm += weight
    out_good = norm > min_weight * full
    safe = np.where(out_good, norm, 1.)
    return (
        np.where(out_good, total / safe, 0.), np.where(out_good, np.sqrt(var) / safe, 0.),
        out_good
    )


def smooth_atlas(path, wave, power):
    """
    Get the Paranal atlas at the resolution of a model.

    Parameters
    ----------
    path : :class:`pathlib.Path`
        The atlas.
    wave : :class:`numpy.ndarray`
        Wavelengths of the model.
    power : :obj:`float`, :class:`numpy.ndarray`
        Resolving power of the model; an array if it depends on the wavelength.

    Returns
    -------
    flux : :class:`numpy.ndarray`
        The atlas, without its ghosts, which are replaced by its continuum.
    """
    with fits.open(path) as hdu:
        flux, atlas_wave = hdu[0].data.astype(float), hdu[1].data.astype(float)
    fine = np.arange(wave[0] - 30., wave[-1] + 30., 0.02)
    flux = np.interp(fine, atlas_wave, flux)
    contrast = load_contrast(path, fine)
    base = flux / (1. + contrast)
    for start, end in find_ghosts(fine, contrast):
        inside = (fine > start) & (fine < end)
        flux[inside] = base[inside]
    kernel = wave * np.sqrt(np.maximum(power**-2 - ATLAS_POWER**-2, 0.)) / 2.355
    return smooth_resample(
        fine, flux, np.zeros(fine.size), np.ones(fine.size, dtype=bool), wave, kernel
    )[0]


def atlas_contrast(path, wave, power=None, width=12.):
    """
    Load the contrast of the Paranal atlas, without its ghosts.

    Parameters
    ----------
    path : :class:`pathlib.Path`
        The atlas.
    wave : :class:`numpy.ndarray`
        Evenly spaced wavelengths at which to sample the contrast.
    power : :obj:`float`, optional
        Resolving power to which to smooth the atlas.  By default it is not
        smoothed.
    width : :obj:`float`, optional
        Width of the running median for the continuum (Angstroms).

    Returns
    -------
    contrast : :class:`numpy.ndarray`
        Height above the local continuum divided by the continuum.
    """
    if power is not None:
        flux = smooth_atlas(path, wave, power)
        return flux / continuum(flux, wave[1] - wave[0], width=width) - 1.
    contrast = load_contrast(path, wave)
    for start, end in find_ghosts(wave, contrast):
        contrast[(wave > start) & (wave < end)] = 0.
    return contrast


def fit_atlas(spec, orders, atlas_wave, contrast, exclude):
    """
    Scale the lines of the Paranal atlas to a sky spectrum.

    Parameters
    ----------
    spec : :class:`astropy.table.Table`
        Sky spectra; see :mod:`maui_wowie.sky_model.extract`.
    orders : :obj:`list` of :obj:`int`
        Echelle orders to use.
    atlas_wave : :class:`numpy.ndarray`
        Wavelengths of the atlas.
    contrast : :class:`numpy.ndarray`
        Contrast of the atlas.
    exclude : :obj:`list` of :obj:`tuple`
        Wavelength ranges to leave out of the fit.

    Returns
    -------
    scale : :obj:`float`
        Height of the airglow lines in the units of the spectrum, for an atlas
        contrast of 1.
    """
    above, below = 0., 0.
    for order in orders:
        part = spec[(spec['ORDER'] == order) & (spec['MASK'] == 0)]
        if len(part) == 0:
            continue
        wave, sky, sigma = (np.array(part[x], dtype=float) for x in ['WAVE', 'SKY', 'SIGMA'])
        level = np.interp(wave, atlas_wave, contrast)
        # The continuum is removed first, because it is not flat along the order
        excess = sky - continuum(sky, np.median(np.diff(wave)))
        use = np.ones(wave.size, dtype=bool)
        for start, end in exclude:
            use &= (wave < start) | (wave > end)
        above += np.sum((level * excess / sigma**2)[use])
        below += np.sum((level**2 / sigma**2)[use])
    return max(above / below, 0.) if below > 0 else 0.


def wave_offset(wave, paranal, limit=0.6, nmin=4):
    """
    Measure the offset of the wavelengths of an order from the airglow.

    This compares a list of lines with the atlas.  :func:`airglow_offset` is
    more precise, but needs the spectrum.

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Wavelengths of the lines found in the order.
    paranal : :obj:`tuple`
        Wavelengths and contrast of the Paranal atlas.
    limit : :obj:`float`, optional
        Largest offset considered (Angstroms).
    nmin : :obj:`int`, optional
        Smallest number of matched lines for which an offset is measured.

    Returns
    -------
    offset : :obj:`float`
        Median of the measured minus the atlas wavelengths, or 0 if too few
        lines match.
    nmatch : :obj:`int`
        Number of matched lines.
    """
    # Only the atlas lines that are bright enough to be unambiguous
    peaks, _ = find_peaks(paranal[1], height=1., prominence=1.)
    atlas = paranal[0][peaks]
    if len(wave) == 0:
        return 0., 0
    diff = wave[:,None] - atlas[None,:]
    nearest = diff[np.arange(len(wave)),np.argmin(np.absolute(diff), axis=1)]
    nearest = nearest[np.absolute(nearest) < limit]
    if len(nearest) < nmin:
        return 0., len(nearest)
    return float(np.median(nearest)), len(nearest)


def slit_edges(spec2d, order):
    """
    Get the edges of an order or a slit.

    Parameters
    ----------
    spec2d : :class:`~pypeit.spec2dobj.Spec2DObj`
        The reduced exposure.
    order : :obj:`int`
        Echelle order or, for a multi-slit spectrograph, the ``spat_id`` of the
        slit.

    Returns
    -------
    left, right : :class:`numpy.ndarray`
        Edges in every row (pixels), with the shift that PypeIt measured between
        the flat and the exposure.
    """
    slits = spec2d.slits
    numbers = slits.spat_id if slits.ech_order is None else slits.ech_order
    indx = np.where(numbers == order)[0][0]
    flexure = None if spec2d.sci_spat_flexure is None else spec2d.sci_spat_flexure
    left, right, _ = slits.select_edges(flexure=flexure)
    return left[:,indx], right[:,indx]


def sky_pixels(spec2d, order, wave_edges, nspat):
    """
    Select the good pixels of one order and assign them to bins.

    The sky is the science image minus the object model.  Pixels are assigned
    to the order using the slit edges and not
    :func:`~pypeit.slittrace.SlitTraceSet.slit_img`, because the latter leaves
    out the slits that PypeIt flagged; order 53 is flagged in the data of UT
    1997-05-09 (no flat-field correction).

    Parameters
    ----------
    spec2d : :class:`~pypeit.spec2dobj.Spec2DObj`
        The reduced exposure.
    order : :obj:`int`
        Echelle order.
    wave_edges : :class:`numpy.ndarray`
        Edges of the wavelength bins.
    nspat : :obj:`int`
        Number of bins along the slit.

    Returns
    -------
    pixels : :obj:`dict`
        Arrays with one element per pixel: the ``sky``, PypeIt's sky ``model``,
        the object model (``obj``) and the variance (``var``), in counts; the
        indices of the wavelength bin (``iwave``) and of the bin along the slit
        (``ispat``); and whether the pixel is ``away`` from the object.
    image : :class:`numpy.ma.MaskedArray`
        Mean sky counts per pixel in each bin; shape is (nspat, nwave).  Bins
        without good pixels are masked.
    has_object : :obj:`bool`
        Whether PypeIt made an object model for this order.
    """
    left, right = (edge[:,None] for edge in slit_edges(spec2d, order))

    # Position along the slit, from 0 (left edge) to 1 (right edge)
    position = (np.arange(spec2d.sciimg.shape[1])[None,:] - left) / (right - left)
    # It is 0 if PypeIt was told to keep the observatory frame
    vel_corr = spec2d.vel_corr if spec2d.vel_corr else 1.
    wave = spec2d.waveimg / vel_corr

    # The EXTRACT flag only means that the optimal extraction rejected a pixel
    # because it did not match the object profile; keep those pixels
    bitmask = spec2d.bpmmask.bitmask
    good = np.logical_not(
        bitmask.flagged(
            spec2d.bpmmask.mask, flag=[key for key in bitmask.keys() if key != 'EXTRACT']
        )
    )
    use = (
        good & (position > 0) & (position < 1) & (wave > wave_edges[0])
        & (wave < wave_edges[-1])
    )
    sky = (spec2d.sciimg - spec2d.objmodel)[use].astype(float)
    iwave = np.digitize(wave[use], wave_edges) - 1
    ispat = np.minimum((position[use] * nspat).astype(int), nspat - 1)
    ivar = spec2d.ivarmodel[use].astype(float)
    var = np.where(ivar > 0, 1. / np.maximum(ivar, 1e-20), 0.)

    # Rectified image
    nwave = wave_edges.size - 1
    flat = ispat * nwave + iwave
    number = np.bincount(flat, minlength=nspat * nwave)
    total = np.bincount(flat, weights=sky, minlength=nspat * nwave)
    image = np.ma.MaskedArray(total / np.maximum(number, 1), mask=number == 0)
    image = image.reshape(nspat, nwave)

    # Slit positions away from the object: the mean object model is below 2%
    # of its peak
    profile = np.bincount(ispat, weights=spec2d.objmodel[use], minlength=nspat)
    profile = profile / np.maximum(np.bincount(ispat, minlength=nspat), 1)
    has_object = bool(np.amax(profile) > 0)
    if has_object:
        away = (profile < 0.02 * np.amax(profile))[ispat]
    else:
        # PypeIt made no object model for this order, so the object is still
        # in the image: use the faintest half of the slit.  The median over
        # wavelength is insensitive to the lines.
        profile = np.ma.median(image, axis=1)
        away = (profile <= np.ma.median(profile)).filled(False)[ispat]
    pixels = {
        'sky': sky, 'model': spec2d.skymodel[use].astype(float),
        'obj': spec2d.objmodel[use].astype(float), 'var': var, 'iwave': iwave, 'ispat': ispat,
        'away': away
    }
    return pixels, image, has_object


def keep_central(values, group, ngroup, trim=0.1):
    """
    Reject the lowest and highest values in every group.

    Parameters
    ----------
    values : :class:`numpy.ndarray`
        The values.
    group : :class:`numpy.ndarray`
        Index of the group of each value.
    ngroup : :obj:`int`
        Number of groups.
    trim : :obj:`float`, optional
        Fraction to reject at either end, rounded down to whole values, as in
        :func:`scipy.stats.trim_mean`.

    Returns
    -------
    keep : :class:`numpy.ndarray`
        Boolean array that selects the values that are kept.
    """
    number = np.bincount(group, minlength=ngroup)
    # Sort by group and then by value, to get the rank within the group
    srt = np.lexsort((values, group))
    first = np.cumsum(number) - number
    rank = np.empty(values.size, dtype=int)
    rank[srt] = np.arange(values.size) - first[group[srt]]
    cut = (trim * number).astype(int)
    return (rank >= cut[group]) & (rank < (number - cut)[group])


def rectify(spec2d, order, wave_edges, nspat):
    """
    Resample the sky of one order onto a grid of wavelength and slit position.

    Parameters
    ----------
    spec2d : :class:`~pypeit.spec2dobj.Spec2DObj`
        The reduced exposure.
    order : :obj:`int`
        Echelle order.
    wave_edges : :class:`numpy.ndarray`
        Edges of the wavelength bins.
    nspat : :obj:`int`
        Number of bins along the slit.

    Returns
    -------
    image : :class:`numpy.ma.MaskedArray`
        Mean sky counts per pixel in each bin; see :func:`sky_pixels`.
    spec : :class:`numpy.ma.MaskedArray`
        Sky spectrum: in each wavelength bin, the mean of the pixels away from
        the object, after trimming the lowest and highest 10%.  Bins with fewer
        than 8 pixels are masked.
    """
    pixels, image, _ = sky_pixels(spec2d, order, wave_edges, nspat)
    nwave = wave_edges.size - 1
    sky, iwave = pixels['sky'][pixels['away']], pixels['iwave'][pixels['away']]
    keep = keep_central(sky, iwave, nwave)
    kept = np.bincount(iwave[keep], minlength=nwave)
    total = np.bincount(iwave[keep], weights=sky[keep], minlength=nwave)
    few = np.bincount(iwave, minlength=nwave) < 8
    return image, np.ma.MaskedArray(total / np.maximum(kept, 1), mask=few)


def slit_profiles(spec2d, order, nspat, step=1.):
    """
    Measure the object and the sky along the slit of one order.

    Parameters
    ----------
    spec2d : :class:`~pypeit.spec2dobj.Spec2DObj`
        The reduced exposure.
    order : :obj:`int`
        Echelle order.
    nspat : :obj:`int`
        Number of bins along the slit.
    step : :obj:`float`, optional
        Width of the wavelength bins (Angstroms).

    Returns
    -------
    obj : :class:`numpy.ndarray`
        Median object model in each bin, in units of the median sky.
    sky : :class:`numpy.ndarray`
        Deviation of the sky in each bin from the median of the slit, in units
        of the median sky.  The sky is compared at the same wavelength, because
        a detector gap can leave different wavelengths in different parts of
        the slit.
    error : :class:`numpy.ndarray`
        Error of ``sky``; 0 where there are no data.
    """
    wave, _, _ = order_wavelengths(spec2d, order)
    edges = np.arange(wave[0], wave[-1], step)
    pixels, image, _ = sky_pixels(spec2d, order, edges, nspat)
    # Do not divide by a sky that is zero within the noise
    level = max(np.median(pixels['sky']), 0.1)
    # The median ignores the places where the object model failed
    obj = np.zeros(nspat)
    for i in range(nspat):
        inside = pixels['ispat'] == i
        if np.any(inside):
            obj[i] = np.median(pixels['obj'][inside])
    # Use the wavelengths at which at least half of the slit has data
    image = image[:,np.ma.count(image, axis=0) >= nspat / 2]
    diff = image - np.ma.median(image, axis=0)
    sky = np.ma.median(diff, axis=1)
    count = np.ma.count(diff, axis=1)
    error = 1.4826 * np.ma.median(np.ma.absolute(diff - sky[:,None]), axis=1)
    error = error.filled(0.) * 1.25 / np.sqrt(np.maximum(count, 1))
    return obj / level, sky.filled(0.) / level, error / level


def choose_slit(profiles, limits=(0.02, 0.05, 0.1), min_slit=0.25, tolerance=0.1):
    """
    Choose the part of the slit of each order in which to measure the sky.

    Three kinds of bins are left out: those with the object, i.e., with an
    object model above 2% of its peak, unless it is also below 2% of the sky;
    those in which the sky differs from the rest of the slit by more than 10%
    and 4 sigma (the ends of the slit in the red orders, and residuals of the
    object); and those without data.  An order without an object model uses the
    model of the nearest orders, because the object is still in its image.

    If the object fills so much of the slit that less than a quarter is left,
    the limit on the object model is raised to 5% and then 10%.

    Parameters
    ----------
    profiles : :obj:`list` of :obj:`tuple`
        For each order, the output of :func:`slit_profiles`.
    limits : :obj:`tuple` of :obj:`float`, optional
        Limits on the object model, relative to its peak and to the sky, in the
        order in which they are tried.
    min_slit : :obj:`float`, optional
        Fraction of the slit below which the next limit is tried.
    tolerance : :obj:`float`, optional
        Largest relative deviation of the sky.

    Returns
    -------
    regions : :obj:`list` of :class:`numpy.ndarray`
        For each order, a boolean array that selects the bins to use.
    used : :obj:`list` of :obj:`float`
        For each order, the limit that was used.
    """
    present = [np.amax(obj) > 0 for obj, _, _ in profiles]
    regions, used = [], []
    for i, (obj, sky, error) in enumerate(profiles):
        bad = (np.absolute(sky) > np.maximum(tolerance, 4. * error)) | (error == 0)
        for limit in limits:
            if present[i]:
                source = (obj > limit * np.amax(obj)) & (obj > limit)
            else:
                source = np.zeros(obj.size, dtype=bool)
                # Nearest order with a visible object on either side
                for side in [range(i - 1, -1, -1), range(i + 1, len(profiles))]:
                    near = [j for j in side if present[j] and np.amax(profiles[j][0]) > 0.1]
                    if len(near) > 0:
                        other = profiles[near[0]][0]
                        source |= other > limit * np.amax(other)
            region = np.logical_not(source | bad)
            if np.mean(region) >= min_slit:
                break
        regions.append(region)
        used.append(limit)
    return regions, used


def order_wavelengths(spec2d, order):
    """
    Get the wavelengths along the center of an order.

    Parameters
    ----------
    spec2d : :class:`~pypeit.spec2dobj.Spec2DObj`
        The reduced exposure.
    order : :obj:`int`
        Echelle order.

    Returns
    -------
    wave : :class:`numpy.ndarray`
        Wavelengths in the observatory frame, in increasing order.  Empty if
        PypeIt rejected the order, which leaves it without wavelengths.
    disp : :class:`numpy.ndarray`
        Size of a pixel in the dispersion direction (Angstroms).
    width : :obj:`float`
        Median width of the slit (pixels).
    """
    left, right = slit_edges(spec2d, order)
    nspec, nspat = spec2d.waveimg.shape
    rows = np.arange(nspec)
    center = np.clip(np.round((left + right) / 2).astype(int), 0, nspat - 1)
    wave = spec2d.waveimg[rows,center]
    # A polynomial bridges the pixels without a wavelength
    good = wave > 0
    if np.sum(good) < 100:
        return np.array([]), np.array([]), 0.
    fit = Polynomial.fit(rows[good], wave[good], 5)
    rows = np.arange(rows[good][0], rows[good][-1] + 1)
    # It is 0 if PypeIt was told to keep the observatory frame
    vel_corr = spec2d.vel_corr if spec2d.vel_corr else 1.
    wave, disp = fit(rows) / vel_corr, np.absolute(fit.deriv()(rows)) / vel_corr
    srt = np.argsort(wave)
    return wave[srt], disp[srt], float(np.median(right - left))


def airglow_offset(wave, sky, sigma, paranal, limit=0.6, cap=20., half=0.2, width=12.):
    """
    Measure the offset of a sky spectrum from the airglow lines of Paranal.

    The offset is first found by cross-correlation with the atlas.  Both
    spectra are expressed in units of the noise and capped, so that one very
    bright line cannot dominate, whether it is airglow or not.  It is then
    refined with the centroids of the single lines.

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Wavelengths of the good bins.
    sky : :class:`numpy.ndarray`
        Sky spectrum.
    sigma : :class:`numpy.ndarray`
        Error of the spectrum.
    paranal : :obj:`tuple`
        Wavelengths and contrast of the Paranal atlas.
    limit : :obj:`float`, optional
        Largest offset considered (Angstroms).
    cap : :obj:`float`, optional
        Cap of the spectra, in units of the noise.
    half : :obj:`float`, optional
        Half of the window for the centroid of a line (Angstroms).
    width : :obj:`float`, optional
        Width of the running median for the continuum (Angstroms).

    Returns
    -------
    offset : :obj:`float`
        Median of the measured minus the atlas wavelengths (Angstroms); 0 if
        no line is matched.
    error : :obj:`float`
        Error of the median, from the scatter of the lines; 0 if there are
        fewer than three lines.
    nline : :obj:`int`
        Number of lines used.
    """
    base = continuum(sky, np.median(np.diff(wave)), width=width)
    excess = sky - base
    # Scale the lines of the atlas to the exposure.  The ratio of the capped
    # signals is robust; the continuum is not a safe scale, because it can be
    # raised by moonlight or scattered light.
    level = np.interp(wave, paranal[0], paranal[1])
    bright = level > 1.
    if np.sum(bright) < 5:
        return 0., 0., 0
    scale = max(np.percentile(excess[bright], 75) / np.percentile(level[bright], 75), 0.)
    data = np.clip(excess / sigma, 0., cap)
    shifts = np.arange(-limit, limit + 0.005, 0.01)
    score = np.zeros(shifts.size)
    for i, shift in enumerate(shifts):
        model = np.interp(wave - shift, paranal[0], paranal[1]) * scale / sigma
        model = np.clip(model, 0., cap)
        score[i] = np.sum(data * model) / np.sqrt(max(np.sum(model**2), 1e-10))
    shift = shifts[np.argmax(score)]

    # Centroids over the same window in the data and in the atlas, so that a
    # blend of airglow lines has no effect
    peaks, _ = find_peaks(paranal[1], height=0.5, prominence=0.5)
    diff = []
    for line in paranal[0][peaks]:
        near = np.absolute(wave - line - shift) < half
        # The window has to be fully covered and the line detected
        if np.sum(near) < 1.75 * half / np.median(np.diff(wave)):
            continue
        signal = np.sum(excess[near])
        if signal < 7. * np.sqrt(np.sum(sigma[near]**2)):
            continue
        level = np.interp(wave[near] - shift, paranal[0], paranal[1])
        diff.append(
            np.sum(excess[near] * wave[near]) / signal
            - np.sum(level * wave[near]) / np.sum(level)
        )
    if len(diff) == 0:
        return 0., 0., 0
    median = np.median(diff)
    error = 0.
    if len(diff) >= 3:
        error = 1.4826 * np.median(np.absolute(diff - median)) * 1.25 / np.sqrt(len(diff))
    return float(shift + median), float(error), len(diff)


def extract_order(
    spec2d, order, exptime, wave_range, step, region, shift=0., min_slit=0.3
):
    """
    Extract the sky spectrum of one order.

    Parameters
    ----------
    spec2d : :class:`~pypeit.spec2dobj.Spec2DObj`
        The reduced exposure.
    order : :obj:`int`
        Echelle order.
    exptime : :obj:`float`
        Exposure time (seconds).
    wave_range : :obj:`list` of :obj:`float`
        Wavelength range to extract.  The bins start at the lower limit.
    step : :obj:`float`
        Width of the wavelength bins (Angstroms).
    region : :class:`numpy.ndarray`
        Boolean array that selects the bins along the slit to use; see
        :func:`choose_slit`.
    shift : :obj:`float`, optional
        Offset to subtract from the wavelengths (Angstroms).
    min_slit : :obj:`float`, optional
        Smallest fraction of the slit with good data.  Next to the gaps between
        detectors only a sliver of the slit is left, with unmasked bad pixels.

    Returns
    -------
    spec : :class:`astropy.table.Table`
        The spectrum, with the columns of the ``SPEC`` extension.  None if the
        order does not reach into the wavelength range or has no good bin.
    info : :obj:`dict`
        Entries for the ``ORDERS`` extension:  ``ORDER``; ``WAVEMIN`` and
        ``WAVEMAX``, the first and last good wavelength; ``NGOOD``, the number
        of good bins; ``FWHM``, the resolution from the arc lines (Angstroms);
        ``SLITFRAC``, the fraction of the slit used; ``HAS_OBJ``, whether there
        is an object model; ``MODEL_RATIO``, the ratio of the medians of the sky
        model and the data; ``CHI``, the scatter between adjacent bins of the
        data in units of ``SIGMA``, which is 1 if ``SIGMA`` is correct; and
        ``MODEL_OK``, whether the sky model agrees with the data to 5%.
    """
    center_wave, center_disp, width = order_wavelengths(spec2d, order)
    # Keep to the bins of the grid that is common to all orders
    low = max(center_wave[0] - shift, wave_range[0])
    high = min(center_wave[-1] - shift, wave_range[1])
    first = int(np.floor((low - wave_range[0]) / step + 1e-6))
    nwave = int(np.floor((high - wave_range[0]) / step + 1e-6)) - first
    if nwave * step < 5.:
        return None, None
    edges = wave_range[0] + step * np.arange(first, first + nwave + 1)
    wave = (edges[1:] + edges[:-1]) / 2
    # Shifting the bins and not the data avoids interpolation
    pixels, _, has_object = sky_pixels(spec2d, order, edges + shift, region.size)
    disp = np.interp(wave + shift, center_wave, center_disp)

    # Fraction of the slit with good data.  Smooth over a few bins, because the
    # number of pixels per bin fluctuates when the bins are about a pixel wide.
    number = np.bincount(pixels['iwave'], minlength=nwave)
    box = np.ones(5)
    number = np.convolve(number, box, mode='same') / np.convolve(np.ones(nwave), box, mode='same')
    cover = number / (width * step / disp)

    # Mean of the pixels in the chosen part of the slit, after rejecting the
    # lowest and highest 10%.  Use the same pixels for the model.
    away = region[pixels['ispat']] & (pixels['var'] > 0)
    sky, model, var, iwave = (pixels[key][away] for key in ['sky', 'model', 'var', 'iwave'])
    keep = keep_central(sky, iwave, nwave)
    npix = np.bincount(iwave[keep], minlength=nwave)
    norm = np.maximum(npix, 1)
    sky = np.bincount(iwave[keep], weights=sky[keep], minlength=nwave) / norm / exptime
    model = np.bincount(iwave[keep], weights=model[keep], minlength=nwave) / norm / exptime
    var = np.bincount(iwave[keep], weights=var[keep], minlength=nwave)
    sigma = np.sqrt(var) / norm / exptime

    few = npix < 4
    mask = few.astype(np.int16) + 2 * (cover < min_slit)
    for array in [sky, model, sigma]:
        array[few] = 0.
    good = mask == 0
    if np.sum(good) * step < 5.:
        return None, None

    # Compare the model with the data.  The scatter of the data about the model
    # is no test of SIGMA, because the model follows some of the noise.
    ratio = np.median(model[good]) / np.median(sky[good])
    chi = np.diff(sky[good]) / np.sqrt(sigma[good][1:]**2 + sigma[good][:-1]**2)
    chi = 1.4826 * np.median(np.absolute(chi))
    # The slits table may hold the orders in another sequence than the
    # wavelength solutions
    fwhm = spec2d.wavesol['measured_fwhm'][spec2d.wavesol['SpatOrderID'] == order]
    fwhm = float(fwhm[0]) * float(np.median(disp)) if len(fwhm) == 1 else 0.
    info = {
        'ORDER': int(order), 'WAVEMIN': wave[good][0], 'WAVEMAX': wave[good][-1],
        'NGOOD': int(np.sum(good)), 'FWHM': fwhm, 'SLITFRAC': float(np.mean(region)),
        'HAS_OBJ': has_object, 'MODEL_RATIO': float(ratio), 'CHI': float(chi),
        'MODEL_OK': bool(abs(ratio - 1.) < 0.05)
    }
    spec = Table({
        'ORDER': np.full(nwave, order, dtype=np.int16), 'WAVE': wave,
        'SKY': sky.astype(np.float32), 'SKYMODEL': model.astype(np.float32),
        'SIGMA': sigma.astype(np.float32), 'DISP': disp.astype(np.float32),
        'NPIX': npix.astype(np.int16), 'COVER': cover.astype(np.float32), 'MASK': mask
    })
    return spec, info


def choose_shifts(infos, max_error=0.01, min_offset=0.01):
    """
    Decide which wavelength offset to correct in each order.

    The measured offset is used if it is well measured and significant (3
    sigma).  The other orders get the velocity offset interpolated between the
    nearest orders that are well measured, so that neighboring orders agree
    where they overlap.  Offsets below 0.01 Angstroms, about the accuracy of
    the atlas, are ignored.

    Parameters
    ----------
    infos : :obj:`list` of :obj:`dict`
        One entry per order, with the measurement of :func:`airglow_offset` in
        ``OFFSET``, ``OFFSET_ERR`` and ``OFFSET_N``.  The offset to correct
        (``SHIFT``) and its origin (``SHIFT_SRC``: ``order``, ``interp`` or
        ``none``) are added in place.
    max_error : :obj:`float`, optional
        Largest error of a good measurement (Angstroms).
    min_offset : :obj:`float`, optional
        Smallest offset to correct (Angstroms).
    """
    numbers = np.array([info['ORDER'] for info in infos])
    middle = np.array([(info['WAVEMIN'] + info['WAVEMAX']) / 2 for info in infos])
    offset = np.array([info['OFFSET'] for info in infos])
    error = np.array([info['OFFSET_ERR'] for info in infos])
    well = np.array([info['OFFSET_N'] >= 5 for info in infos]) & (error < max_error)
    use = np.zeros(len(infos))
    if np.any(well):
        srt = np.argsort(numbers[well])
        use = middle * np.interp(numbers, numbers[well][srt], (offset / middle)[well][srt])
    significant = np.absolute(offset) > 3. * error
    use[well] = np.where(significant, offset, 0.)[well]
    for i, info in enumerate(infos):
        info['SHIFT'], info['SHIFT_SRC'] = 0., 'none'
        if abs(use[i]) > min_offset:
            info['SHIFT'] = float(use[i])
            info['SHIFT_SRC'] = 'order' if well[i] else 'interp'


def exposure_header(path, step):
    """
    Collect the metadata of an exposure.

    Parameters
    ----------
    path : :class:`pathlib.Path`
        PypeIt ``spec2d`` file.
    step : :obj:`float`
        Width of the wavelength bins (Angstroms).

    Returns
    -------
    header : :class:`astropy.io.fits.Header`
        Primary header of the output file.
    """
    source = fits.getheader(path, 0)
    start = Time(source['MJD'], format='mjd', scale='utc')
    header = fits.Header()
    header['KOAID'] = koa_id(path), 'KOA identifier'
    header['TARGET'] = source['TARGET']
    header['INSTRUME'] = source['PYP_SPEC'], 'PypeIt spectrograph'
    header['SETUP'] = path.parents[1].name
    header['DATE-OBS'] = start.isot.split('T')[0], 'UT date at the start'
    header['UT'] = start.isot.split('T')[1], 'UT time at the start'
    header['MJD'] = source['MJD'], 'At the start'
    header['EXPTIME'] = float(source['EXPTIME']), 'Seconds'
    for key, comment in [
        ('AIRMASS', ''), ('RA', 'J2000, degrees'), ('DEC', 'J2000, degrees'), ('AZ', 'Degrees'),
        ('EL', 'Degrees'), ('DECKER', 'Slit'), ('BINNING', 'Spectral,spatial (PypeIt order)'),
        ('ECHANGL', 'Echelle angle, degrees'), ('XDANGL', 'Cross-disperser angle, degrees'),
        ('PROGID', '')
    ]:
        if key in source:
            header[key] = source[key], comment
    header['WAVEREF'] = 'vacuum, observatory frame'
    header['WAVESTEP'] = step, 'Width of the wavelength bins, Angstroms'
    header['SKYUNIT'] = 'electron / (s pixel)', 'Unit of SKY, SKYMODEL and SIGMA'
    header['SPEC2D'] = path.name
    return header


def extract_exposure(path, wave_range, paranal, outdir, settings, step=None, nspat=24):
    """
    Extract the sky spectra of one exposure and write them to disk.

    Parameters
    ----------
    path : :class:`pathlib.Path`
        PypeIt ``spec2d`` file.
    wave_range : :obj:`list` of :obj:`float`
        Wavelength range to extract.
    paranal : :class:`pathlib.Path`
        Paranal sky atlas.
    outdir : :class:`pathlib.Path`
        Output folder.
    settings : :obj:`dict`
        Settings of the spectrograph; see :data:`SPECTROGRAPHS`.
    step : :obj:`float`, optional
        Width of the wavelength bins (Angstroms).  If None, the median pixel
        size, to the nearest 0.01.
    nspat : :obj:`int`, optional
        Number of bins along the slit used to locate the object and the ends
        of the slit.

    Returns
    -------
    outfile : :class:`pathlib.Path`
        The output file.
    orders : :class:`astropy.table.Table`
        Table of the orders.
    """
    all_spec2d = AllSpec2DObj.from_fits(path, chk_version=False)
    # HIRES has one mosaic (or one detector, before 2004) and ESI one detector
    spec2d = all_spec2d[all_spec2d.detectors[0]]
    exptime = float(fits.getheader(path, 0)['EXPTIME'])

    # Orders that reach into the range, and the size of the pixels
    numbers, sizes = [], []
    for order in spec2d.slits.ech_order:
        wave, disp, _ = order_wavelengths(spec2d, order)
        inside = (wave > wave_range[0]) & (wave < wave_range[1])
        if np.any(inside):
            numbers.append(order)
            sizes.append(np.median(disp[inside]))
    if step is None:
        step = float(np.round(np.median(sizes), 2))

    # Sample the atlas a little beyond the range, for lines near the ends
    fine = 0.01 if settings['resolved'] else 0.05
    grid = np.arange(wave_range[0] - 20, wave_range[1] + 20, fine)
    # Window for the centroids of the airglow lines, and the largest offset
    half, limit = 0.2, 0.6
    if settings['resolved']:
        contrast = atlas_contrast(paranal, grid, width=settings['continuum'])
    else:
        fwhm = np.median([
            spec2d.wavesol['measured_fwhm'][spec2d.wavesol['SpatOrderID'] == order][0] * size
            / np.median(order_wavelengths(spec2d, order)[0])
            for order, size in zip(numbers, sizes)
        ])
        contrast = atlas_contrast(paranal, grid, power=1. / fwhm, width=settings['continuum'])
        half, limit = 6500. * fwhm, 1.
    atlas = grid, contrast

    regions, limits = choose_slit([slit_profiles(spec2d, order, nspat) for order in numbers])

    # First pass, to measure the wavelength offsets
    specs, infos = [], []
    for order, region, obj_limit in zip(numbers, regions, limits):
        spec, info = extract_order(spec2d, order, exptime, wave_range, step, region)
        if spec is None:
            continue
        info['OBJ_LIMIT'] = obj_limit
        good = spec['MASK'] == 0
        info['OFFSET'], info['OFFSET_ERR'], info['OFFSET_N'] = airglow_offset(
            spec['WAVE'][good].data, spec['SKY'][good].data.astype(float),
            spec['SIGMA'][good].data.astype(float), atlas, limit=limit, half=half,
            width=settings['continuum']
        )
        specs.append(spec)
        infos.append(info)
    choose_shifts(
        infos, max_error=settings['max_error'], min_offset=settings['min_offset']
    )

    # Second pass, for the orders to be corrected
    for i, info in enumerate(infos):
        if info['SHIFT'] == 0.:
            continue
        spec, new = extract_order(
            spec2d, info['ORDER'], exptime, wave_range, step,
            regions[numbers.index(info['ORDER'])], shift=info['SHIFT']
        )
        if spec is None:
            raise ValueError(f'Order {info["ORDER"]} of {path.name} lost after the shift.')
        specs[i] = spec
        info.update(new)

    # Write
    orders = Table(rows=infos)
    data = Table({
        name: np.concatenate([spec[name].data for spec in specs]) for name in specs[0].colnames
    })
    data['WAVE'].unit = data['DISP'].unit = 'Angstrom'
    header = exposure_header(path, step)
    outfile = outdir / f'sky_{header["KOAID"]}.fits'
    fits.HDUList([
        fits.PrimaryHDU(header=header), fits.BinTableHDU(data, name='SPEC'),
        fits.BinTableHDU(orders, name='ORDERS')
    ]).writeto(outfile, overwrite=True)
    return outfile, orders


def main(args):
    """
    Extract the exposures.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    """
    settings = SPECTROGRAPHS[args.spectrograph]
    files = []
    if args.spectrograph == 'keck_hires':
        files = sorted((args.reference / 'Science').glob('spec2d_*-Q1645+5520_*.fits'))
    files += find_exposures(
        settings['redux'] if args.redux is None else args.redux, args.inventory,
        spectrographs=settings['names'], exclude=settings['exclude']
    )
    if 'all' not in args.setups:
        for setup in args.setups:
            if not any(path.parents[1].name.startswith(setup) for path in files):
                raise FileNotFoundError(f'No science exposures for setup {setup}.')
        files = [
            path for path in files
            if any(path.parents[1].name.startswith(setup) for setup in args.setups)
        ]
    outdir = args.outdir
    if outdir is None:
        outdir = PRODUCTS / args.spectrograph / 'exposures'
    outdir.mkdir(parents=True, exist_ok=True)
    func = partial(
        extract_exposure, wave_range=args.wave_range, paranal=args.paranal, outdir=outdir,
        settings=settings, step=settings['step'] if args.step is None else args.step
    )
    with ProcessPoolExecutor(max_workers=args.nproc) as pool:
        for path, (outfile, orders) in zip(files, pool.map(func, files)):
            shifted = orders['SHIFT_SRC'] != 'none'
            bad = orders['ORDER'][np.logical_not(orders['MODEL_OK'])]
            print(
                f'{outfile.name} {path.parents[1].name}: {len(orders)} orders, '
                f'{np.sum(shifted)} shifted, sky model failed in: '
                f'{" ".join(str(x) for x in bad)}'
            )
    print(f'Wrote {len(files)} files to {outdir}')


if __name__ == '__main__':
    main(get_parser().parse_args())
