r"""
Combine the stitched sky spectra into sky models.

Two kinds of model are made:

    - one per setup, at the resolution of the setup; and
    - for Keck/HIRES, one from all exposures of the mosaic detector, at a
      common resolution.

Every exposure is split into its continuum and what is above it (the lines).  A
model is the median of the continua plus the median of the lines.  A plain
median of the spectra would have a step wherever the number of good exposures
changes, because the continuum differs between exposures.  Bins masked as Maui
Wowie signal are left out, and those from the outer 10% of an order (``MASK`` =
2) are only used where no exposure has better data.

For the combined model, the spectra are divided by the area on the sky of a
pixel along the slit, which makes setups with different slits and binning
comparable, and are smoothed to the common resolution.  The median is weighted so
that every setup counts the same, apart from the noise.

Where the signal leaves too few exposures, the lines are taken from another
source.  For HIRES, this is the Paranal atlas, wherever fewer than
``MIN_EXPOSURES`` exposures are left.  The exposures of ``HS1700+6416`` do not
count for this in the combined model: they have weak bumps at 6702.9 and 6703.7
Angstroms that neither the atlas nor Keck/ESI shows.  For Keck/ESI and
Keck/LRIS, it is the combined HIRES model at the resolution of the exposures,
where no exposure is left.  The
source is scaled so that its airglow lines at 6600-6950 Angstroms match those of
the model (``FILLSCAL`` in the header).

Each model is a FITS file with images of the same length:

    - ``FLUX`` (primary) and ``WAVELENGTH`` (vacuum, observatory frame,
      Angstroms), like the archived sky spectra of PypeIt.  The unit of the flux
      is in the header; it is not flux calibrated.
    - ``SIGMA``: error of the flux from the noise of the exposures.  In bins
      filled from the atlas, the scatter between the two at 6600-6950 Angstroms.
    - ``CONTINUUM``: the continuum of the model.
    - ``P16`` and ``P84``: percentiles over the exposures of the lines, on the
      continuum of the model.  They are equal to ``FLUX`` if there is only one
      exposure or if the bin was filled.
    - ``NEXP`` and ``NNIGHT``: number of exposures and nights used.  In the
      filled bins, those of the source: 0 if it is the Paranal atlas.
    - ``PARANAL``: the Paranal atlas at the resolution of the model, in its own
      units.  The atlas has a resolving power of about 37000 and is not
      sharpened for models of higher resolution.
    - ``FLAGS``: bits defined in :data:`FLAG_BITS`; 0 is good.

and the table ``EXPOSURES`` of the exposures used.

Usage::

    conda run -n pypeit14 python -m maui_wowie.sky_model.combine keck_hires
    conda run -n pypeit14 python -m maui_wowie.sky_model.combine keck_esi
    conda run -n pypeit14 python -m maui_wowie.sky_model.combine keck_lris_red

The ESI and LRIS models need the combined HIRES model.
"""
import argparse
from pathlib import Path

from astropy.io import fits
from astropy.table import Table
import numpy as np
from scipy.ndimage import gaussian_filter1d, median_filter

from maui_wowie.sky_model.extract import smooth_atlas, smooth_resample, SPECTROGRAPHS

#: Smallest number of exposures without the signal for which a bin is not filled.
MIN_EXPOSURES = 3

#: Flags of the models.
FLAG_BITS = {
    'NODATA': 1,     # No exposure covers the bin; the flux is 0
    'TRIMMED': 2,    # Only data from the outer 10% of an order
    'FEW': 4,        # Fewer than MIN_EXPOSURES exposures
    'FILLED': 8,     # Lines from another source, because of the signal: poorly constrained
    'LAMP': 16,      # Line that is probably artificial light and not airglow
    'NEBULAR': 32    # An exposure was left out because of a line of a nebula at the target
}

#: Lines that are absent from or weak in the Paranal atlas and are not the
#: signal, with half of the width to flag (Angstroms): Hg I and Ne I.
LAMP_LINES = [(5462.27, 0.4), (7034.35, 0.4)]

#: Width of the slits of HIRES (arcseconds)
HIRES_SLITS = {
    'B2': 0.574, 'C1': 0.861, 'C2': 0.861, 'C5': 1.148
}

#: Width of the slits of ESI (arcseconds), by the start of the name of the setup
ESI_SLITS = {'1arc': 1.0, '75arc': 0.75, '50arc': 0.5}

#: Mean size of an ESI pixel along the slit (arcseconds); it varies by order
ESI_PIXEL = 0.154

#: Airglow lines per square arcsecond with the original detector of HIRES, in
#: units of those with the mosaic
ORIG_THROUGHPUT = 0.3

#: Wavelengths of the OH lines to which the filled lines are scaled (Angstroms)
SCALE_RANGE = (6600., 6950.)

#: Range with hardly any airglow lines around the signal (Angstroms)
QUIET_RANGE = (6610., 6820.)

#: Size of an unbinned HIRES pixel along the slit (arcseconds)
HIRES_PIXEL = 0.119

#: Size of a pixel of the original detector of HIRES along the slit (arcseconds)
HIRES_ORIG_PIXEL = 0.191


def get_parser():
    """
    Construct the command-line argument parser.

    Returns
    -------
    parser : :class:`argparse.ArgumentParser`
        The parser.
    """
    data = Path('/Users/xavier/Astronomy/data/MauiWowie/sky_model')
    parser = argparse.ArgumentParser(description='Combine the sky spectra into sky models.')
    parser.add_argument(
        'spectrograph', choices=['keck_hires', 'keck_esi', 'keck_lris_red'],
        help='Spectrograph to combine.'
    )
    parser.add_argument('--root', type=Path, default=data, help='Folder with the products.')
    parser.add_argument(
        '--paranal', type=Path,
        default=Path(
            '/Users/xavier/Projects/PypeIt/PypeIt/pypeit/data/sky_spec/paranal_sky.fits'
        ),
        help='Paranal sky atlas.'
    )
    parser.add_argument(
        '--exclude', type=str, nargs='+', default=['HI.19970509'],
        help='Exposures to leave out, by the start of the KOA identifier.  The default is the '
             'night in which the signal was first seen.'
    )
    parser.add_argument(
        '--uncounted', type=str, default='HI.20050702',
        help='HIRES exposures that are not enough by themselves to avoid filling in the lines '
             'of the combined model (HS1700+6416).'
    )
    parser.add_argument(
        '--no_continuum', type=str, nargs='+', default=['HI.20050702', 'HI.20160330'],
        help='HIRES exposures whose continuum is not used in the combined model: HS1700+6416, '
             'where it is nearly all background, and J1218+2951, where the object fills the '
             'slit.'
    )
    parser.add_argument(
        '--original', action='store_true',
        help='Also use the exposures with the original detector in the combined HIRES model.'
    )
    parser.add_argument(
        '--power', type=float, default=35000.,
        help='Resolving power of the combined HIRES model.'
    )
    return parser


def running_continuum(wave, flux, good, width):
    """
    Estimate the continuum of a spectrum with gaps.

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Evenly spaced wavelengths.
    flux : :class:`numpy.ndarray`
        Spectrum.
    good : :class:`numpy.ndarray`
        Boolean array, True for the bins to use.
    width : :obj:`float`
        Width of the running median (Angstroms).

    Returns
    -------
    base : :class:`numpy.ndarray`
        The continuum, interpolated over the gaps.
    """
    # The good bins are put side by side, so that a gap does not count
    size = max(int(width / (wave[1] - wave[0])), 3)
    base = median_filter(flux[good], size=min(size, np.sum(good)), mode='nearest')
    return np.interp(wave, wave[good], gaussian_filter1d(base, size / 4., mode='nearest'))


def weighted_quantiles(values, weights, quantiles):
    """
    Compute weighted quantiles along the first axis.

    Parameters
    ----------
    values : :class:`numpy.ndarray`
        Values; shape is (nexp, nwave).
    weights : :class:`numpy.ndarray`
        Weights, 0 for values to ignore; same shape.
    quantiles : :obj:`list` of :obj:`float`
        The quantiles, between 0 and 1.

    Returns
    -------
    result : :obj:`list` of :class:`numpy.ndarray`
        One array of length nwave per quantile; 0 where all weights are 0.
        With equal weights, the quantile 0.5 is the usual median.
    """
    srt = np.argsort(np.where(weights > 0, values, np.inf), axis=0)
    weights = np.take_along_axis(weights, srt, axis=0)
    values = np.take_along_axis(values, srt, axis=0)
    total = np.sum(weights, axis=0)
    # Fraction of the weight below the center of each value
    center = (np.cumsum(weights, axis=0) - weights / 2) / np.where(total > 0, total, 1.)
    number = np.sum(weights > 0, axis=0)
    column = np.arange(values.shape[1])
    result = []
    for quantile in quantiles:
        above = np.sum((center < quantile) & (weights > 0), axis=0)
        i = np.clip(above - 1, 0, np.maximum(number - 1, 0))
        j = np.clip(above, 0, np.maximum(number - 1, 0))
        width = center[j,column] - center[i,column]
        part = np.where(
            width > 0, (quantile - center[i,column]) / np.where(width > 0, width, 1.), 0.
        )
        part = np.clip(part, 0., 1.)
        value = values[i,column] + part * (values[j,column] - values[i,column])
        result.append(np.where(number > 0, value, 0.))
    return result


def load_exposure(path, width):
    """
    Load a stitched spectrum and separate the continuum.

    Parameters
    ----------
    path : :class:`pathlib.Path`
        File made by :mod:`maui_wowie.sky_model.stitch`.
    width : :obj:`float`
        Width of the running median for the continuum (Angstroms).

    Returns
    -------
    data : :obj:`dict`
        The ``header``; arrays ``wave``, ``lines`` (flux above the continuum),
        ``base`` (the continuum), ``sigma``, ``mask``, ``signal`` and
        ``nebular``; and ``power``, the median resolving power from the arc
        lines.  Bins with a nebular line, or with the unknown feature of
        LRIS, are also set in ``signal``, because they are treated in the same
        way.
    """
    spec = Table.read(path, hdu='SPEC')
    orders = Table.read(path, hdu='ORDERS')
    wave, flux, sigma = (np.array(spec[key], dtype=float) for key in ['WAVE', 'FLUX', 'SIGMA'])
    mask, signal = np.array(spec['MASK']), np.array(spec['SIGNAL'])
    nebular = np.zeros(wave.size, dtype=bool)
    if 'NEBULAR' in spec.colnames:
        nebular = np.array(spec['NEBULAR'])
        signal = signal | nebular
    if 'UNKNOWN' in spec.colnames:
        signal = signal | np.array(spec['UNKNOWN'])
    base = running_continuum(wave, flux, (mask == 0) & np.logical_not(signal), width)
    middle = np.array(orders['WAVEMIN'] + orders['WAVEMAX']) / 2
    known = np.array(orders['FWHM']) > 0
    return {
        'header': fits.getheader(path, 0), 'wave': wave, 'lines': flux - base, 'base': base,
        'sigma': sigma, 'mask': mask, 'signal': signal, 'nebular': nebular,
        'power': float(np.median(middle[known] / np.array(orders['FWHM'])[known]))
    }


def line_scale(wave, lines, reference, atlas, good, scale_range=SCALE_RANGE):
    """
    Measure the ratio of the airglow lines of two spectra.

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Wavelengths.
    lines, reference : :class:`numpy.ndarray`
        Spectra without their continua.
    atlas : :class:`numpy.ndarray`
        The Paranal atlas without its continuum, as the weight.  It has to be
        independent, because the noise in a weight made from either spectrum
        would bias the ratio.
    good : :class:`numpy.ndarray`
        Boolean array, True for the bins to use.
    scale_range : :obj:`tuple` of :obj:`float`, optional
        Wavelength range to use.

    Returns
    -------
    scale : :obj:`float`
        Factor by which to multiply ``reference``.
    """
    use = good & (wave > scale_range[0]) & (wave < scale_range[1])
    use &= atlas > 0.1 * np.percentile(atlas[use], 99)
    # Median over the bins of the lines, and then the ratio of the sums
    scale = np.median(lines[use]) / np.median(reference[use])
    for _ in range(3):
        resid = lines - scale * reference
        scatter = 1.4826 * np.median(np.absolute(resid[use]))
        # Leave out bad pixels
        keep = use & (np.absolute(resid) < 5. * scatter + 0.3 * np.absolute(lines))
        scale = np.sum((lines * atlas)[keep]) / np.sum((reference * atlas)[keep])
    if scale <= 0:
        raise ValueError('The airglow lines of the two spectra do not match.')
    return float(scale)


def combine(
    exposures, groups, fill=None, atlas=None, use_base=None, uncounted=None,
    min_left=MIN_EXPOSURES, level_range=None, fwhm=None, local_scales=()
):
    """
    Combine exposures that are on the same grid.

    Parameters
    ----------
    exposures : :obj:`list` of :obj:`dict`
        The exposures; see :func:`load_exposure`.
    groups : :obj:`list` of :obj:`str`
        The setup of each exposure.  All setups have the same weight.
    fill : :obj:`dict`, optional
        What to use in the bins with too few exposures without the signal:
        ``lines`` above the continuum, ``sigma``, ``covered`` (True where there
        are data), ``nexp`` and ``nnight``.  If ``sigma`` is None, the error is
        the scatter between the scaled lines and the exposures.  If ``fill`` is
        None, those bins keep what is left.
    atlas : :class:`numpy.ndarray`, optional
        Paranal atlas at the resolution of the exposures; needed for ``fill``.
    use_base : :class:`numpy.ndarray`, optional
        Boolean array, True for the exposures of which to use the continuum.
        By default, all.
    uncounted : :class:`numpy.ndarray`, optional
        Boolean array, True for the exposures that do not count when
        looking for bins with too few exposures.
    min_left : :obj:`int`, optional
        Use ``fill`` where the signal leaves fewer exposures.
    level_range : :obj:`tuple` of :obj:`float`, optional
        Range with hardly any airglow lines around the signal (Angstroms).  The
        filled lines are shifted to the level of the exposures in it.  At a
        low resolution, the running median does not get the level right.
    fwhm : :obj:`float`, optional
        Resolution (Angstroms), for the width of the flags of the lamp lines.
    local_scales : :obj:`tuple` of :obj:`tuple`, optional
        Wavelength ranges in which to scale the filled lines to the airglow lines
        in that range instead of those in :data:`SCALE_RANGE`, for spectra
        whose throughput varies with wavelength.

    Returns
    -------
    model : :obj:`dict`
        Arrays ``FLUX``, ``SIGMA``, ``CONTINUUM``, ``P16``, ``P84``, ``NEXP``,
        ``NNIGHT`` and ``FLAGS``; and ``FILLSCAL``, the scale of the filled
        lines (0 if there are none).
    """
    wave = exposures[0]['wave']
    lines, sigma, mask, signal, base = (
        np.array([item[key] for item in exposures])
        for key in ['lines', 'sigma', 'mask', 'signal', 'base']
    )
    if use_base is None:
        use_base = np.ones(len(exposures), dtype=bool)
    if uncounted is None:
        uncounted = np.zeros(len(exposures), dtype=bool)

    # The outer parts of the orders only where there is nothing else
    clean = np.logical_not(signal)
    nebular = np.any([item['nebular'] & (item['mask'] != 1) for item in exposures], axis=0)
    first = (mask == 0) & clean
    use = np.where(np.any(first, axis=0), first, (mask == 2) & clean)
    trimmed = np.logical_not(np.any(first, axis=0)) & np.any(use, axis=0)

    # Every setup has the same weight.  Noisy exposures count less, but a low
    # noise is no advantage beyond the median, as the airglow itself varies.
    groups = np.array(groups)
    noise = np.array([np.median(s[m == 0]) for s, m in zip(sigma, mask)])
    weight = np.zeros(lines.shape)
    for group in np.unique(groups):
        member = groups == group
        number = np.maximum(np.sum(use[member], axis=0), 1)
        weight[member] = use[member] / number
    weight /= (noise**2 + np.median(noise)**2)[:,None]
    middle, low, high = weighted_quantiles(lines, weight, [0.5, 0.16, 0.84])
    norm = np.sum(weight, axis=0)
    error = np.sqrt(np.sum(weight**2 * sigma**2, axis=0)) / np.where(norm > 0, norm, 1.)
    # A median is noisier than a mean
    error *= np.where(np.sum(use, axis=0) > 2, 1.25, 1.)

    # Continuum: the shapes are compared where all exposures have data
    span = np.array([
        (wave >= wave[m != 1][0]) & (wave <= wave[m != 1][-1]) for m in mask
    ])
    common = np.all(span[use_base], axis=0)
    if not np.any(common):
        raise ValueError('The exposures have no wavelengths in common.')
    ratio = np.array([np.median(b[common]) for b in base])
    if np.any(ratio[use_base] <= 0):
        raise ValueError('The continuum of an exposure is not positive.')
    base_weight = np.zeros(lines.shape)
    for group in np.unique(groups[use_base]):
        member = (groups == group) & use_base
        base_weight[member] = span[member] / np.sum(member)
    shape = weighted_quantiles(base / ratio[:,None], base_weight, [0.5])[0]
    level = weighted_quantiles(
        ratio[use_base][:,None], base_weight[use_base][:,[np.flatnonzero(common)[0]]], [0.5]
    )[0][0]
    covered = np.any(span[use_base], axis=0)
    step = wave[1] - wave[0]
    continuum = np.zeros(wave.size)
    continuum[covered] = level * gaussian_filter1d(shape[covered], 10. / step, mode='nearest')

    nexp = np.sum(use, axis=0)
    dates = np.array([item['header']['DATE-OBS'] for item in exposures])
    night = np.array([np.any(use[dates == date], axis=0) for date in np.unique(dates)])
    nnight = np.sum(night, axis=0)
    flags = np.zeros(wave.size, dtype=np.int16)
    flags[trimmed] |= FLAG_BITS['TRIMMED']
    # Bins that have too few exposures because of the signal
    lost = np.sum(use[np.logical_not(uncounted)], axis=0) < min_left
    lost &= np.any((signal & (mask != 1))[np.logical_not(uncounted)], axis=0)
    flags[nebular] |= FLAG_BITS['NEBULAR']
    fill_scale = 0.
    lost &= fill is not None
    if np.any(lost) and np.any(lost & fill['covered']):
        lost &= fill['covered']
        weight_atlas = atlas - running_continuum(wave, atlas, np.ones(wave.size, dtype=bool), 40.)
        compare = np.any(first, axis=0) & fill['covered']
        compare &= np.logical_not(np.any(signal, axis=0))
        fill_scale = line_scale(wave, middle, fill['lines'], weight_atlas, compare)
        scales = np.full(wave.size, fill_scale)
        for span in local_scales:
            inside = (wave > span[0]) & (wave < span[1])
            if np.any(inside & lost):
                scales[inside] = line_scale(
                    wave, middle, fill['lines'], weight_atlas, compare, scale_range=span
                )
        filled = scales * fill['lines']
        if level_range is not None:
            inside = (wave > level_range[0]) & (wave < level_range[1])
            nearby = inside & compare
            if np.any(inside & lost) and np.sum(nearby) > 3:
                # Linear in wavelength
                level_fit = np.polyfit(wave[nearby] - 6700., (middle - filled)[nearby], 1)
                filled = np.where(inside, filled + np.polyval(level_fit, wave - 6700.), filled)
        if fill['sigma'] is None:
            # The atlas has no errors
            compare &= (wave > SCALE_RANGE[0]) & (wave < SCALE_RANGE[1])
            fill_error = 1.4826 * np.median(np.absolute(middle - filled)[compare])
        else:
            fill_error = scales * fill['sigma']
        middle, low, high = (np.where(lost, filled, x) for x in [middle, low, high])
        error = np.where(lost, fill_error, error)
        nexp = np.where(lost, fill['nexp'], nexp)
        nnight = np.where(lost, fill['nnight'], nnight)
        flags[lost] = FLAG_BITS['FILLED'] | (flags[lost] & FLAG_BITS['NEBULAR'])
    else:
        lost[:] = False
    missing = ((nexp == 0) & np.logical_not(lost)) | np.logical_not(covered)
    few = np.sum(use, axis=0) < MIN_EXPOSURES
    flags[few & np.logical_not(missing)] |= FLAG_BITS['FEW']
    for line, half in LAMP_LINES:
        half = half if fwhm is None else max(half, fwhm)
        flags[np.absolute(wave - line) < half] |= FLAG_BITS['LAMP']
    flags[missing] = FLAG_BITS['NODATA']
    model = {
        'FLUX': continuum + middle, 'WAVELENGTH': wave, 'SIGMA': error, 'CONTINUUM': continuum,
        'P16': continuum + low, 'P84': continuum + high
    }
    for key in ['FLUX', 'SIGMA', 'CONTINUUM', 'P16', 'P84']:
        model[key] = np.where(missing, 0., model[key])
    model['NEXP'] = np.where(missing, 0, nexp)
    model['NNIGHT'] = np.where(missing, 0, nnight)
    model['FLAGS'] = flags
    model['FILLSCAL'] = fill_scale
    return model


def write_model(outfile, model, exposures, cards):
    """
    Write a model to disk.

    Parameters
    ----------
    outfile : :class:`pathlib.Path`
        Output file.
    model : :obj:`dict`
        The model; see :func:`combine`.  Also has the ``PARANAL`` atlas.
    exposures : :obj:`list` of :obj:`dict`
        The exposures used.
    cards : :obj:`dict`
        Cards of the primary header: values, or tuples with a comment.
    """
    dates = {item['header']['DATE-OBS'] for item in exposures}
    header = fits.Header()
    for key, value in cards.items():
        header[key] = value
    header['WAVEREF'] = 'vacuum, observatory frame'
    header['NEXPTOT'] = len(exposures), 'Number of exposures'
    header['NNIGTOT'] = len(dates), 'Number of nights'
    header['EXPTTOT'] = sum(item['header']['EXPTIME'] for item in exposures), 'Seconds'
    header['FEWEXP'] = (
        len(exposures) < MIN_EXPOSURES, f'Model from fewer than {MIN_EXPOSURES} exposures'
    )
    header['FILLSCAL'] = round(model['FILLSCAL'], 4), 'Scale of the filled lines; 0 if none'
    header['EXTNAME'] = 'FLUX'
    hdus = [fits.PrimaryHDU(model['FLUX'].astype(np.float32), header=header)]
    for key in [
        'WAVELENGTH', 'SIGMA', 'CONTINUUM', 'P16', 'P84', 'NEXP', 'NNIGHT', 'PARANAL', 'FLAGS'
    ]:
        kind = np.float32
        if key == 'WAVELENGTH':
            kind = np.float64
        elif key in ['NEXP', 'NNIGHT', 'FLAGS']:
            kind = np.int16
        hdus.append(fits.ImageHDU(model[key].astype(kind), name=key))
    for name, bit in FLAG_BITS.items():
        hdus[-1].header[f'B{name}'] = bit
    rows = [
        {
            key: item['header'][key]
            for key in ['KOAID', 'TARGET', 'SETUP', 'DATE-OBS', 'UT', 'EXPTIME', 'AIRMASS']
        } for item in exposures
    ]
    hdus.append(fits.BinTableHDU(Table(rows=rows), name='EXPOSURES'))
    fits.HDUList(hdus).writeto(outfile, overwrite=True)


def report(name, model):
    """
    Print a summary of a model.

    Parameters
    ----------
    name : :obj:`str`
        Name of the model.
    model : :obj:`dict`
        The model; see :func:`combine`.
    """
    flags, wave = model['FLAGS'], model['WAVELENGTH']
    covered = flags != FLAG_BITS['NODATA']
    filled = (flags & FLAG_BITS['FILLED']) > 0
    text = 'nothing filled'
    if np.any(filled):
        text = (
            f'{np.sum(filled) * (wave[1] - wave[0]):.1f} A filled between '
            f'{wave[filled][0]:.1f} and {wave[filled][-1]:.1f} (scale {model["FILLSCAL"]:.3g})'
        )
    print(
        f'{name}: {wave[covered][0]:.0f}-{wave[covered][-1]:.0f} A, {np.mean(covered):.0%} of '
        f'5000-7500 A covered, {np.mean((flags & FLAG_BITS["TRIMMED"]) > 0):.0%} from outer '
        f'parts, up to {np.amax(model["NEXP"][np.logical_not(filled)])} exposures, {text}'
    )


def pixel_area(header):
    """
    Compute the area on the sky of a HIRES pixel along the slit.

    Parameters
    ----------
    header : :class:`astropy.io.fits.Header`
        Header of the exposure.

    Returns
    -------
    area : :obj:`float`
        Area (square arcseconds).
    """
    binning = int(header['BINNING'].split(',')[1])
    size = HIRES_ORIG_PIXEL if header['INSTRUME'] == 'keck_hires_orig' else HIRES_PIXEL
    return HIRES_SLITS[header['DECKER']] * size * binning


def atlas_source(atlas, wave, width):
    """
    Get the lines of the Paranal atlas, to fill in those of a model.

    Parameters
    ----------
    atlas : :class:`numpy.ndarray`
        The atlas at the resolution of the model; see
        :func:`~maui_wowie.sky_model.extract.smooth_atlas`.
    wave : :class:`numpy.ndarray`
        Evenly spaced wavelengths of the model.
    width : :obj:`float`
        Width of the running median for the continuum (Angstroms).

    Returns
    -------
    fill : :obj:`dict`
        See :func:`combine`.  The ``lines`` are in the units of the atlas, and
        the numbers of exposures and nights are 0, because none are used.
    """
    everywhere = np.ones(wave.size, dtype=bool)
    return {
        'lines': atlas - running_continuum(wave, atlas, everywhere, width), 'sigma': None,
        'covered': everywhere, 'nexp': np.zeros(wave.size, dtype=int),
        'nnight': np.zeros(wave.size, dtype=int)
    }


def to_common(item, wave, power):
    """
    Put a HIRES exposure on the grid and at the resolution of the combined model.

    Parameters
    ----------
    item : :obj:`dict`
        The exposure; see :func:`load_exposure`.
    wave : :class:`numpy.ndarray`
        Wavelengths of the model.
    power : :obj:`float`
        Resolving power of the model.

    Returns
    -------
    new : :obj:`dict`
        The exposure in electrons per second per Angstrom per square arcsecond.
    """
    area = pixel_area(item['header'])
    if item['header']['INSTRUME'] == 'keck_hires_orig':
        # Lower throughput than the mosaic
        area *= ORIG_THROUGHPUT
    kernel = wave * np.sqrt(max(power**-2 - item['power']**-2, 0.)) / 2.355
    new = {
        'header': item['header'], 'wave': wave, 'power': power,
        'base': np.interp(wave, item['wave'], item['base']) / area
    }
    # The signal is left out here, so that it does not leak into other bins
    clean = np.logical_not(item['signal'])
    first, second = (
        smooth_resample(
            item['wave'], item['lines'] / area, item['sigma'] / area, use & clean, wave, kernel
        ) for use in [item['mask'] == 0, item['mask'] != 1]
    )
    step = item['wave'][1] - item['wave'][0]
    nearest = np.clip(
        np.round((wave - item['wave'][0]) / step).astype(int), 0, item['wave'].size - 1
    )
    new['lines'] = np.where(first[2], first[0], second[0])
    new['sigma'] = np.where(first[2], first[1], second[1])
    new['signal'], new['nebular'] = item['signal'][nearest], item['nebular'][nearest]
    new['mask'] = np.where(first[2], 0, np.where(second[2], 2, 1))
    new['mask'] = np.where(new['signal'], item['mask'][nearest], new['mask'])
    return new


def combine_setup(
    group, fill, area, paranal, outdir, width, min_left=MIN_EXPOSURES, fwhm=None,
    level_range=None, local_scales=()
):
    """
    Make the model of one setup, at its own resolution.

    Parameters
    ----------
    group : :obj:`list` of :obj:`dict`
        The exposures; see :func:`load_exposure`.
    fill : :obj:`dict`
        Lines for the bins lost to the signal; see :func:`combine`.  If None,
        they are from the Paranal atlas.
    area : :obj:`float`
        Area on the sky of a pixel along the slit (square arcseconds); 0 if
        unknown.
    paranal : :class:`pathlib.Path`
        Paranal sky atlas.
    outdir : :class:`pathlib.Path`
        Output folder.
    width : :obj:`float`
        Width of the running median for the continuum (Angstroms).
    min_left : :obj:`int`, optional
        Use ``fill`` where the signal leaves fewer exposures.
    fwhm : :obj:`float`, optional
        Resolution (Angstroms), if it is the same at all wavelengths.  By default,
        the resolving power is, and it is that of the first exposure.
    level_range, local_scales : :obj:`tuple`, optional
        See :func:`combine`.
    """
    header, wave, power = group[0]['header'], group[0]['wave'], group[0]['power']
    atlas_power, source = power, 'from the arc lines'
    if fwhm is not None:
        power, atlas_power, source = 6700. / fwhm, wave / fwhm, 'at 6700 A, from the airglow'
    setup = header['SETUP']
    if any(item['wave'].size != wave.size for item in group):
        raise ValueError(f'The exposures of {setup} are not on the same grid.')
    atlas = smooth_atlas(paranal, wave, atlas_power)
    if fill is None:
        fill = atlas_source(atlas, wave, width)
    model = combine(
        group, [setup] * len(group), fill=fill, atlas=atlas, min_left=min_left,
        level_range=level_range, fwhm=fwhm, local_scales=local_scales
    )
    model['PARANAL'] = atlas
    # Only the multi-slit spectrographs have these
    extra = {
        key: (header[key], header.comments[key])
        for key in ['DISPNAME', 'CENWAVE', 'DICHROIC', 'SLITWID', 'NSLIT'] if key in header
    }
    write_model(
        outdir / f'sky_model_{setup}.fits', model, group, {
            'INSTRUME': header['INSTRUME'], 'SETUP': setup, 'DECKER': header['DECKER'], **extra,
            'BINNING': (header['BINNING'], 'Spectral, spatial'),
            'FLUXUNIT': ('electron / (s Angstrom pixel)', 'Pixels along the slit'),
            'PIXAREA': (round(area, 4), 'Area of a pixel along the slit, arcsec2; 0=unknown'),
            'RESOLVE': (round(power), f'Resolving power, {source}'),
            'FWHM6700': (round(6700. / power, 3), 'Resolution at 6700 Angstroms')
        }
    )
    report(setup, model)


def convolved_lines(path, wave, power, width, use=None):
    """
    Get the lines of the combined HIRES model at a lower resolution.

    Parameters
    ----------
    path : :class:`pathlib.Path`
        The combined HIRES model.
    wave : :class:`numpy.ndarray`
        Evenly spaced wavelengths of the result.
    power : :obj:`float`, :class:`numpy.ndarray`
        Resolving power of the result; an array if it depends on the wavelength.
    width : :obj:`float`
        Width of the running median for the continuum (Angstroms).
    use : :class:`numpy.ndarray`, optional
        Boolean array, True for the bins from which to measure the continuum.
        By default, all.

    Returns
    -------
    fill : :obj:`dict`
        Arrays ``lines`` and ``sigma`` (per second per Angstrom per square
        arcsecond), ``covered``, ``nexp`` and ``nnight``; see :func:`combine`.
        The numbers are 0 where the HIRES model is from the atlas.  Unresolved lines raise the
        continuum at a low resolution; this pseudo-continuum is removed in the
        same way as in the spectra.
    """
    with fits.open(path) as hdu:
        fine = hdu['WAVELENGTH'].data.astype(float)
        lines = (hdu['FLUX'].data - hdu['CONTINUUM'].data).astype(float)
        sigma, nexp, nnight = (
            hdu[key].data.astype(float) for key in ['SIGMA', 'NEXP', 'NNIGHT']
        )
        covered = hdu['FLAGS'].data != FLAG_BITS['NODATA']
        kernel = wave * np.sqrt(power**-2 - hdu[0].header['RESOLVE']**-2) / 2.355
    lines, sigma, good = smooth_resample(fine, lines, sigma, covered, wave, kernel)
    lines -= running_continuum(wave, lines, good if use is None else good & use, width)
    nearest = np.clip(np.searchsorted(fine, wave), 0, fine.size - 1)
    return {
        'lines': np.where(good, lines, 0.), 'sigma': sigma, 'covered': good,
        'nexp': np.where(good, nexp[nearest], 0).astype(int),
        'nnight': np.where(good, nnight[nearest], 0).astype(int)
    }


def combine_hires(args):
    """
    Make the HIRES models.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    """
    width = SPECTROGRAPHS['keck_hires']['continuum']
    folder = args.root / 'keck_hires'
    files = [
        path for path in sorted((folder / 'stitched').glob('sky_*.fits'))
        if not any(path.stem[4:].startswith(x) for x in args.exclude)
    ]
    exposures = [load_exposure(path, width) for path in files]
    outdir = folder / 'models'
    outdir.mkdir(exist_ok=True)

    # One model per setup, in electrons per second per Angstrom per pixel
    names = np.array([item['header']['SETUP'] for item in exposures])
    for setup in np.unique(names):
        group = [item for item, name in zip(exposures, names) if name == setup]
        combine_setup(group, None, pixel_area(group[0]['header']), args.paranal, outdir, width)

    # The combined model, in electrons per second per Angstrom per arcsec2
    mosaic = [
        x for x in exposures
        if x['header']['INSTRUME'] == 'keck_hires' or args.original
    ]
    wave = 5000. + 0.03 * (np.arange(int(2500. / 0.03)) + 0.5)
    smoothed = [to_common(item, wave, args.power) for item in mosaic]
    uncounted = np.array([x['header']['KOAID'].startswith(args.uncounted) for x in smoothed])
    no_base = np.array([
        any(x['header']['KOAID'].startswith(y) for y in args.no_continuum)
        or x['header']['INSTRUME'] == 'keck_hires_orig' for x in smoothed
    ])
    atlas = smooth_atlas(args.paranal, wave, args.power)
    fill = atlas_source(atlas, wave, width)
    model = combine(
        smoothed, [x['header']['SETUP'] for x in smoothed], fill=fill, atlas=atlas,
        use_base=np.logical_not(no_base), uncounted=uncounted
    )
    model['PARANAL'] = atlas
    write_model(
        outdir / 'sky_model_combined.fits', model, smoothed, {
            'INSTRUME': 'keck_hires', 'SETUP': 'combined',
            'FLUXUNIT': 'electron / (s Angstrom arcsec2)',
            'RESOLVE': (args.power, 'Resolving power'),
            'FWHM6700': (round(6700. / args.power, 3), 'Resolution at 6700 Angstroms')
        }
    )
    report('combined', model)


def combine_esi(args):
    """
    Make the ESI models, one per slit width.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    """
    width = SPECTROGRAPHS['keck_esi']['continuum']
    folder = args.root / 'keck_esi'
    exposures = [
        load_exposure(path, width) for path in sorted((folder / 'stitched').glob('sky_*.fits'))
    ]
    outdir = folder / 'models'
    outdir.mkdir(exist_ok=True)
    names = np.array([item['header']['SETUP'] for item in exposures])
    for setup in np.unique(names):
        group = [item for item, name in zip(exposures, names) if name == setup]
        fill = convolved_lines(
            args.root / 'keck_hires' / 'models' / 'sky_model_combined.fits', group[0]['wave'],
            group[0]['power'], width
        )
        area = ESI_SLITS[setup.split('_')[0]] * ESI_PIXEL
        combine_setup(group, fill, area, args.paranal, outdir, width, min_left=1)


def combine_lris(args):
    """
    Make the LRIS models, one per setup.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    """
    folder = args.root / 'keck_lris_red'
    files = sorted((folder / 'stitched').glob('sky_*.fits'))
    if len(files) == 0:
        raise FileNotFoundError(f'No spectra in {folder}.')
    headers = [fits.getheader(path, 0) for path in files]
    outdir = folder / 'models'
    outdir.mkdir(exist_ok=True)
    names = np.array([header['SETUP'] for header in headers])
    for setup in np.unique(names):
        member = np.flatnonzero(names == setup)
        # The same width for all exposures of a setup
        width = float(np.median([headers[i]['CONTWID'] for i in member]))
        fwhm = float(np.median([headers[i]['FWHM'] for i in member]))
        group = [load_exposure(files[i], width) for i in member]
        # The continuum of the source is measured outside of the signal, like
        # that of the exposures.  At this resolution the signal is as wide as
        # the running median, and the blended OH lines raise it.
        clean = np.logical_not(np.any([item['signal'] for item in group], axis=0))
        wave = group[0]['wave']
        fill = convolved_lines(
            args.root / 'keck_hires' / 'models' / 'sky_model_combined.fits', wave, wave / fwhm,
            width, use=clean & np.any([item['mask'] == 0 for item in group], axis=0)
        )
        area = group[0]['header']['SLITWID'] * group[0]['header']['PIXSIZE']
        local_scales = [(6480., QUIET_RANGE[0])]
        if group[0]['header']['DICHROIC'] == '680':
            # The throughput drops steeply below 6800 A, so that the bright lines
            # above it do not give the scale of the lines near the signal
            local_scales.append((6600., QUIET_RANGE[1]))
        combine_setup(
            group, fill, area, args.paranal, outdir, width, min_left=1, fwhm=fwhm,
            level_range=QUIET_RANGE, local_scales=local_scales
        )


def main(args):
    """
    Make the models.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    """
    if args.spectrograph == 'keck_hires':
        combine_hires(args)
    elif args.spectrograph == 'keck_esi':
        combine_esi(args)
    else:
        combine_lris(args)


if __name__ == '__main__':
    main(get_parser().parse_args())
