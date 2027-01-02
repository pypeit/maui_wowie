r"""
Stitch the orders of the echelle sky spectra into one spectrum per exposure.

The steps, for each exposure, are:

    1. Measure the blaze of every order from the flat field.
    2. Measure the background between the orders and subtract it.
    3. Divide the sky by the blaze and by the size of a pixel, which gives
       electrons per second per Angstrom.  "Per pixel" now only refers to the
       pixels along the slit.
    4. Mark the outer 10% at both ends of every order.
    5. Average the orders where they overlap, weighted by the inverse
       variance.  The bins of all orders are on one grid.  The only
       interpolation is over single empty bins, which occur where the bins are
       narrower than the pixels.

The blaze is measured from the raw flat and not from PypeIt's model of it.
The model is missing in the setups without pixel flats, and has spikes at the
gaps between detectors.  A smooth curve is fitted to the raw flat along the
center of each order.

The background is the light that also falls on the detector between the orders:
scattered light, dark current and errors of the overscan subtraction.  PypeIt
does not remove it by default.  It is comparable to the continuum of the sky in
most exposures, and it does not follow the blaze, so that dividing it by the
blaze would make adjacent orders disagree.  It has no effect on narrow lines.
In some setups the gaps between the bluest orders are too narrow, and the
nearest measured gap is used instead.

For ESI, PypeIt does subtract the scattered light, and steps 2 and 4 differ (see
:data:`~maui_wowie.sky_model.extract.SPECTROGRAPHS`): no background is subtracted,
because the light left between the orders is brighter than that in them, and an
order is only used where its blaze is above 35% of the peak.  There, the
additive light that is left matters least.

The flat is the product of the blaze, the response and the spectrum of the
lamp.  If every order were divided by its flat and scaled to its own peak,
adjacent orders would not match, because the lamp and the response change with
wavelength.  Instead, a smooth curve through the peaks of all the orders is
used as the scale.  The result is the count rate at the peak of the blaze; it
is not flux calibrated.

The output is one FITS file per exposure, with the primary header of the
extracted spectra and two binary tables:

    - ``SPEC``: ``WAVE`` (vacuum, observatory frame, Angstroms); ``FLUX`` and
      ``SIGMA`` (electrons per second per Angstrom per pixel along the slit);
      ``BKG`` (the background that was subtracted, in the units of ``FLUX``; add
      it to undo the subtraction; 0 for ESI); ``NORDER`` (number of orders averaged);
      ``INTERP`` (True where a single empty bin was filled from its
      neighbors); ``SIGNAL`` (True where the Maui Wowie signal is masked); and
      ``MASK``.
      ``MASK`` is 0 for good bins, 1 where there are no data (the spectra are
      0), and 2 where the only data are from the outer 10% of an order (the
      spectra are given).
    - ``ORDERS``: for each order, the wavelengths kept after the trim
      (``TRIMMIN``, ``TRIMMAX``); the lowest blaze between them
      (``BLAZEMIN``); the scatter of the flat about the fit (``BLAZE_RMS``);
      the fraction of the flat used in the fit (``BLAZE_USED``); the mean
      background and its error in electrons per second per pixel (``BKG``,
      ``BKG_ERR``); whether the background was measured next to the order
      (``BKG_LOCAL``); and the ratio of the stitched sky to that of the next
      order to the red where both are used, with its error (``JOIN``,
      ``JOIN_ERR``; both 0 if there is no overlap or if either is negative).

Files with a column ``NEBULAR`` (True where lines of a nebula around the target
are masked) keep it.

Run :mod:`maui_wowie.sky_model.signal_mask` (HIRES) or
:mod:`maui_wowie.sky_model.excess` (ESI) first.

Usage::

    conda run -n pypeit14 python -m maui_wowie.sky_model.stitch --spectrograph keck_esi
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

from astropy.io import fits
from astropy.table import Table
import numpy as np
from numpy.polynomial import Chebyshev
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import maximum_filter, median_filter

from pypeit.flatfield import FlatImages
from pypeit.spec2dobj import AllSpec2DObj

from maui_wowie.sky_model.extract import (
    find_exposures, koa_id, order_wavelengths, PRODUCTS, SPECTROGRAPHS
)


def get_parser():
    """
    Construct the command-line argument parser.

    Returns
    -------
    parser : :class:`argparse.ArgumentParser`
        The parser.
    """
    data = Path('/Users/xavier/Astronomy/data/MauiWowie')
    parser = argparse.ArgumentParser(description='Stitch the orders of the sky spectra.')
    parser.add_argument(
        '--spectrograph', choices=['keck_hires', 'keck_esi'], default='keck_hires',
        help='Spectrograph to stitch.'
    )
    parser.add_argument(
        '--indir', type=Path, default=None,
        help='Folder with the extracted sky spectra.  Default is <spectrograph>/exposures in '
             'the products folder.'
    )
    parser.add_argument(
        '--redux', type=Path, nargs='+', default=None,
        help='Folders with the reduced setups, in order of preference.  Default depends on the '
             'spectrograph.'
    )
    parser.add_argument(
        '--reference', type=Path,
        default=data / 'HIRES' / '1997-05-09_Q1645+5520' / 'keck_hires_orig_A',
        help='PypeIt reduction folder of the night in which the signal was first seen.'
    )
    parser.add_argument(
        '--inventory', type=Path, default=data / 'sky_model' / 'devsuite_inventory.ecsv',
        help='Inventory of the development-suite frames.'
    )
    parser.add_argument(
        '--wave_range', type=float, nargs=2, default=[5000., 7500.], metavar=('WMIN', 'WMAX'),
        help='Wavelength range; the same as used for the extraction.'
    )
    parser.add_argument(
        '--trim', type=float, default=0.1,
        help='Fraction of the order to trim at each end.'
    )
    parser.add_argument('--nproc', type=int, default=8, help='Number of parallel processes.')
    parser.add_argument(
        '--outdir', type=Path, default=None,
        help='Output folder.  Default is <spectrograph>/stitched in the products folder.'
    )
    return parser


def load_flat(folder):
    """
    Load the raw flat-field image of a reduced setup.

    Parameters
    ----------
    folder : :class:`pathlib.Path`
        PypeIt reduction folder.

    Returns
    -------
    image : :class:`numpy.ndarray`
        The flat, in counts.
    """
    files = sorted((folder / 'Calibrations').glob('Flat_*.fits'))
    if len(files) != 1:
        raise ValueError(f'Expected one flat in {folder}, found {len(files)}.')
    flat = FlatImages.from_file(files[0], chk_version=False)
    image = flat.illumflat_raw if flat.pixelflat_raw is None else flat.pixelflat_raw
    if image is None:
        raise ValueError(f'No raw flat in {files[0]}.')
    return image


def fit_blaze(wave, counts, degree=9, reject=4.):
    """
    Fit a smooth curve to the flat along an order.

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Wavelengths.
    counts : :class:`numpy.ndarray`
        Flat counts.
    degree : :obj:`int`, optional
        Degree of the Chebyshev series.
    reject : :obj:`float`, optional
        Reject the points further than this from the fit, in units of the
        scatter.

    Returns
    -------
    fit : :class:`numpy.polynomial.Chebyshev`
        The fit.
    rms : :obj:`float`
        Scatter of the points kept, relative to the fit.
    good : :class:`numpy.ndarray`
        Boolean array, True for the points kept.
    """
    # Leave out the gaps between detectors and the bad pixels next to them
    smooth = median_filter(counts, size=31, mode='nearest')
    good = (smooth > 0.02 * np.percentile(smooth, 95)) & (counts > 0)
    good &= np.absolute(counts - smooth) < 0.1 * np.maximum(smooth, 1.)
    for _ in range(10):
        fit = Chebyshev.fit(wave[good], counts[good], degree, domain=[wave[0], wave[-1]])
        model = fit(wave)
        resid = counts / np.where(model > 0, model, 1.) - 1.
        scatter = max(1.4826 * np.median(np.absolute(resid[good])), 0.002)
        keep = good & (np.absolute(resid) < reject * scatter)
        if np.array_equal(keep, good):
            break
        good = keep
    return fit, float(np.std(resid[good])), good


def measure_blaze(spec2d, image, orders, vel_shift, degree=9):
    """
    Measure the blaze of the orders of an exposure.

    Parameters
    ----------
    spec2d : :class:`~pypeit.spec2dobj.Spec2DObj`
        The reduced exposure, for the traces of the orders and wavelengths.
    image : :class:`numpy.ndarray`
        Raw flat.
    orders : :class:`astropy.table.Table`
        The ``ORDERS`` table of the exposure.
    vel_shift : :class:`numpy.ndarray`
        Offset of the wavelengths of each order that was corrected (Angstroms).
    degree : :obj:`int`, optional
        Degree of the fit.

    Returns
    -------
    blaze : :obj:`list` of :obj:`tuple`
        For each order: wavelengths and blaze, which is about 1 at the peak.
        The blaze is 0 where the fit is not constrained by the flat.
    rms : :obj:`list` of :obj:`float`
        For each order, the relative scatter of the flat about the fit.
    used : :obj:`list` of :obj:`float`
        For each order, the fraction of the flat used in the fit.
    """
    left, right, _ = spec2d.slits.select_edges()
    # The gaps between the detectors of a mosaic are 0 in the raw flat; the
    # pixels next to them are not reliable
    empty = maximum_filter(image <= 0, size=(1, 7))
    curves, rms, used, peak_wave, peak = [], [], [], [], []
    for order, shift in zip(orders['ORDER'], vel_shift):
        indx = np.where(spec2d.slits.ech_order == order)[0][0]
        wave, disp, _ = order_wavelengths(spec2d, order)
        # Median along the slit at every row.  A gap crosses the orders at an
        # angle, so that part of the slit often has data where the center has
        # none.
        columns = [
            left[:,indx] + x * (right - left)[:,indx] for x in np.linspace(0.1, 0.9, 33)
        ]
        columns = np.clip(np.round(columns).astype(int), 0, image.shape[1] - 1)
        samples = (np.arange(image.shape[0])[None,:], columns)
        counts = np.ma.median(
            np.ma.MaskedArray(image[samples], mask=empty[samples]), axis=0
        ).filled(0.)
        # Rows with a wavelength, in the sequence of order_wavelengths
        center = np.clip(
            np.round((left + right)[:,indx] / 2).astype(int), 0, image.shape[1] - 1
        )
        valid = np.flatnonzero(spec2d.waveimg[np.arange(image.shape[0]),center] > 0)
        counts = counts[valid[0]:valid[-1]+1]
        if spec2d.waveimg[valid[0],center[valid[0]]] > spec2d.waveimg[valid[-1],center[valid[-1]]]:
            counts = counts[::-1]
        # The peak has to be independent of the changing size of the pixels
        fit, scatter, good = fit_blaze(wave, counts / disp, degree=degree)
        # Do not extrapolate, or interpolate over wide gaps
        rows = np.arange(len(wave))
        kept = rows[good]
        nearest = np.clip(np.searchsorted(kept, rows), 1, len(kept) - 1)
        distance = np.minimum(
            np.absolute(rows - kept[nearest - 1]), np.absolute(rows - kept[nearest])
        )
        curve = np.where(distance < 0.01 * len(wave), fit(wave), 0.)
        curves.append((wave - shift, curve))
        rms.append(scatter)
        used.append(float(np.mean(good)))
        # Peak of the order, away from the ends
        inner = slice(len(wave) // 20, -len(wave) // 20)
        top = np.argmax(curve[inner])
        peak_wave.append(wave[inner][top])
        peak.append(curve[inner][top])

    # Smooth curve through the peaks: the lamp and the response
    srt = np.argsort(peak_wave)
    peak_wave, peak = np.array(peak_wave)[srt], np.array(peak)[srt]
    scale = PchipInterpolator(peak_wave, peak)
    blaze = [
        (wave, curve / scale(np.clip(wave, peak_wave[0], peak_wave[-1])))
        for wave, curve in curves
    ]
    return blaze, rms, used


def measure_background(spec2d, exptime, nblock=16, margin=4., min_margin=2., min_width=2.):
    """
    Measure the light between the orders.

    Parameters
    ----------
    spec2d : :class:`~pypeit.spec2dobj.Spec2DObj`
        The reduced exposure.
    exptime : :obj:`float`
        Exposure time (seconds).
    nblock : :obj:`int`, optional
        Number of blocks of rows in which the mean is taken.
    margin : :obj:`float`, optional
        Distance to keep from the edges of the slits (pixels).
    min_margin : :obj:`float`, optional
        Smallest distance to keep if the gap is narrow (pixels).
    min_width : :obj:`float`, optional
        Smallest usable width of a gap, without the margins (pixels).

    Returns
    -------
    column : :class:`numpy.ndarray`
        Center of the usable gaps at every row; shape is (nrow, ngap).
    level : :class:`numpy.ndarray`
        The background, in electrons per second per pixel; same shape.
    error : :class:`numpy.ndarray`
        Error of the mean background of each gap.
    """
    left, right, _ = spec2d.slits.select_edges()
    srt = np.argsort(np.median(left + right, axis=0))
    bitmask = spec2d.bpmmask.bitmask
    good = np.logical_not(
        bitmask.flagged(
            spec2d.bpmmask.mask,
            flag=[key for key in bitmask.keys() if key not in ['EXTRACT', 'OFFSLITS']]
        )
    )
    nrow, ncol = spec2d.sciimg.shape
    pixels = np.arange(ncol)[None,:]
    rows = np.linspace(-1., 1., nrow)
    blocks = np.array_split(np.arange(nrow), nblock)
    column, level, error = [], [], []
    for a, b in zip(srt[:-1], srt[1:]):
        start, end = right[:,a], left[:,b]
        width = np.median(end - start)
        pad = np.clip((width - min_width) / 2, min_margin, margin)
        if width - 2 * pad < min_width:
            continue
        use = good & (pixels > start[:,None] + pad) & (pixels < end[:,None] - pad)
        center, mean, sigma = [], [], []
        for block in blocks:
            values = np.sort(spec2d.sciimg[block][use[block]]) / exptime
            if len(values) < 50:
                continue
            # Mean of the central 80%.  A median is limited to the integer
            # electrons of the raw data.
            cut = len(values) // 10
            values = values[cut:-cut]
            center.append(np.mean(rows[block]))
            mean.append(np.mean(values))
            sigma.append(np.std(values) / np.sqrt(len(values)))
        if len(center) < nblock // 2:
            continue
        # Smooth along the gap
        center, mean, sigma = np.array(center), np.array(mean), np.array(sigma)
        keep = np.ones(len(center), dtype=bool)
        for _ in range(3):
            fit = Chebyshev.fit(center[keep], mean[keep], 2, domain=[-1., 1.])
            resid = mean - fit(center)
            scatter = max(1.4826 * np.median(np.absolute(resid[keep])), np.median(sigma))
            keep = np.absolute(resid) < 4 * scatter
        column.append((start + end) / 2)
        level.append(fit(np.clip(rows, center[0], center[-1])))
        error.append(np.std(resid[keep]) / np.sqrt(np.sum(keep)))
    if len(column) == 0:
        raise ValueError('No usable gaps between the orders.')
    return np.array(column).T, np.array(level).T, np.array(error)


def order_background(spec2d, order, column, level):
    """
    Interpolate the background to the center of an order.

    Parameters
    ----------
    spec2d : :class:`~pypeit.spec2dobj.Spec2DObj`
        The reduced exposure.
    order : :obj:`int`
        Echelle order.
    column, level : :class:`numpy.ndarray`
        Results of :func:`measure_background`.

    Returns
    -------
    background : :class:`numpy.ndarray`
        The background for the wavelengths given by
        :func:`~maui_wowie.sky_model.extract.order_wavelengths`.
    near : :obj:`list` of :obj:`int`
        Indices of the gaps used.
    local : :obj:`bool`
        Whether there is a usable gap next to the order.
    """
    left, right, _ = spec2d.slits.select_edges()
    indx = np.where(spec2d.slits.ech_order == order)[0][0]
    center = (left + right)[:,indx] / 2
    background = np.array([np.interp(x, c, v) for x, c, v in zip(center, column, level)])
    # The gap on either side, if it was measured
    middle = np.median(left + right, axis=0) / 2
    position = np.median(column, axis=0)
    after = np.searchsorted(position, middle[indx])
    near = [i for i in [after - 1, after] if 0 <= i < len(position)]
    others = np.delete(middle, indx)
    local = any(
        not np.any(
            (others > min(position[i], middle[indx])) & (others < max(position[i], middle[indx]))
        ) for i in near
    )
    # Same rows and sequence as order_wavelengths
    icenter = np.clip(np.round(center).astype(int), 0, spec2d.waveimg.shape[1] - 1)
    wave = spec2d.waveimg[np.arange(len(center)),icenter]
    valid = np.flatnonzero(wave > 0)
    background = background[valid[0]:valid[-1]+1]
    if wave[valid[0]] > wave[valid[-1]]:
        background = background[::-1]
    return background, near, local


def fill_single(part):
    """
    Fill the single empty bins of an order with the mean of their neighbors.

    Parameters
    ----------
    part : :class:`astropy.table.Table`
        The rows of the ``SPEC`` table of one order.  Modified in place.

    Returns
    -------
    filled : :class:`numpy.ndarray`
        Boolean array, True for the bins that were filled.
    """
    good = np.array(part['MASK'] == 0)
    filled = np.zeros(len(part), dtype=bool)
    # Only the bins with too few pixels, not those with too little of the slit
    filled[1:-1] = good[:-2] & good[2:] & np.array(part['MASK'] == 1)[1:-1]
    indx = np.flatnonzero(filled)
    for key in ['SKY', 'SIGMA']:
        part[key][indx] = (part[key][indx-1] + part[key][indx+1]) / 2
    for key in [name for name in ['SIGNAL', 'NEBULAR'] if name in part.colnames]:
        part[key][indx] = part[key][indx-1] | part[key][indx+1]
    part['MASK'][indx] = 0
    return filled


def join_ratio(first, second, nmin=30):
    """
    Compare two orders where they overlap.

    Parameters
    ----------
    first, second : :obj:`tuple`
        Bins, flux and error of the good bins of the two orders.
    nmin : :obj:`int`, optional
        Smallest number of bins in common.

    Returns
    -------
    ratio : :obj:`float`
        Ratio of the first to the second order; 0 if they do not overlap.
    error : :obj:`float`
        Error of the ratio.
    """
    _, i, j = np.intersect1d(first[0], second[0], return_indices=True)
    if len(i) < nmin:
        return 0., 0.
    # Leave out the bright lines, which are sensitive to the resolution
    mean = (first[1][i] + second[1][j]) / 2
    use = mean < np.percentile(mean, 90)
    a, b = np.mean(first[1][i][use]), np.mean(second[1][j][use])
    if a <= 0 or b <= 0:
        return 0., 0.
    da = np.sqrt(np.sum(first[2][i][use]**2)) / np.sum(use)
    db = np.sqrt(np.sum(second[2][j][use]**2)) / np.sum(use)
    return float(a / b), float(a / b * np.hypot(da / a, db / b))


def stitch_exposure(
    path, spec2d_file, wave_range, trim, outdir, settings, min_blaze=0.05
):
    """
    Stitch the orders of one exposure and write the spectrum to disk.

    Parameters
    ----------
    path : :class:`pathlib.Path`
        File made by :mod:`maui_wowie.sky_model.extract`.
    spec2d_file : :class:`pathlib.Path`
        PypeIt ``spec2d`` file of the same exposure.
    wave_range : :obj:`list` of :obj:`float`
        Wavelength range.
    trim : :obj:`float`
        Fraction of the order to trim at each end.
    outdir : :class:`pathlib.Path`
        Output folder.
    settings : :obj:`dict`
        Settings of the spectrograph; see
        :data:`~maui_wowie.sky_model.extract.SPECTROGRAPHS`.
    min_blaze : :obj:`float`, optional
        Do not use bins with a lower blaze.

    Returns
    -------
    outfile : :class:`pathlib.Path`
        The output file.
    orders : :class:`astropy.table.Table`
        Table of the orders.
    mask : :class:`numpy.ndarray`
        The mask of the stitched spectrum.
    """
    header = fits.getheader(path, 0)
    spec = Table.read(path, hdu='SPEC')
    orders = Table.read(path, hdu='ORDERS')
    if 'SIGNAL' not in spec.colnames:
        raise ValueError(f'{path.name} has no mask of the signal; run signal_mask first.')
    all_spec2d = AllSpec2DObj.from_fits(spec2d_file, chk_version=False)
    spec2d = all_spec2d[all_spec2d.detectors[0]]
    image = load_flat(spec2d_file.parents[1])
    blaze, rms, used = measure_blaze(spec2d, image, orders, np.array(orders['SHIFT']))
    exptime = float(fits.getheader(spec2d_file, 0)['EXPTIME'])
    if settings['background']:
        column, level, level_error = measure_background(spec2d, exptime)

    # Sums over the orders: first the trimmed orders, then their outer parts
    step = header['WAVESTEP']
    nwave = int(np.floor((wave_range[1] - wave_range[0]) / step + 1e-6))
    weight, total = np.zeros((2, nwave)), np.zeros((2, nwave))
    number = np.zeros((2, nwave), dtype=np.int16)
    masks = {
        name: np.zeros((2, nwave), dtype=bool) for name in ['SIGNAL', 'NEBULAR']
        if name in spec.colnames
    }
    interp = np.zeros((2, nwave), dtype=bool)
    pedestal = np.zeros((2, nwave))
    good_bins, limits, lowest, backgrounds = [], [], [], []
    for info, (blaze_wave, curve) in zip(orders, blaze):
        part = spec[spec['ORDER'] == info['ORDER']]
        filled = fill_single(part)
        wave = np.array(part['WAVE'])
        indx = np.round((wave - wave_range[0]) / step - 0.5).astype(int)
        factor = np.interp(wave, blaze_wave, curve)
        # The trim is a fraction of the full order, also if it is cut by the
        # wavelength range
        length = blaze_wave[-1] - blaze_wave[0]
        low, high = blaze_wave[0] + trim * length, blaze_wave[-1] - trim * length
        inside = (wave >= low) & (wave <= high) & (factor > settings['min_blaze'])
        good = np.array(part['MASK'] == 0) & (factor > min_blaze) & (part['SIGMA'] > 0)
        norm = np.maximum(factor, min_blaze) * np.array(part['DISP'])
        values = np.zeros(wave.size)
        backgrounds.append((0., 0., False))
        if settings['background']:
            values, near, local = order_background(spec2d, info['ORDER'], column, level)
            values = np.interp(wave, blaze_wave, values)
            backgrounds[-1] = np.mean(values), np.amax(level_error[near]), local
        flux = (np.array(part['SKY'], dtype=float) - values) / norm
        # SIGMA of the original detector is too large; use the actual scatter
        sigma = np.array(part['SIGMA'], dtype=float) * info['CHI'] / norm
        for i, use in enumerate([good & inside, good & np.logical_not(inside)]):
            bins = indx[use]
            weight[i,bins] += 1. / sigma[use]**2
            total[i,bins] += flux[use] / sigma[use]**2
            pedestal[i,bins] += (values / norm)[use] / sigma[use]**2
            number[i,bins] += 1
            for name, array in masks.items():
                array[i,bins] |= np.array(part[name])[use]
            interp[i,bins] |= filled[use]
        used_bins = good & (factor > settings['min_blaze'])
        good_bins.append((indx[used_bins], flux[used_bins], sigma[used_bins]))
        limits.append((low, high))
        measured = factor[inside & (factor > 0)]
        lowest.append(np.amin(measured) if len(measured) > 0 else 0.)

    # Use the outer parts only where there is nothing else
    layer = np.where(number[0] > 0, 0, 1)
    bins = np.arange(nwave)
    norder = number[layer,bins]
    mask = np.where(norder == 0, 1, np.where(layer == 1, 2, 0)).astype(np.int16)
    empty = norder == 0
    norm = np.where(empty, 1., weight[layer,bins])
    flux = total[layer,bins] / norm
    sigma = np.where(empty, 0., 1. / np.sqrt(norm))
    pedestal = pedestal[layer,bins] / norm

    # Quality of the joins; the orders are in order of wavelength
    joins = [join_ratio(a, b) for a, b in zip(good_bins[:-1], good_bins[1:])] + [(0., 0.)]
    orders['TRIMMIN'], orders['TRIMMAX'] = np.array(limits).T
    orders['BLAZEMIN'] = lowest
    orders['BLAZE_RMS'] = rms
    orders['BLAZE_USED'] = used
    orders['BKG'] = [item[0] for item in backgrounds]
    orders['BKG_ERR'] = [item[1] for item in backgrounds]
    orders['BKG_LOCAL'] = [item[2] for item in backgrounds]
    orders['JOIN'], orders['JOIN_ERR'] = np.array(joins).T

    table = Table({
        'WAVE': wave_range[0] + step * (bins + 0.5), 'FLUX': flux.astype(np.float32),
        'SIGMA': sigma.astype(np.float32), 'BKG': pedestal.astype(np.float32),
        'NORDER': norder, 'INTERP': interp[layer,bins],
        **{name: array[layer,bins] for name, array in masks.items()}, 'MASK': mask
    })
    table['WAVE'].unit = 'Angstrom'
    header['SKYUNIT'] = 'electron / (s Angstrom pixel)', 'Pixels along the slit'
    header['TRIM'] = trim, 'Fraction of each order trimmed at both ends'
    header['MINBLAZE'] = settings['min_blaze'], 'Lowest blaze used where orders overlap'
    header['BKGSUB'] = settings['background'], 'Light between the orders subtracted'
    outfile = outdir / path.name
    fits.HDUList([
        fits.PrimaryHDU(header=header), fits.BinTableHDU(table, name='SPEC'),
        fits.BinTableHDU(orders, name='ORDERS')
    ]).writeto(outfile, overwrite=True)
    return outfile, orders, mask


def main(args):
    """
    Stitch all exposures.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    """
    settings = SPECTROGRAPHS[args.spectrograph]
    indir, outdir = args.indir, args.outdir
    if indir is None:
        indir = PRODUCTS / args.spectrograph / 'exposures'
    if outdir is None:
        outdir = PRODUCTS / args.spectrograph / 'stitched'
    files = sorted(indir.glob('sky_*.fits'))
    if len(files) == 0:
        raise FileNotFoundError(f'No sky spectra in {indir}.')
    sources = []
    if args.spectrograph == 'keck_hires':
        sources = sorted((args.reference / 'Science').glob('spec2d_*.fits'))
    sources += find_exposures(
        settings['redux'] if args.redux is None else args.redux, args.inventory,
        spectrographs=settings['names']
    )
    sources = {koa_id(path): path for path in sources}
    spec2d_files = [sources[path.stem.split('_')[1]] for path in files]

    outdir.mkdir(parents=True, exist_ok=True)
    func = partial(
        stitch_exposure, wave_range=args.wave_range, trim=args.trim, outdir=outdir,
        settings=settings
    )
    with ProcessPoolExecutor(max_workers=args.nproc) as pool:
        for outfile, orders, mask in pool.map(func, files, spec2d_files):
            join = np.array(orders['JOIN'][orders['JOIN'] > 0])
            text = 'no joins'
            if len(join) > 0:
                text = f'joins {np.amin(join):.2f} to {np.amax(join):.2f}'
            print(
                f'{outfile.stem[4:]}: {len(orders)} orders, {np.mean(mask == 0):.0%} covered, '
                f'{np.mean(mask == 2):.0%} from the outer parts, {text}'
            )
    print(f'Wrote {len(files)} files to {outdir}')


if __name__ == '__main__':
    main(get_parser().parse_args())
