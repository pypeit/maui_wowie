r"""
Find and mask the Maui Wowie signal in the sky spectra of Keck/ESI.

ESI does not resolve the lines of the signal, which are spaced by about 1.33
Angstroms, so they cannot be found one by one as with HIRES.  Instead, the sky
of each exposure is compared with the combined HIRES sky model, which has none
of the signal, at the resolution of ESI:

    1. the continuum is subtracted from both;
    2. the model is scaled to the OH lines on both sides of the signal, at
       6490-6680 and 6820-6950 Angstroms, with a scale that is linear in
       wavelength, because the blaze is not removed yet;
    3. the difference is smoothed to the resolution, and the regions with an
       excess above 5 sigma are masked, out to where it meets the noise, plus
       the width of a resolution element on both sides.

The three steps are repeated, because the signal raises the continuum the
first time.  The error includes 15% of the height of the airglow lines, as
their ratios vary.

The sky of a target with a nebula also has the lines of the nebula.  Those are
looked for at their known wavelengths, in all orders, and are kept apart.  Two of
them, [S II] 6718.3 and 6732.7 Angstroms, are in the range of the signal, so
that a bin can have both masks.

The masks are written to the columns ``SIGNAL`` and ``NEBULAR`` of the
``SPEC`` extension of the files made by :mod:`maui_wowie.sky_model.extract`.
The spectra are not changed.  The regions are listed in a table: ``kind``
(``signal`` or ``nebular``); the center of the excess and its highest point;
where the mask starts and ends; the height (electrons per second per pixel) and
the equivalent width with its error; and the largest signal-to-noise ratio.  The
equivalent width does not include the systematic error of the continuum.  An
exposure without an excess has one row with ``kind`` = ``none`` and the largest
signal-to-noise ratio at 6690-6745 Angstroms.

Run :mod:`maui_wowie.sky_model.combine` for ``keck_hires`` first.

Usage::

    conda run -n pypeit14 python -m maui_wowie.sky_model.excess
"""
import argparse
from pathlib import Path

from astropy.io import fits
from astropy.table import Table
import numpy as np
from scipy.ndimage import label

from maui_wowie.sky_model.combine import convolved_lines, line_scale, running_continuum
from maui_wowie.sky_model.extract import PRODUCTS, smooth_atlas, SPECTROGRAPHS
from maui_wowie.sky_model.signal_mask import matched_filter

#: Wavelengths of the OH lines to which the model is scaled (Angstroms)
SCALE_RANGES = [(6490., 6680.), (6820., 6950.)]

#: Lines of nebulae (vacuum, Angstroms): [O III], [N II], He I, H-alpha, [S II]
#: and [Ar III].
NEBULAR_LINES = [
    5008.24, 5756.19, 5877.25, 6549.86, 6564.61, 6585.27, 6679.99, 6718.29, 6732.67, 7067.13,
    7137.76
]

#: Columns of the table that describe a region
REGION_KEYS = ['center', 'peak', 'wmin', 'wmax', 'height', 'ew', 'ew_err']


def get_parser():
    """
    Construct the command-line argument parser.

    Returns
    -------
    parser : :class:`argparse.ArgumentParser`
        The parser.
    """
    parser = argparse.ArgumentParser(
        description='Mask the signal in the sky spectra that do not resolve it.'
    )
    parser.add_argument(
        '--spectrograph', choices=['keck_esi'], default='keck_esi', help='Spectrograph.'
    )
    parser.add_argument('--root', type=Path, default=PRODUCTS, help='Folder with the products.')
    parser.add_argument(
        '--paranal', type=Path,
        default=Path(
            '/Users/xavier/Projects/PypeIt/PypeIt/pypeit/data/sky_spec/paranal_sky.fits'
        ),
        help='Paranal sky atlas.'
    )
    parser.add_argument(
        '--wave_range', type=float, nargs=2, default=[6690., 6745.], metavar=('WMIN', 'WMAX'),
        help='Wavelength range of the signal.'
    )
    parser.add_argument(
        '--nebular', type=str, nargs='*', default=['ES.20210605'],
        help='Exposures in which to mask the lines of a nebula, by the start of the KOA '
             'identifier.  The default is WR 98a.'
    )
    parser.add_argument(
        '--outfile', type=Path, default=None,
        help='Table of the masked regions.  Default is signal_regions.ecsv in the folder of the '
             'spectrograph.'
    )
    return parser


def compare_order(
    wave, sky, sigma, good, fwhm, model, atlas, wave_range, width, threshold=5., edge=1.5,
    airglow_error=0.15
):
    """
    Find the excess of the sky over the HIRES model in one order.

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Evenly spaced wavelengths.
    sky, sigma : :class:`numpy.ndarray`
        Sky spectrum and its error.
    good : :class:`numpy.ndarray`
        Boolean array, True for the good bins.
    fwhm : :obj:`float`
        Resolution (Angstroms).
    model : :obj:`dict`
        The HIRES model on the same grid; see
        :func:`~maui_wowie.sky_model.combine.convolved_lines`.
    atlas : :class:`numpy.ndarray`
        Paranal atlas on the same grid, without its continuum.
    wave_range : :obj:`list` of :obj:`float`
        Where to look for the signal.
    width : :obj:`float`
        Width of the running median for the continuum (Angstroms).
    threshold : :obj:`float`, optional
        Lowest signal-to-noise ratio of an excess.
    edge : :obj:`float`, optional
        Signal-to-noise ratio at which the masked region ends.
    airglow_error : :obj:`float`, optional
        Uncertainty of the height of the airglow lines.

    Returns
    -------
    result : :obj:`dict`
        Arrays ``base`` (continuum), ``airglow`` (scaled model), ``excess``,
        ``error`` and ``snr``; the ``scale`` of the model at the center of
        ``wave_range``; and ``regions``, a list of boolean arrays that select
        the bins of each region.
    """
    step = wave[1] - wave[0]
    kernel = fwhm / 2.355 / step
    pad = int(np.ceil(fwhm / step))
    masked = np.zeros(wave.size, dtype=bool)
    for _ in range(4):
        use = good & np.logical_not(masked)
        base = running_continuum(wave, sky, use, width)
        scale = np.interp(
            wave, [np.mean(x) for x in SCALE_RANGES], [
                line_scale(wave, sky - base, model['lines'], atlas, use, scale_range=x)
                for x in SCALE_RANGES
            ]
        )
        airglow = scale * model['lines']
        excess = np.where(good, sky - base - airglow, 0.)
        error = np.sqrt(
            sigma**2 + (scale * model['sigma'])**2 + (airglow_error * np.absolute(airglow))**2
        )
        error = np.where(good, error, np.median(error[good]))
        snr = matched_filter(excess, error, kernel)[1]
        regions = []
        labels, number = label(snr > edge)
        for i in range(1, number + 1):
            part = labels == i
            top = wave[part][np.argmax(snr[part])]
            if np.amax(snr[part]) > threshold and wave_range[0] < top < wave_range[1]:
                regions.append(np.convolve(part, np.ones(2 * pad + 1), mode='same') > 0.5)
        new = np.zeros(wave.size, dtype=bool)
        for part in regions:
            new |= part
        if np.array_equal(new, masked):
            break
        masked = new
    return {
        'base': base, 'airglow': airglow, 'excess': excess, 'error': error, 'snr': snr,
        'scale': float(np.interp(np.mean(wave_range), wave, scale)), 'regions': regions
    }


def load_order(path, order, root, paranal, width):
    """
    Load the sky of one order with the HIRES model and the atlas on its grid.

    Parameters
    ----------
    path : :class:`pathlib.Path`
        File made by :mod:`maui_wowie.sky_model.extract`.
    order : :obj:`int`
        Echelle order.
    root : :class:`pathlib.Path`
        Folder with the products.
    paranal : :class:`pathlib.Path`
        Paranal sky atlas.
    width : :obj:`float`
        Width of the running median for the continuum (Angstroms).

    Returns
    -------
    data : :obj:`dict`
        The first arguments of :func:`compare_order`: ``wave``, ``sky``,
        ``sigma``, ``good``, ``fwhm``, ``model`` and ``atlas``.
    """
    spec = Table.read(path, hdu='SPEC')
    orders = Table.read(path, hdu='ORDERS')
    info = orders[orders['ORDER'] == order][0]
    part = spec[spec['ORDER'] == order]
    wave = np.array(part['WAVE'], dtype=float)
    power = (info['WAVEMIN'] + info['WAVEMAX']) / 2 / info['FWHM']
    model = convolved_lines(
        root / 'keck_hires' / 'models' / 'sky_model_combined.fits', wave, power, width
    )
    atlas = smooth_atlas(paranal, wave, power)
    atlas -= running_continuum(wave, atlas, np.ones(wave.size, dtype=bool), width)
    return {
        'wave': wave, 'sky': np.array(part['SKY'], dtype=float),
        # The actual scatter between the bins
        'sigma': np.array(part['SIGMA'], dtype=float) * max(info['CHI'], 1.),
        'good': np.array(part['MASK'] == 0), 'fwhm': float(info['FWHM']), 'model': model,
        'atlas': atlas
    }


def find_order(path, wave_range):
    """
    Find the order that covers the range of the signal.

    Parameters
    ----------
    path : :class:`pathlib.Path`
        File made by :mod:`maui_wowie.sky_model.extract`.
    wave_range : :obj:`list` of :obj:`float`
        Wavelength range.

    Returns
    -------
    order : :obj:`int`
        The order.
    """
    orders = Table.read(path, hdu='ORDERS')
    covers = (orders['WAVEMIN'] < wave_range[0]) & (orders['WAVEMAX'] > wave_range[1])
    if np.sum(covers) != 1:
        raise ValueError(f'{np.sum(covers)} orders of {path.name} cover the signal.')
    return int(orders['ORDER'][covers][0])


def mask_nebula(wave, sky, sigma, good, fwhm, width, threshold=5.):
    """
    Find the lines of a nebula in an order.

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Evenly spaced wavelengths.
    sky, sigma : :class:`numpy.ndarray`
        Sky spectrum and its error.  The airglow may be subtracted.
    good : :class:`numpy.ndarray`
        Boolean array, True for the good bins.
    fwhm : :obj:`float`
        Resolution (Angstroms).
    width : :obj:`float`
        Width of the running median for the continuum (Angstroms).
    threshold : :obj:`float`, optional
        Lowest signal-to-noise ratio of a line.

    Returns
    -------
    regions : :obj:`list` of :obj:`tuple`
        For each line, a boolean array that selects the bins within twice
        the resolution of the line, and the signal-to-noise ratio.
    excess, base, error : :class:`numpy.ndarray`
        Spectrum above the continuum, the continuum, and the error.
    """
    base = running_continuum(wave, sky, good, width)
    excess = np.where(good, sky - base, 0.)
    error = np.where(good, sigma, np.median(sigma[good]))
    snr = matched_filter(excess, error, fwhm / 2.355 / (wave[1] - wave[0]))[1]
    regions = []
    for line in NEBULAR_LINES:
        near = np.absolute(wave - line) < 0.5 * fwhm
        if np.any(near & good) and np.amax(snr[near]) > threshold:
            regions.append((np.absolute(wave - line) < 2. * fwhm, np.amax(snr[near])))
    return regions, excess, base, error


def describe(wave, excess, base, error, part):
    """
    Measure the excess in a region.

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Evenly spaced wavelengths.
    excess, base, error : :class:`numpy.ndarray`
        The excess, the continuum and the error of the excess.
    part : :class:`numpy.ndarray`
        Boolean array that selects the bins of the region.

    Returns
    -------
    values : :obj:`dict`
        The entries for the table; see :data:`REGION_KEYS`.
    """
    step = wave[1] - wave[0]
    positive = np.clip(excess[part], 0., None)
    return {
        'center': np.sum(positive * wave[part]) / np.sum(positive),
        'peak': wave[part][np.argmax(excess[part])], 'wmin': wave[part][0] - step / 2,
        'wmax': wave[part][-1] + step / 2, 'height': np.amax(excess[part]),
        'ew': np.sum((excess / base)[part]) * step,
        'ew_err': np.sqrt(np.sum((error / base)[part]**2)) * step
    }


def main(args):
    """
    Mask the signal in all exposures.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    """
    width = SPECTROGRAPHS[args.spectrograph]['continuum']
    folder = args.root / args.spectrograph
    files = sorted((folder / 'exposures').glob('sky_*.fits'))
    if len(files) == 0:
        raise FileNotFoundError(f'No sky spectra in {folder / "exposures"}.')
    rows = []
    for path in files:
        header = fits.getheader(path, 0)
        spec = Table.read(path, hdu='SPEC')
        orders = Table.read(path, hdu='ORDERS')
        order = find_order(path, args.wave_range)
        data = load_order(path, order, args.root, args.paranal, width)
        result = compare_order(**data, wave_range=args.wave_range, width=width)
        wave = data['wave']
        common = {
            'koaid': header['KOAID'], 'setup': header['SETUP'], 'target': header['TARGET'],
            'date': header['DATE-OBS'], 'ut': header['UT'], 'exptime': header['EXPTIME'],
            'scale': result['scale']
        }
        masks = {name: np.zeros(len(spec), dtype=bool) for name in ['SIGNAL', 'NEBULAR']}
        inside = np.flatnonzero(spec['ORDER'] == order)
        for part in result['regions']:
            masks['SIGNAL'][inside[part]] = True
            rows.append({
                **common, 'kind': 'signal', 'order': order,
                **describe(wave, result['excess'], result['base'], result['error'], part),
                'snr': np.amax(result['snr'][part])
            })
        if len(result['regions']) == 0:
            in_range = (wave > args.wave_range[0]) & (wave < args.wave_range[1])
            rows.append({
                **common, 'kind': 'none', 'order': order,
                **{key: 0. for key in REGION_KEYS}, 'snr': np.amax(result['snr'][in_range])
            })
        if any(header['KOAID'].startswith(x) for x in args.nebular):
            for info in orders:
                other = np.flatnonzero(spec['ORDER'] == info['ORDER'])
                part = spec[other]
                wave, sky = np.array(part['WAVE']), np.array(part['SKY'], dtype=float)
                if info['ORDER'] == order:
                    sky -= result['airglow']
                regions, excess, base, error = mask_nebula(
                    wave, sky, np.array(part['SIGMA'], dtype=float) * max(info['CHI'], 1.),
                    np.array(part['MASK'] == 0), info['FWHM'], width
                )
                for region, snr in regions:
                    masks['NEBULAR'][other[region]] = True
                    rows.append({
                        **common, 'kind': 'nebular', 'order': int(info['ORDER']),
                        **describe(wave, excess, base, error, region), 'snr': snr
                    })
        for name, mask in masks.items():
            spec[name] = mask
        with fits.open(path) as hdu:
            fits.HDUList([
                hdu[0], fits.BinTableHDU(spec, name='SPEC'), hdu['ORDERS']
            ]).writeto(path.with_suffix('.tmp'), overwrite=True)
        path.with_suffix('.tmp').replace(path)

    table = Table(rows=rows)
    for name in ['center', 'peak', 'wmin', 'wmax', 'ew', 'ew_err']:
        table[name].info.format = '.2f'
        table[name].unit = 'Angstrom'
    table['height'].info.format = table['scale'].info.format = '.3e'
    table['height'].unit = 'electron / (pixel s)'
    table['snr'].info.format = '.1f'
    outfile = args.outfile
    if outfile is None:
        outfile = folder / 'signal_regions.ecsv'
    table.write(outfile, format='ascii.ecsv', overwrite=True)
    table[
        'koaid', 'kind', 'order', 'center', 'peak', 'wmin', 'wmax', 'height', 'ew', 'ew_err', 'snr'
    ].pprint(max_lines=-1, max_width=-1)
    print(f'Wrote: {outfile}')


if __name__ == '__main__':
    main(get_parser().parse_args())
