r"""
Search the Keck/HIRES sky spectra for the Maui Wowie signal.

The signal is a set of narrow lines, spaced by about 1.33 Angstroms, that fill
the slit, vary between exposures and are absent from the Paranal sky atlas.
For every exposure and every echelle order in the wavelength range, the script

    1. makes the sky spectrum from the data (science image minus object model,
       away from the object), in the observatory frame;
    2. finds the narrow lines;
    3. flags the lines that match an airglow line of the Paranal atlas, after
       measuring the offset of the wavelengths of the order from the airglow
       lines themselves; and
    4. flags the runs of at least three other lines with the spacing of the
       comb.

The lines of all exposures are written to one table.  The spectra are not
saved.

With ``--models``, the same search is run on the sky models made by
:mod:`maui_wowie.sky_model.combine` instead of the exposures.

Run :mod:`maui_wowie.sky_model.run_devsuite` first.

Usage::

    conda run -n pypeit14 python -m maui_wowie.sky_model.search_comb
    conda run -n pypeit14 python -m maui_wowie.sky_model.search_comb --models
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

from astropy.io import fits
from astropy.table import Table
import numpy as np
from scipy.ndimage import median_filter
from scipy.signal import find_peaks

from pypeit.spec2dobj import AllSpec2DObj

from maui_wowie.sky_model.combine import FLAG_BITS
from maui_wowie.sky_model.extract import (
    atlas_contrast, ATLAS_POWER, continuum, find_exposures, koa_id, load_contrast, PRODUCTS,
    rectify, SPECTROGRAPHS, wave_offset
)
from maui_wowie.sky_model.multislit import continuum_width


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
    redux_out = pypeit / 'PypeIt-development-suite' / 'REDUX_OUT'
    parser = argparse.ArgumentParser(
        description='Search the HIRES sky spectra for the Maui Wowie signal.'
    )
    parser.add_argument(
        '--redux', type=Path, nargs='+',
        default=[data / 'sky_model' / 'REDUX_EXTRA' / 'keck_hires', redux_out / 'keck_hires'],
        help='Folders with the reduced setups of the mosaic detector, in order of preference.'
    )
    parser.add_argument(
        '--redux_orig', type=Path, default=redux_out / 'keck_hires_orig',
        help='Folder with the reduced setups of the original detector.'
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
        '--paranal', type=Path,
        default=pypeit / 'PypeIt' / 'pypeit' / 'data' / 'sky_spec' / 'paranal_sky.fits',
        help='Paranal sky atlas.'
    )
    parser.add_argument(
        '--wave_range', type=float, nargs=2, default=[5000., 7500.], metavar=('WMIN', 'WMAX'),
        help='Wavelength range to search.'
    )
    parser.add_argument(
        '--spacing', type=float, default=1.33, help='Spacing of the comb (Angstroms).'
    )
    parser.add_argument('--nproc', type=int, default=9, help='Number of parallel processes.')
    parser.add_argument(
        '--models', action='store_true',
        help='Search the sky models of --spectrograph instead of the exposures.'
    )
    parser.add_argument(
        '--spectrograph', choices=sorted(SPECTROGRAPHS), default='keck_hires',
        help='Spectrograph of the models.'
    )
    parser.add_argument(
        '--outfile', type=Path, default=None,
        help='Output table.  Default is comb_search.ecsv, or model_lines.ecsv for the models, in '
             'the folder of the spectrograph.'
    )
    return parser


def search_exposure(
    path, wave_range, paranal, spacing, step=0.1, threshold=5., min_slit=0.3
):
    """
    Find the narrow sky lines in one exposure.

    Parameters
    ----------
    path : :class:`pathlib.Path`
        PypeIt ``spec2d`` file.
    wave_range : :obj:`list` of :obj:`float`
        Wavelength range to search.
    paranal : :obj:`tuple`
        Wavelengths and contrast of the Paranal atlas.
    spacing : :obj:`float`
        Spacing of the comb (Angstroms).
    step : :obj:`float`, optional
        Width of the wavelength bins (Angstroms).
    threshold : :obj:`float`, optional
        Lowest prominence of a line, in units of the noise per bin.
    min_slit : :obj:`float`, optional
        Smallest fraction of the slit with good data for a bin to be used.
        Next to the gaps between detectors only a sliver of the slit is left,
        with unmasked bad pixels.

    Returns
    -------
    rows : :obj:`list` of :obj:`dict`
        One entry per line.
    cover : :obj:`list` of :obj:`tuple`
        For each order: the order and the wavelengths of its first and last
        bin with data.
    """
    all_spec2d = AllSpec2DObj.from_fits(path, chk_version=False)
    spec2d = all_spec2d[all_spec2d.detectors[0]]
    exptime = float(fits.getheader(path, 0)['EXPTIME'])
    left, right, _ = spec2d.slits.select_edges()
    vel_corr = 1. if spec2d.vel_corr is None else spec2d.vel_corr
    stamp = path.stem.split('_')[-1]
    columns = np.arange(spec2d.sciimg.shape[1])[None,:]

    rows, cover = [], []
    for i, order in enumerate(spec2d.slits.ech_order):
        # Wavelengths covered by the order
        inside = (columns > left[:,[i]]) & (columns < right[:,[i]]) & (spec2d.waveimg > 0)
        if not np.any(inside):
            continue
        limits = spec2d.waveimg[inside] / vel_corr
        start = max(np.floor(np.amin(limits)), wave_range[0])
        end = min(np.ceil(np.amax(limits)), wave_range[1])
        # Skip orders that hardly reach into the range
        if end - start < 5.:
            continue
        edges = np.arange(start, end + step / 2, step)
        wave = (edges[1:] + edges[:-1]) / 2
        image, spec = rectify(spec2d, order, edges, 24)
        good = (
            np.logical_not(np.ma.getmaskarray(spec))
            & (np.ma.count(image, axis=0) >= min_slit * image.shape[0])
        )
        if good.sum() < 50:
            continue
        cover.append((int(order), float(wave[good][0]), float(wave[good][-1])))

        wave, spec = wave[good], spec[good].filled(0.) / exptime
        found = find_lines(wave, spec, step, paranal, threshold)
        lines = [
            {
                'koaid': koa_id(path), 'setup': path.parents[1].name,
                'date': f'{stamp[:4]}-{stamp[4:6]}-{stamp[6:8]}', 'order': int(order), **line
            } for line in found
        ]
        flag_comb(lines, spacing)
        rows += lines
    return rows, cover


def find_lines(
    wave, spec, step, paranal, threshold=5., width=12., sigma=None, min_level=0.2, half=0.2
):
    """
    Find the narrow lines in a spectrum and match them to the airglow.

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Wavelengths of the good bins.
    spec : :class:`numpy.ndarray`
        Spectrum.
    step : :obj:`float`
        Width of the bins (Angstroms).
    paranal : :obj:`tuple`
        Wavelengths and contrast of the Paranal atlas.
    threshold : :obj:`float`, optional
        Lowest prominence of a line, in units of the noise per bin.
    width : :obj:`float`, optional
        Width of the running median for the continuum (Angstroms).
    sigma : :class:`numpy.ndarray`, optional
        Error of the spectrum.  The noise is not allowed below it.
    min_level : :obj:`float`, optional
        Lowest contrast of the atlas that counts as an airglow line.
    half : :obj:`float`, optional
        Largest distance to the atlas line (Angstroms).

    Returns
    -------
    lines : :obj:`list` of :obj:`dict`
        One entry per line.  ``comb`` is False; see :func:`flag_comb`.
    """
    base = continuum(spec, step, width=width)
    excess = spec - base
    # Running noise from the differences of adjacent bins, which are
    # insensitive to the lines; not allowed below the mean of the order
    diff = np.absolute(np.diff(spec, append=spec[-1]))
    noise = 1.4826 * median_filter(diff, size=min(301, diff.size), mode='nearest')
    noise = np.maximum(noise / np.sqrt(2.), 1.4826 * np.median(diff) / np.sqrt(2.))
    # A quantized, very faint sky can have no scatter at all
    noise = np.maximum(noise, 1e-6)
    if sigma is not None:
        noise = np.maximum(noise, sigma)

    peaks, _ = find_peaks(excess / noise, height=threshold, prominence=threshold, distance=4)
    offset, nmatch = wave_offset(wave[peaks], paranal)
    lines = []
    for j in peaks:
        contrast = excess[j] / max(base[j], noise[j])
        near = np.absolute(paranal[0] - wave[j] + offset) < half
        level = np.amax(paranal[1][near])
        lines.append({
            'wave': wave[j], 'height': excess[j], 'snr': excess[j] / noise[j],
            'contrast': contrast, 'paranal': level, 'offset': offset, 'nmatch': nmatch,
            # An atlas line at this wavelength, of comparable contrast
            'airglow': bool(level > min_level and contrast < 4. * level), 'comb': False
        })
    return lines


def flag_comb(lines, spacing, tolerance=0.1, nmin=3):
    """
    Flag the runs of evenly spaced lines that are not airglow.

    Parameters
    ----------
    lines : :obj:`list` of :obj:`dict`
        Lines of one order in order of wavelength; ``comb`` is set in place.
    spacing : :obj:`float`
        Spacing of the comb (Angstroms).
    tolerance : :obj:`float`, optional
        Largest deviation from the spacing (Angstroms).
    nmin : :obj:`int`, optional
        Smallest number of lines in a run.
    """
    other = [line for line in lines if not line['airglow']]
    for first in other:
        # Follow the comb to the red, one tooth at a time
        run = [first]
        while True:
            teeth = [
                line for line in other
                if abs(line['wave'] - run[-1]['wave'] - spacing) <= tolerance + 1e-6
            ]
            if len(teeth) == 0:
                break
            run.append(max(teeth, key=lambda line: line['height']))
        if len(run) >= nmin:
            for line in run:
                line['comb'] = True


def search_models(spectrograph, paranal, spacing, outfile):
    """
    Search the sky models of a spectrograph and write the lines to disk.

    Parameters
    ----------
    spectrograph : :obj:`str`
        Name of the spectrograph.
    paranal : :class:`pathlib.Path`
        Paranal sky atlas.
    spacing : :obj:`float`
        Spacing of the comb (Angstroms).
    outfile : :class:`pathlib.Path`
        Output table.
    """
    files = sorted((PRODUCTS / spectrograph / 'models').glob('sky_model_*.fits'))
    if len(files) == 0:
        raise FileNotFoundError(f'No models of {spectrograph}.')
    rows = []
    for path in files:
        with fits.open(path) as hdu:
            wave, spec, sigma = (
                hdu[key].data.astype(float) for key in ['WAVELENGTH', 'FLUX', 'SIGMA']
            )
            flags, nexp = hdu['FLAGS'].data, hdu['NEXP'].data
            power = hdu[0].header['RESOLVE']
        width = SPECTROGRAPHS[spectrograph]['continuum']
        if width is None:
            # It depends on the resolution
            width = continuum_width(6700. / power)
        # The models are less noisy than the exposures, so that fainter lines
        # of the atlas are seen
        fine = np.arange(wave[0] - 20, wave[-1] + 20, 0.05)
        atlas = fine, atlas_contrast(
            paranal, fine, power=power if power < ATLAS_POWER else None, width=width
        )
        # NEXP is 0 where the lines are from the atlas
        good = flags != FLAG_BITS['NODATA']
        found = find_lines(
            wave[good], spec[good], wave[1] - wave[0], atlas, width=width, sigma=sigma[good],
            min_level=0.1, half=max(0.2, 0.5 * 6700. / power)
        )
        flag_comb(found, spacing)
        for line in found:
            nearest = np.argmin(np.absolute(wave - line['wave']))
            rows.append({
                'model': path.stem[10:], **line, 'nexp': nexp[nearest], 'flags': flags[nearest]
            })
        text = [
            f'{x["wave"]:.2f}' for x in found if not x['airglow'] and 6690. < x['wave'] < 6745.
        ]
        print(
            f'{path.stem[10:]}: {len(found)} lines, {sum(not x["airglow"] for x in found)} not '
            f'airglow, {sum(x["comb"] for x in found)} comb; not airglow at 6690-6745 A: '
            f'{" ".join(text)}'
        )
    table = Table(rows=rows)
    for name, fmt in [
        ('wave', '.2f'), ('height', '.3e'), ('snr', '.1f'), ('contrast', '.2f'),
        ('paranal', '.2f'), ('offset', '.2f')
    ]:
        table[name].info.format = fmt
    table['wave'].unit = 'Angstrom'
    table.write(outfile, format='ascii.ecsv', overwrite=True)
    print(f'Wrote: {outfile} ({len(table)} lines, {len(files)} models)')


def main(args):
    """
    Run the search.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    """
    outfile = args.outfile
    if outfile is None:
        name = 'model_lines.ecsv' if args.models else 'comb_search.ecsv'
        outfile = PRODUCTS / args.spectrograph / name
    if args.models:
        search_models(args.spectrograph, args.paranal, args.spacing, outfile)
        return
    if args.spectrograph != 'keck_hires':
        raise ValueError('The exposures can only be searched for keck_hires.')

    files = sorted((args.reference / 'Science').glob('spec2d_*-Q1645+5520_*.fits'))
    files += sorted(args.redux_orig.glob('*red*/Science/spec2d_*0913*.fits'))
    files += find_exposures(args.redux, args.inventory)

    wave = np.arange(args.wave_range[0] - 20, args.wave_range[1] + 20, 0.05)
    paranal = wave, load_contrast(args.paranal, wave)
    func = partial(
        search_exposure, wave_range=args.wave_range, paranal=paranal, spacing=args.spacing
    )
    with ProcessPoolExecutor(max_workers=args.nproc) as pool:
        results = list(pool.map(func, files))

    rows = [row for result in results for row in result[0]]
    table = Table(rows=rows)
    for name, fmt in [
        ('wave', '.2f'), ('height', '.3e'), ('snr', '.1f'), ('contrast', '.2f'),
        ('paranal', '.2f'), ('offset', '.2f')
    ]:
        table[name].info.format = fmt
    table['wave'].unit = 'Angstrom'
    table['height'].unit = 'electron / (pixel s)'
    # The wavelengths searched, needed to interpret the lack of a line
    table.meta['cover'] = {koa_id(f): [list(x) for x in r[1]] for f, r in zip(files, results)}
    outfile.parent.mkdir(parents=True, exist_ok=True)
    table.write(outfile, format='ascii.ecsv', overwrite=True)

    # Report
    for path, (lines, cover) in zip(files, results):
        comb = [f'{x["wave"]:.1f}' for x in lines if x['comb']]
        other = sum(not x['airglow'] for x in lines)
        print(
            f'{koa_id(path)}: {len(cover)} orders, {len(lines)} lines, {other} not airglow, '
            f'comb: {" ".join(comb)}'
        )
    print(f'Wrote: {outfile} ({len(table)} lines, {len(files)} exposures)')


if __name__ == '__main__':
    main(get_parser().parse_args())
