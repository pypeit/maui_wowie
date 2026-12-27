r"""
Figure of the Maui Wowie candidate lines near 6703 Angstroms in the Keck/HIRES
data of the PypeIt development suite.

The output is a multi-page PDF:

    - Page 1 is a summary with one row per exposure, in time order: the narrow
      lines found in the sky of echelle order 53, and the lines that are known
      airglow.  The four UT 1997-05-09 exposures of Q1645+5520, in which the
      signal was first seen, are included for reference.
    - The next pages show every exposure, grouped by UT night: the rectified
      two-dimensional sky (science image minus object model) above the sky
      spectrum.  The sky spectrum in the boxcar aperture from PypeIt and the
      Paranal sky atlas are overplotted.
    - The last page shows the UT 1997-05-09 exposures in the same way, over the
      wavelengths where the signal was found that night.

All wavelengths are vacuum wavelengths in the observatory frame; PypeIt's
heliocentric correction is removed.  The sky is in electrons per second per
detector pixel, as in :mod:`maui_wowie.plots.sky_order`.  Standard stars are
not used.

Run :mod:`maui_wowie.sky_model.inventory` and
:mod:`maui_wowie.sky_model.run_devsuite` first.

Usage::

    conda run -n pypeit14 python -m maui_wowie.plots.pypeit_dev_hires_maui
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import date
from functools import partial
from itertools import groupby
from pathlib import Path

from astropy.io import fits
from astropy.table import Table
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LogNorm
from matplotlib.patches import Patch
import numpy as np
from scipy.signal import find_peaks
from scipy.stats import trim_mean

from pypeit.spec2dobj import AllSpec2DObj

from maui_wowie.plots.sky_order import load_sky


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
        description='Plot the Maui Wowie candidates in the development-suite HIRES data.'
    )
    parser.add_argument(
        '--redux', type=Path, nargs='+',
        default=[
            data / 'sky_model' / 'REDUX_EXTRA' / 'keck_hires',
            pypeit / 'PypeIt-development-suite' / 'REDUX_OUT' / 'keck_hires'
        ],
        help='Folders with the reduced setups.  An exposure found in more than one folder is '
             'read from the first.'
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
    parser.add_argument('--order', type=int, default=53, help='Echelle order to plot.')
    parser.add_argument(
        '--wave_range', type=float, nargs=2, default=[6692., 6716.], metavar=('WMIN', 'WMAX'),
        help='Wavelength range of the pages with the development-suite exposures.'
    )
    parser.add_argument(
        '--summary_range', type=float, nargs=2, default=[6690., 6745.],
        metavar=('WMIN', 'WMAX'),
        help='Wavelength range that is searched for lines and shown in the summary.'
    )
    parser.add_argument(
        '--spacing', type=float, default=1.33, help='Spacing of the comb to mark (Angstroms).'
    )
    parser.add_argument('--nproc', type=int, default=6, help='Number of parallel processes.')
    parser.add_argument(
        '--outfile', type=Path,
        default=data / 'sky_model' / 'keck_hires' / 'pypeit_dev_hires_maui.pdf',
        help='Output PDF file.'
    )
    return parser


def find_exposures(redux, inventory):
    """
    Find the ``spec2d`` files of the science exposures.

    Parameters
    ----------
    redux : :obj:`list` of :class:`pathlib.Path`
        Folders with the reduced setups, in order of preference.
    inventory : :class:`pathlib.Path`
        Inventory of the development-suite frames.

    Returns
    -------
    files : :obj:`list` of :class:`pathlib.Path`
        One file per exposure, sorted by KOA identifier and thus by time.
    """
    tbl = Table.read(inventory)
    # Science frames only: standards are flagged by frame type or by pointing
    use = (
        (tbl['spectrograph'] == 'keck_hires') & (tbl['frametype'] == 'science')
        & np.logical_not(tbl['archive_std'])
    )
    science = {Path(name).name.split('.fits')[0] for name in tbl['filename'][use]}
    files = {}
    for root in redux:
        for path in sorted(root.glob('*/Science/spec2d_*.fits')):
            koaid = koa_id(path)
            if koaid in science and koaid not in files:
                files[koaid] = path
    return [files[key] for key in sorted(files, key=lambda k: k.split('.')[1:])]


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
        The identifier, e.g., ``HI.20151102.33523``.
    """
    return path.name.split('_')[1].split('-')[0]


def load_paranal(path, wave_range):
    """
    Load the Paranal sky atlas and find its lines.

    Parameters
    ----------
    path : :class:`pathlib.Path`
        The atlas; vacuum wavelengths.
    wave_range : :obj:`list` of :obj:`float`
        Wavelength range to keep.

    Returns
    -------
    wave : :class:`numpy.ndarray`
        Wavelengths.
    flux : :class:`numpy.ndarray`
        Sky divided by its median over the range, i.e., by the continuum.
    lines : :class:`numpy.ndarray`
        Wavelengths of the lines that rise more than 60% above the continuum.
    """
    with fits.open(path) as hdu:
        flux, wave = hdu[0].data.astype(float), hdu[1].data.astype(float)
    keep = (wave > wave_range[0]) & (wave < wave_range[1])
    wave, flux = wave[keep], flux[keep] / np.median(flux[keep])
    peaks, _ = find_peaks(flux, height=1.6, prominence=0.5)
    return wave, flux, wave[peaks]


def rectify(spec2d, order, wave_edges, nspat):
    """
    Resample the sky of one order onto a grid of wavelength and slit position.

    The sky is the science image minus the object model.  Pixels are assigned
    to the order using the slit edges and not
    :func:`~pypeit.slittrace.SlitTraceSet.slit_img`, because the latter leaves
    out the slits that PypeIt flagged; order 53 is flagged in the reference
    data (no flat-field correction).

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
        Mean sky counts per pixel in each bin; shape is (nspat, nwave).  Bins
        without good pixels are masked.
    spec : :class:`numpy.ma.MaskedArray`
        Sky spectrum: in each wavelength bin, the mean of the pixels away from
        the object, after trimming the lowest and highest 10%.
    """
    slits = spec2d.slits
    indx = np.where(slits.ech_order == order)[0][0]
    left, right, _ = slits.select_edges()
    left, right = left[:,[indx]], right[:,[indx]]

    # Position along the slit, from 0 (left edge) to 1 (right edge)
    position = (np.arange(spec2d.sciimg.shape[1])[None,:] - left) / (right - left)
    vel_corr = 1. if spec2d.vel_corr is None else spec2d.vel_corr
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
    if np.amax(profile) > 0:
        away = (profile < 0.02 * np.amax(profile))[ispat]
    else:
        # PypeIt made no object model for this order, so the object is still
        # in the image: use the faintest half of the slit.  The median over
        # wavelength is insensitive to the lines.
        profile = np.ma.median(image, axis=1)
        away = (profile <= np.ma.median(profile)).filled(False)[ispat]

    # Spectrum
    spec = np.ma.masked_all(nwave)
    for i in range(nwave):
        pixels = sky[away & (iwave == i)]
        if pixels.size >= 8:
            spec[i] = trim_mean(pixels, 0.1)
    return image, spec


def find_lines(wave, spec, paranal, threshold=5.):
    """
    Find the narrow lines in a sky spectrum.

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Wavelengths.
    spec : :class:`numpy.ma.MaskedArray`
        Sky spectrum.
    paranal : :obj:`tuple`
        Paranal wavelengths, normalized flux and lines; see
        :func:`load_paranal`.
    threshold : :obj:`float`, optional
        Lowest prominence of a line, in units of the noise.

    Returns
    -------
    lines : :obj:`list` of :obj:`dict`
        For each line: wavelength (``wave``), height above the continuum
        (``height``) and whether it is airglow (``airglow``).  A line is called
        airglow if it lies within 0.15 Angstroms of a Paranal line and its
        contrast to the continuum is at most 3 times that at Paranal.
    continuum : :obj:`float`
        Median of the spectrum.
    noise : :obj:`float`
        Noise per wavelength bin, from the differences of adjacent bins.
    """
    good = np.logical_not(np.ma.getmaskarray(spec))
    gwave, gspec = wave[good], spec.compressed()
    continuum = np.median(gspec)
    # The median of absolute differences is insensitive to the lines
    noise = 1.4826 * np.median(np.absolute(np.diff(gspec))) / np.sqrt(2.)
    peaks, _ = find_peaks(gspec, prominence=threshold * noise, distance=4)
    lines = []
    for i in peaks:
        height = gspec[i] - continuum
        # Skip bumps in the scatter that hardly rise above the continuum
        if height < threshold * noise:
            continue
        contrast = height / max(continuum, noise)
        near = np.absolute(paranal[2] - gwave[i]) < 0.15
        airglow = False
        if np.any(near):
            level = np.interp(paranal[2][near], paranal[0], paranal[1]).max() - 1.
            airglow = contrast <= 3. * level
        lines.append({'wave': gwave[i], 'height': height, 'airglow': bool(airglow)})
    return lines, continuum, noise


def measure(path, order, wave_range, paranal, step=0.1, nspat=24):
    """
    Measure the sky of one exposure.

    Parameters
    ----------
    path : :class:`pathlib.Path`
        PypeIt ``spec2d`` file.  The matching ``spec1d`` file is also read.
    order : :obj:`int`
        Echelle order.
    wave_range : :obj:`list` of :obj:`float`
        Wavelength range to measure.
    paranal : :obj:`tuple`
        See :func:`load_paranal`.
    step : :obj:`float`, optional
        Width of the wavelength bins (Angstroms).
    nspat : :obj:`int`, optional
        Number of bins along the slit.

    Returns
    -------
    exposure : :obj:`dict`
        Metadata and measurements of the exposure.  All sky values are in
        electrons per second per pixel.
    """
    edges = np.arange(wave_range[0], wave_range[1] + step / 2, step)
    wave = (edges[1:] + edges[:-1]) / 2

    all_spec2d = AllSpec2DObj.from_fits(path, chk_version=False)
    # HIRES has one mosaic (or one detector, before 2004)
    spec2d = all_spec2d[all_spec2d.detectors[0]]
    image, spec = rectify(spec2d, order, edges, nspat)

    # PypeIt's own sky spectrum, as an independent check
    spec1d = path.with_name(path.name.replace('spec2d', 'spec1d'))
    model_wave, model_sky, model_gpm, header = load_sky(str(spec1d), order)
    exptime = float(header['EXPTIME'])
    model = None
    if model_wave is not None:
        model = model_wave[model_gpm], model_sky[model_gpm]

    lines, continuum, noise = find_lines(wave, spec / exptime, paranal)
    # File names end with the UT start of the exposure: YYYYMMDDTHHMMSS.SSS
    stamp = path.stem.split('_')[-1]
    return {
        'koaid': koa_id(path), 'target': path.name.split('_')[1].split('-', 1)[1],
        'setup': path.parents[1].name, 'exptime': exptime,
        'date': f'{stamp[:4]}-{stamp[4:6]}-{stamp[6:8]}',
        'time': f'{stamp[9:11]}:{stamp[11:13]}', 'edges': edges, 'wave': wave,
        'image': image / exptime, 'spec': spec / exptime, 'model': model, 'lines': lines,
        'continuum': continuum, 'noise': noise
    }


def strongest(exposure):
    """
    Get the strongest line of an exposure that is not airglow.

    Parameters
    ----------
    exposure : :obj:`dict`
        See :func:`measure`.

    Returns
    -------
    line : :obj:`dict`
        The line, or None if there is none.
    """
    lines = [line for line in exposure['lines'] if not line['airglow']]
    return None if len(lines) == 0 else max(lines, key=lambda line: line['height'])


def add_footer(fig, page):
    """
    Add the date on which the figure was made and the page number.

    Parameters
    ----------
    fig : :class:`matplotlib.figure.Figure`
        The page.
    page : :obj:`int`
        Page number.
    """
    fig.text(
        0.98, 0.008, f'Made {date.today().isoformat()}   |   page {page}', ha='right',
        fontsize=7, color='0.4'
    )


def plot_summary(exposures, nref, paranal, wave_range, order):
    """
    Make the summary page.

    Parameters
    ----------
    exposures : :obj:`list` of :obj:`dict`
        The exposures in time order; see :func:`measure`.
    nref : :obj:`int`
        Number of exposures, at the start of the list, that are the reference
        and not from the development suite.
    paranal : :obj:`tuple`
        See :func:`load_paranal`.
    wave_range : :obj:`list` of :obj:`float`
        Wavelength range.
    order : :obj:`int`
        Echelle order.

    Returns
    -------
    fig : :class:`matplotlib.figure.Figure`
        The page.
    """
    fig, ax = plt.subplots(figsize=(8.5, 11))
    fig.subplots_adjust(left=0.235, right=0.77, bottom=0.12, top=0.87)

    # Leave a gap between nights
    rows, row = [], 0.
    for i, exposure in enumerate(exposures):
        if i > 0 and exposure['date'] != exposures[i-1]['date']:
            row += 0.7
        rows.append(row)
        row += 1.

    # Airglow lines at Paranal
    for line in paranal[2]:
        ax.axvline(line, color='0.85', lw=1.5, zorder=0)

    for row, exposure in zip(rows, exposures):
        # Wavelengths covered by the order
        covered = exposure['wave'][np.logical_not(np.ma.getmaskarray(exposure['spec']))]
        ax.plot([covered[0], covered[-1]], [row, row], color='0.75', lw=0.7, zorder=1)
        for line in exposure['lines']:
            # Area grows with the logarithm of the contrast to the continuum
            contrast = line['height'] / exposure['continuum']
            ax.scatter(
                line['wave'], row, s=marker_area(contrast), lw=0.4, edgecolor='w', zorder=3,
                color='0.6' if line['airglow'] else '#257de0'
            )
        label = f'{exposure["date"]} {exposure["time"]}  {exposure["target"]}'
        ax.text(
            -0.02, row, label, transform=ax.get_yaxis_transform(), ha='right', va='center',
            fontsize=6.5
        )
        # Strongest line
        line = strongest(exposure)
        if line is not None:
            text = (
                f'{line["wave"]:.1f}   {1e3 * line["height"]:7.2f}   '
                f'{line["height"] / exposure["continuum"]:6.1f}'
            )
        elif covered[0] > 6704.5:
            text = f'no data < {covered[0]:.0f}'
        else:
            text = f'none (<{5e3 * exposure["noise"]:.2f})'
        ax.text(
            1.02, row, text, transform=ax.get_yaxis_transform(), va='center', fontsize=6.5,
            family='monospace'
        )
    ax.text(
        1.02, 1.005, 'Strongest line that is\nnot airglow: wavelength,\nheight (10$^{-3}$ e$^-$ '
        's$^{-1}$ pix$^{-1}$),\nheight / continuum', transform=ax.transAxes, fontsize=6.5,
        va='bottom'
    )
    # Separate the reference from the development suite
    ax.axhline((rows[nref-1] + rows[nref]) / 2, color='k', lw=0.8, ls='--')

    # Legend
    for contrast in [1., 10., 100.]:
        ax.scatter(
            [], [], s=marker_area(contrast), color='#257de0',
            label=f'not airglow, {contrast:.0f}x continuum'
        )
    ax.scatter([], [], s=marker_area(1.), color='0.6', label='likely airglow')
    ax.plot([], [], color='0.85', lw=1.5, label='Paranal line')
    ax.legend(
        loc='upper center', bbox_to_anchor=(0.5, -0.06), ncol=3, fontsize=7, frameon=False
    )

    ax.set_xlim(*wave_range)
    ax.set_ylim(rows[-1] + 0.8, -0.8)
    ax.set_yticks([])
    ax.minorticks_on()
    ax.tick_params(axis='y', which='both', left=False)
    ax.set_xlabel(r'Vacuum wavelength, observatory frame ($\AA$)')

    # Count the exposures with a line in the region of interest
    suite = exposures[nref:]
    cover, found = [], []
    for exposure in suite:
        in_region = (exposure['wave'] > 6702.5) & (exposure['wave'] < 6704.5)
        if np.ma.count(exposure['spec'][in_region]) == 0:
            continue
        cover.append(exposure)
        if any(6698. < x['wave'] < 6705. and not x['airglow'] for x in exposure['lines']):
            found.append(exposure)
    fig.text(
        0.03, 0.965, f'Narrow sky lines in Keck/HIRES order {order}: PypeIt development suite',
        fontsize=12, weight='bold'
    )
    fig.text(
        0.03, 0.948,
        f'{len(found)} of the {len(cover)} development-suite exposures that cover 6703 '
        r'$\AA$ have a line at 6698-6705 $\AA$ that is not airglow,'
        f'\non {len({x["date"] for x in found})} of {len({x["date"] for x in cover})} nights.  '
        'Above the dashed line: the 1997-05-09 exposures of the original signal.  Dates and '
        'times are UT.',
        fontsize=8, va='top'
    )
    return fig


def marker_area(contrast):
    """
    Get the marker area for a line of a given contrast to the continuum.

    Parameters
    ----------
    contrast : :obj:`float`
        Height of the line divided by the continuum.

    Returns
    -------
    area : :obj:`float`
        Marker area in square points.
    """
    return 14. + 40. * max(np.log10(max(contrast, 0.1)) + 0.5, 0.)


def plot_exposures(exposures, title, paranal, wave_range, spacing, nrows=4):
    """
    Make a page with the two-dimensional sky and the spectrum of exposures.

    Parameters
    ----------
    exposures : :obj:`list` of :obj:`dict`
        Up to ``nrows`` exposures; see :func:`measure`.
    title : :obj:`str`
        Title of the page.
    paranal : :obj:`tuple`
        See :func:`load_paranal`.
    wave_range : :obj:`list` of :obj:`float`
        Wavelength range to plot.
    spacing : :obj:`float`
        Spacing of the comb to mark (Angstroms).
    nrows : :obj:`int`, optional
        Number of exposures for which there is space on a page.

    Returns
    -------
    fig : :class:`matplotlib.figure.Figure`
        The page.
    """
    fig = plt.figure(figsize=(8.5, 11))
    fig.text(0.1, 0.965, title, fontsize=12, weight='bold')
    outer = fig.add_gridspec(
        nrows=nrows, ncols=1, left=0.1, right=0.97, top=0.905, bottom=0.055, hspace=0.33
    )

    # Use one flux range for the page, so that the exposures can be compared
    region = (exposures[0]['wave'] > wave_range[0]) & (exposures[0]['wave'] < wave_range[1])
    top = max(np.ma.amax(x['spec'][region]) for x in exposures)
    low = min(x['continuum'] for x in exposures)
    ylim = 0.4 * low, max(2.5 * top, 20 * low)

    for i, exposure in enumerate(exposures):
        inner = outer[i].subgridspec(nrows=2, ncols=1, height_ratios=[1, 2.4], hspace=0.04)
        ax2d = fig.add_subplot(inner[0])
        ax = fig.add_subplot(inner[1], sharex=ax2d)

        # Two-dimensional sky, from half the continuum to 20 times it
        level = max(exposure['continuum'], 3 * exposure['noise'])
        norm = LogNorm(vmin=0.5 * level, vmax=20. * level, clip=True)
        ax2d.set_facecolor('#f6d9c8')
        ax2d.pcolormesh(
            exposure['edges'], np.linspace(0, 1, exposure['image'].shape[0] + 1),
            np.ma.maximum(exposure['image'], 0.5 * level), norm=norm, cmap='gray_r',
            rasterized=True
        )
        ax2d.set_yticks([0, 1])
        ax2d.set_ylabel('Slit', fontsize=8)
        ax2d.tick_params(labelbottom=False, labelsize=7)
        ax2d.set_title(
            f'UT {exposure["date"]} {exposure["time"]}   {exposure["target"]}   '
            f'{exposure["exptime"]:.0f} s   {exposure["koaid"]}', fontsize=9, loc='left', pad=13
        )
        ax2d.text(
            0., 1.05, exposure['setup'], transform=ax2d.transAxes, fontsize=6.5, color='0.4'
        )

        # Paranal, scaled to the continuum of the exposure
        ax.plot(
            paranal[0], paranal[1] * exposure['continuum'], color='0.65', lw=0.9,
            label='Paranal atlas, scaled'
        )
        # PypeIt sky; not positive where the model fails, so clip to the plot
        if exposure['model'] is not None:
            ax.plot(
                exposure['model'][0], np.maximum(exposure['model'][1], 0.1 * ylim[0]),
                color='#f47230', lw=0.7, label='PypeIt sky model (at target)'
            )
        ax.step(
            exposure['wave'], np.ma.maximum(exposure['spec'], 0.1 * ylim[0]), where='mid',
            color='#257de0', lw=1.2, label='Data (off target)'
        )

        # Label the lines that are not airglow, strongest first, where they fit
        placed = []
        shown = [
            x for x in exposure['lines']
            if not x['airglow'] and wave_range[0] < x['wave'] < wave_range[1]
        ]
        for line in sorted(shown, key=lambda x: x['height'], reverse=True):
            if all(abs(line['wave'] - x) > 0.036 * np.ptp(wave_range) for x in placed):
                placed.append(line['wave'])
                ax.annotate(
                    f'{line["wave"]:.1f}', (line['wave'], line['height'] + exposure['continuum']),
                    xytext=(0, 3), textcoords='offset points', ha='center', fontsize=6
                )
        # Comb of evenly spaced lines through the strongest line
        if len(shown) > 0:
            center = max(shown, key=lambda x: x['height'])['wave']
            comb = center + spacing * np.arange(-6, 7)
            ax.vlines(
                comb[(comb > wave_range[0]) & (comb < wave_range[1])], 0., 0.07, color='k',
                lw=0.7, transform=ax.get_xaxis_transform(),
                label=rf'{spacing:.2f} $\AA$ comb through strongest line'
            )
        else:
            covered = np.ma.count(exposure['spec'][region]) > 0.8 * region.sum()
            ax.text(
                0.02, 0.88, 'No line found that is not airglow' if covered
                else 'No line found; part of the range is not covered',
                transform=ax.transAxes, fontsize=7.5
            )
        ax.set_yscale('log')
        ax.set_ylim(*ylim)
        ax.set_xlim(*wave_range)
        ax.minorticks_on()
        ax.tick_params(labelsize=7)
        ax.set_ylabel('Sky (e$^-$ s$^{-1}$ pix$^{-1}$)', fontsize=8)
        if i == len(exposures) - 1:
            ax.set_xlabel(r'Vacuum wavelength, observatory frame ($\AA$)', fontsize=9)

    # One legend for the page, from every distinct entry
    handles = {}
    for ax in fig.axes:
        for handle, label in zip(*ax.get_legend_handles_labels()):
            handles.setdefault(label, handle)
    # Shading of the two-dimensional panels where there are no good data
    handles['No good data'] = Patch(color='#f6d9c8')
    legend = fig.legend(
        handles.values(), handles.keys(), loc='upper left', bbox_to_anchor=(0.085, 0.96),
        ncol=5, fontsize=6, frameon=False, columnspacing=1., handlelength=1.6
    )
    for handle in legend.get_lines():
        handle.set_linewidth(2.)
    return fig


def main(args):
    """
    Make the figure.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    """
    files = find_exposures(args.redux, args.inventory)
    if len(files) == 0:
        raise FileNotFoundError('No spec2d files of science exposures were found.')
    reference = sorted((args.reference / 'Science').glob('spec2d_*-Q1645+5520_*.fits'))
    paranal = load_paranal(args.paranal, args.summary_range)
    print('Paranal lines:', ' '.join(f'{x:.2f}' for x in paranal[2]))

    # Measure every exposure; reading the spec2d files takes most of the time
    func = partial(
        measure, order=args.order, wave_range=args.summary_range, paranal=paranal
    )
    with ProcessPoolExecutor(max_workers=args.nproc) as pool:
        exposures = list(pool.map(func, reference + files))

    # Report
    for exposure in exposures:
        lines = ' '.join(
            f'{x["wave"]:.2f}:{x["height"] / exposure["continuum"]:.1f}x'
            + ('(airglow)' if x['airglow'] else '') for x in exposure['lines']
        )
        print(
            f'{exposure["koaid"]} {exposure["date"]} {exposure["target"]} '
            f'cont={1e3 * exposure["continuum"]:.3f} noise={1e3 * exposure["noise"]:.3f} '
            f'[1e-3 e/s/pix]: {lines}'
        )

    args.outfile.parent.mkdir(parents=True, exist_ok=True)
    nrows = 4
    with PdfPages(args.outfile) as pdf:
        fig = plot_summary(
            exposures, len(reference), paranal, args.summary_range, args.order
        )
        page = 1
        add_footer(fig, page)
        pdf.savefig(fig, dpi=200)
        plt.close(fig)

        # One or more pages per night, with the reference night last
        suite, ref = exposures[len(reference):], exposures[:len(reference)]
        nights = [(night, list(x)) for night, x in groupby(suite, key=lambda x: x['date'])]
        plan = [(f'UT {night}', x, args.wave_range) for night, x in nights]
        plan.append((
            f'Reference: the original signal, UT {ref[0]["date"]}', ref, [6708., 6745.]
        ))
        for title, group, wave_range in plan:
            npage = (len(group) + nrows - 1) // nrows
            for i in range(npage):
                name = title if npage == 1 else f'{title} ({i+1} of {npage})'
                fig = plot_exposures(
                    group[i*nrows:(i+1)*nrows], f'{name}   Keck/HIRES order {args.order}',
                    paranal, wave_range, args.spacing, nrows=nrows
                )
                page += 1
                add_footer(fig, page)
                pdf.savefig(fig, dpi=200)
                plt.close(fig)
    print(f'Wrote: {args.outfile} ({page} pages)')


if __name__ == '__main__':
    main(get_parser().parse_args())
