r"""
Figure of the extracted Keck/HIRES sky spectra near the Maui Wowie signal.

There is one page per setup and one panel per exposure, with the sky from the
data, PypeIt's sky model and the Paranal sky atlas.  The strengths of the
continuum and of the airglow lines differ between exposures, so the atlas is
drawn on the continuum of the exposure, with the scale of its lines fitted to
the airglow in the order and its two neighbors, outside of the wavelengths of
the signal.

The atlas is smoothed to the resolution of the exposure only if the exposure
has the lower resolution; at 6700 Angstroms the lines of the atlas are about
0.18 Angstroms wide, broader than those of most HIRES setups.

Run :mod:`maui_wowie.sky_model.extract` first.

Usage::

    conda run -n pypeit14 python -m maui_wowie.plots.sky_extract_hires
"""
import argparse
from datetime import date
from itertools import groupby
from pathlib import Path

from astropy.io import fits
from astropy.table import Table
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
from scipy.ndimage import gaussian_filter1d

from maui_wowie.sky_model.extract import continuum, find_ghosts, fit_atlas, load_contrast


def get_parser():
    """
    Construct the command-line argument parser.

    Returns
    -------
    parser : :class:`argparse.ArgumentParser`
        The parser.
    """
    data = Path('/Users/xavier/Astronomy/data/MauiWowie/sky_model/keck_hires')
    parser = argparse.ArgumentParser(description='Plot the extracted HIRES sky spectra.')
    parser.add_argument(
        '--indir', type=Path, default=data / 'exposures', help='Folder with the sky spectra.'
    )
    parser.add_argument(
        '--paranal', type=Path,
        default=Path(
            '/Users/xavier/Projects/PypeIt/PypeIt/pypeit/data/sky_spec/paranal_sky.fits'
        ),
        help='Paranal sky atlas.'
    )
    parser.add_argument('--order', type=int, default=53, help='Echelle order to plot.')
    parser.add_argument(
        '--wave_range', type=float, nargs=2, default=[6690., 6750.], metavar=('WMIN', 'WMAX'),
        help='Wavelength range to plot.'
    )
    parser.add_argument(
        '--outfile', type=Path, default=data / 'sky_extract_order53.pdf', help='Output PDF file.'
    )
    return parser


def plot_setup(setup, exposures, paranal, order, wave_range, page):
    """
    Make the page of one setup.

    Parameters
    ----------
    setup : :obj:`str`
        Name of the setup.
    exposures : :obj:`list` of :class:`pathlib.Path`
        Files of the exposures, in time order.
    paranal : :obj:`tuple`
        Wavelengths and contrast of the atlas, and the ranges with ghosts.
    order : :obj:`int`
        Echelle order.
    wave_range : :obj:`list` of :obj:`float`
        Wavelength range.
    page : :obj:`int`
        Page number.

    Returns
    -------
    fig : :class:`matplotlib.figure.Figure`
        The page.
    """
    atlas_wave, contrast, ghosts = paranal
    fig, axes = plt.subplots(
        nrows=len(exposures), figsize=(11, 1.2 + 2.6 * len(exposures)), sharex=True,
        squeeze=False
    )
    axes = axes[:,0]
    height = fig.get_size_inches()[1]
    fig.subplots_adjust(
        left=0.075, right=0.985, bottom=0.6 / height, top=1. - 1. / height, hspace=0.2
    )
    low, high = [], []
    for ax, path in zip(axes, exposures):
        header = fits.getheader(path, 0)
        spec = Table.read(path, hdu='SPEC')
        info = Table.read(path, hdu='ORDERS')
        info = info[info['ORDER'] == order][0]
        all_orders, spec = spec, spec[spec['ORDER'] == order]
        good = np.array(spec['MASK'] == 0)
        wave, sky, model = (
            np.array(spec[key], dtype=float) for key in ['WAVE', 'SKY', 'SKYMODEL']
        )

        # Smooth the atlas if the exposure has the lower resolution
        kernel = np.sqrt(max(info['FWHM']**2 - 0.18**2, 0.)) / 2.355
        smooth = contrast
        if kernel > 0:
            smooth = gaussian_filter1d(contrast, kernel / (atlas_wave[1] - atlas_wave[0]))
        level = np.interp(wave, atlas_wave, smooth)
        scale = fit_atlas(
            all_orders, [order - 1, order, order + 1], atlas_wave, smooth,
            [(6690., 6745.)] + ghosts
        )
        base = np.interp(
            wave, wave[good], continuum(sky[good], np.median(np.diff(wave)))
        )
        atlas = np.ma.MaskedArray(base + scale * level, mask=np.logical_not(good))
        for start, end in ghosts:
            atlas[(wave > start) & (wave < end)] = np.ma.masked

        shown = (wave > wave_range[0]) & (wave < wave_range[1])
        low.append(np.median(base[good & shown]))
        high.append(np.amax(sky[good & shown]))
        ax.plot(wave, 1e3 * atlas, color='k', lw=0.9, label='Paranal atlas, scaled', zorder=4)
        # Values that are not positive cannot be shown; clip them to the plot
        floor = 1e-3 * low[-1]
        ax.step(
            wave, 1e3 * np.ma.MaskedArray(np.maximum(sky, floor), mask=np.logical_not(good)),
            where='mid', color='#257de0', lw=0.8, label='SKY: data', zorder=3
        )
        ax.plot(
            wave, 1e3 * np.ma.MaskedArray(np.maximum(model, floor), mask=np.logical_not(good)),
            color='#f47230', lw=2., alpha=0.55, label='SKYMODEL: PypeIt sky model', zorder=2
        )
        ax.set_title(
            f'UT {header["DATE-OBS"]} {header["UT"][:5]}   {header["TARGET"]}   '
            f'{header["EXPTIME"]:.0f} s   {header["KOAID"]}   offset corrected: '
            rf'{info["SHIFT"]:+.3f} $\AA$', fontsize=9, loc='left', pad=4
        )
        ax.set_yscale('log')
        ax.set_ylabel('Sky (10$^{-3}$ e$^-$ s$^{-1}$ pix$^{-1}$)', fontsize=8)
        ax.minorticks_on()
        ax.tick_params(which='both', labelsize=8)

    # One flux range, so that the exposures can be compared
    axes[0].set_xlim(*wave_range)
    for ax in axes:
        ax.set_ylim(1e3 * 0.5 * min(low), 1e3 * max(1.4 * max(high), 2. * max(low)))
    axes[-1].set_xlabel(r'Vacuum wavelength, observatory frame ($\AA$)')
    fig.text(
        0.075, 1. - 0.3 / height, f'Keck/HIRES order {order}   {setup}', fontsize=12,
        weight='bold'
    )
    handles, labels = axes[0].get_legend_handles_labels()
    legend = fig.legend(
        handles, labels, loc='upper left', bbox_to_anchor=(0.07, 1. - 0.38 / height), ncol=3,
        fontsize=8, frameon=False
    )
    for line in legend.get_lines():
        line.set_linewidth(2.2)
    fig.text(
        0.985, 0.1 / height, f'Made {date.today().isoformat()}   |   page {page}', ha='right',
        fontsize=7, color='0.4'
    )
    return fig


def main(args):
    """
    Make the figure.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    """
    files = sorted(args.indir.glob('sky_*.fits'))
    if len(files) == 0:
        raise FileNotFoundError(f'No sky spectra in {args.indir}.')
    wave = np.arange(args.wave_range[0] - 300, args.wave_range[1] + 300, 0.01)
    contrast = load_contrast(args.paranal, wave)
    paranal = wave, contrast, find_ghosts(wave, contrast)

    # Only the exposures that cover part of the range in this order
    setups = []
    for path in files:
        info = Table.read(path, hdu='ORDERS')
        info = info[info['ORDER'] == args.order]
        if (
            len(info) == 1 and info['WAVEMIN'][0] < args.wave_range[1]
            and info['WAVEMAX'][0] > args.wave_range[0]
        ):
            setups.append((fits.getheader(path, 0)['SETUP'], path))
    with PdfPages(args.outfile) as pdf:
        for i, (setup, group) in enumerate(groupby(setups, key=lambda x: x[0])):
            fig = plot_setup(
                setup, [path for _, path in group], paranal, args.order, args.wave_range, i + 1
            )
            pdf.savefig(fig)
            plt.close(fig)
    print(f'Wrote: {args.outfile}')


if __name__ == '__main__':
    main(get_parser().parse_args())
