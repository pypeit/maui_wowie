r"""
Figure of the stitched Keck/HIRES sky spectrum of one exposure.

The full wavelength range is split over several panels.  The last panel shows
the range of the Maui Wowie signal.

Run :mod:`maui_wowie.sky_model.stitch` first.

Usage::

    conda run -n pypeit14 python -m maui_wowie.plots.stitch_hires --koaid HI.20170614.34391
"""
import argparse
from datetime import date
from pathlib import Path

from astropy.io import fits
from astropy.table import Table
from matplotlib import pyplot as plt
import numpy as np


def get_parser():
    """
    Construct the command-line argument parser.

    Returns
    -------
    parser : :class:`argparse.ArgumentParser`
        The parser.
    """
    data = Path('/Users/xavier/Astronomy/data/MauiWowie/sky_model/keck_hires')
    parser = argparse.ArgumentParser(description='Plot a stitched sky spectrum.')
    parser.add_argument(
        '--indir', type=Path, default=data / 'stitched', help='Folder with the stitched spectra.'
    )
    parser.add_argument('--koaid', default='HI.20170614.34391', help='Exposure to plot.')
    parser.add_argument('--npanel', type=int, default=5, help='Panels for the full range.')
    parser.add_argument(
        '--signal_range', type=float, nargs=2, default=[6690., 6745.], metavar=('WMIN', 'WMAX'),
        help='Wavelength range of the last panel.'
    )
    parser.add_argument(
        '--outfile', type=Path, default=None,
        help='Output PDF file.  Default is stitched_<KOAID>.pdf in the parent of --indir.'
    )
    return parser


def shade(ax, wave, flag, **kwargs):
    """
    Shade the wavelengths where a flag is set.

    Parameters
    ----------
    ax : :class:`matplotlib.axes.Axes`
        Where to plot.
    wave : :class:`numpy.ndarray`
        Wavelengths of the bins.
    flag : :class:`numpy.ndarray`
        Boolean array.
    **kwargs
        Passed to :meth:`matplotlib.axes.Axes.axvspan`.
    """
    step = wave[1] - wave[0]
    edges = np.flatnonzero(np.diff(np.concatenate(([0], flag.astype(int), [0]))))
    for start, end in zip(edges[::2], edges[1::2]):
        ax.axvspan(wave[start] - step / 2, wave[end-1] + step / 2, lw=0, **kwargs)


def plot_panel(ax, table, wave_range, limits):
    """
    Plot a part of the stitched spectrum.

    Parameters
    ----------
    ax : :class:`matplotlib.axes.Axes`
        Where to plot.
    table : :class:`astropy.table.Table`
        The ``SPEC`` table.
    wave_range : :obj:`tuple` of :obj:`float`
        Wavelength range of the panel.
    limits : :obj:`tuple` of :obj:`float`
        Range of the vertical axis.  Points outside are drawn at the edge.
    """
    part = table[(table['WAVE'] > wave_range[0]) & (table['WAVE'] < wave_range[1])]
    wave, mask = np.array(part['WAVE'], dtype=float), np.array(part['MASK'])
    flux = np.clip(np.array(part['FLUX'], dtype=float), limits[0] * 1.02, limits[1])
    shade(ax, wave, mask == 1, color='0.9', label='No data')
    shade(ax, wave, np.array(part['SIGNAL']), color='#f6d9c8', label='Masked as signal')
    for value, color, label in [
        (0, '#257de0', 'Sky'), (2, '#f47230', 'Sky, only from the outer 10% of an order')
    ]:
        ax.step(
            wave, np.ma.MaskedArray(flux, mask=mask != value), where='mid', lw=0.6, color=color,
            label=label
        )
    ax.set_yscale('log')
    ax.set_ylim(*limits)
    ax.set_xlim(*wave_range)
    ax.minorticks_on()
    ax.tick_params(which='both', labelsize=7)


def main(args):
    """
    Make the figure.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    """
    path = args.indir / f'sky_{args.koaid}.fits'
    header = fits.getheader(path, 0)
    table = Table.read(path, hdu='SPEC')
    outfile = args.outfile
    if outfile is None:
        outfile = args.indir.parent / f'stitched_{args.koaid}.pdf'

    has_data = np.array(table['MASK'] != 1)
    level = np.median(np.array(table['FLUX'])[has_data])
    if level <= 0:
        raise ValueError(f'The median sky of {args.koaid} is not positive.')
    limits = (0.25 * level, 1.3 * np.amax(np.array(table['FLUX'])[has_data]))

    half = (table['WAVE'][1] - table['WAVE'][0]) / 2
    edges = np.linspace(table['WAVE'][0] - half, table['WAVE'][-1] + half, args.npanel + 1)
    fig, axes = plt.subplots(nrows=args.npanel + 1, figsize=(11, 1.95 * (args.npanel + 1)))
    fig.subplots_adjust(left=0.07, right=0.985, bottom=0.05, top=0.925, hspace=0.3)
    handles = {}
    ranges = list(zip(edges[:-1], edges[1:])) + [tuple(args.signal_range)]
    for ax, wave_range in zip(axes, ranges):
        plot_panel(ax, table, wave_range, limits)
        for handle, label in zip(*ax.get_legend_handles_labels()):
            handles.setdefault(label, handle)
    inside = has_data & (table['WAVE'] > args.signal_range[0])
    inside &= np.array(table['WAVE'] < args.signal_range[1])
    if np.any(inside):
        axes[-1].set_ylim(limits[0], 1.5 * np.amax(np.array(table['FLUX'])[inside]))
    axes[-1].set_title('Range of the Maui Wowie signal', fontsize=8, loc='left', pad=3)
    axes[-1].set_xlabel(r'Vacuum wavelength, observatory frame ($\AA$)', fontsize=9)
    fig.supylabel(r'Sky (e$^-$ s$^{-1}$ $\AA^{-1}$ pix$^{-1}$)', fontsize=9, x=0.012)
    fig.text(
        0.07, 0.978, f'Keck/HIRES stitched night sky: UT {header["DATE-OBS"]} '
        f'{header["UT"][:5]}, {header["KOAID"]}', fontsize=12, weight='bold'
    )
    fig.text(
        0.07, 0.963, f'{header["SETUP"]}   {header["EXPTIME"]:.0f} s   not flux calibrated',
        fontsize=8, color='0.3'
    )
    legend = fig.legend(
        handles.values(), handles.keys(), loc='upper left', bbox_to_anchor=(0.062, 0.96),
        ncol=4, fontsize=8, frameon=False
    )
    for line in legend.get_lines():
        line.set_linewidth(2)
    fig.text(0.985, 0.006, f'Made {date.today().isoformat()}', ha='right', fontsize=7, color='0.4')
    fig.savefig(outfile)
    plt.close(fig)
    print(f'Wrote: {outfile}')


if __name__ == '__main__':
    main(get_parser().parse_args())
