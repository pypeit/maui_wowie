r"""
Compare the Keck/HIRES sky models with the Maui Wowie signal.

The first page shows, at 6690-6750 Angstroms and from top to bottom: the four
exposures of UT 1997-05-09 in which the signal was first seen; one exposure of
the PypeIt development suite with a strong signal; the combined sky model; and
the Paranal sky atlas at the resolution of the model.  The second page shows
the model of each setup.

The height is relative to the airglow lines: the continuum is subtracted, and
each spectrum is divided by the area on the sky of a pixel along the slit and
the throughput of the detector.  The atlas is scaled to the combined model.

Run :mod:`maui_wowie.sky_model.combine` first.

Usage::

    conda run -n pypeit14 python -m maui_wowie.plots.sky_models_hires
"""
import argparse
from datetime import date
from pathlib import Path

from astropy.io import fits
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

from maui_wowie.plots.stitch_hires import shade
from maui_wowie.sky_model.combine import (
    FLAG_BITS, line_scale, load_exposure, running_continuum, to_common
)

#: Colors of the data, the models and the bins filled from another source
DATA_COLOR, MODEL_COLOR, FILL_COLOR = '#257de0', '#f47230', '#f6d9c8'


def get_parser():
    """
    Construct the command-line argument parser.

    Returns
    -------
    parser : :class:`argparse.ArgumentParser`
        The parser.
    """
    data = Path('/Users/xavier/Astronomy/data/MauiWowie/sky_model/keck_hires')
    parser = argparse.ArgumentParser(description='Plot the HIRES sky models.')
    parser.add_argument(
        '--root', type=Path, default=data, help='Folder with the HIRES products.'
    )
    parser.add_argument(
        '--exposure', default='HI.20151102.33523',
        help='Development-suite exposure with a strong signal.'
    )
    parser.add_argument(
        '--wave_range', type=float, nargs=2, default=[6690., 6750.], metavar=('WMIN', 'WMAX'),
        help='Wavelength range.'
    )
    parser.add_argument(
        '--outfile', type=Path, default=data / 'sky_models_signal.pdf', help='Output PDF file.'
    )
    return parser


def load_model(path):
    """
    Load a sky model.

    Parameters
    ----------
    path : :class:`pathlib.Path`
        File made by :mod:`maui_wowie.sky_model.combine`.

    Returns
    -------
    model : :obj:`dict`
        The primary ``header`` and the image extensions.
    """
    with fits.open(path) as hdu:
        model = {item.name: item.data.copy() for item in hdu if item.is_image}
        model['header'] = hdu[0].header.copy()
    return model


def new_figure(nrow, wave_range, title, subtitle, height=None):
    """
    Set up a page with panels that share the wavelength axis.

    Parameters
    ----------
    nrow : :obj:`int`
        Number of panels.
    wave_range : :obj:`list` of :obj:`float`
        Wavelength range.
    title, subtitle : :obj:`str`
        Text at the top.
    height : :obj:`float`, optional
        Height of all panels together (inches).

    Returns
    -------
    fig : :class:`matplotlib.figure.Figure`
        The figure.
    axes : :class:`numpy.ndarray`
        The panels.
    """
    height = 1.2 + (1.15 * nrow if height is None else height)
    fig, axes = plt.subplots(nrows=nrow, sharex=True, figsize=(10, height))
    fig.subplots_adjust(
        left=0.075, right=0.985, bottom=0.55 / height, top=1. - 0.75 / height, hspace=0.12
    )
    fig.text(0.075, 1. - 0.25 / height, title, fontsize=12, weight='bold')
    fig.text(0.075, 1. - 0.5 / height, subtitle, fontsize=8, color='0.3')
    axes[-1].set_xlabel(r'Vacuum wavelength, observatory frame ($\AA$)', fontsize=9)
    axes[-1].set_xlim(*wave_range)
    fig.supylabel(r'Sky above the continuum', fontsize=9, x=0.008)
    fig.text(0.985, 0.08 / height, f'Made {date.today().isoformat()}', ha='right', fontsize=7,
             color='0.4')
    for ax in axes:
        ax.minorticks_on()
        ax.tick_params(which='both', labelsize=7)
        ax.axhline(0., color='0.8', lw=0.6, zorder=0)
    return fig, axes


def main(args):
    """
    Make the figure.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    """
    combined = load_model(args.root / 'models' / 'sky_model_combined.fits')
    wave = combined['WAVELENGTH'].astype(float)
    inside = (wave > args.wave_range[0]) & (wave < args.wave_range[1])
    lines = (combined['FLUX'] - combined['CONTINUUM']).astype(float)
    power = combined['header']['RESOLVE']
    paranal = combined['PARANAL'].astype(float)
    paranal -= running_continuum(wave, paranal, np.ones(wave.size, dtype=bool), 12.)
    paranal *= line_scale(wave, lines, paranal, paranal, combined['FLAGS'] == 0)

    files = sorted((args.root / 'stitched').glob('sky_HI.19970509.*.fits'))
    files.append(args.root / 'stitched' / f'sky_{args.exposure}.fits')
    paths = [
        path for path in sorted((args.root / 'models').glob('sky_model_*.fits'))
        if path.stem != 'sky_model_combined'
    ]
    with PdfPages(args.outfile) as pdf:
        fig, axes = new_figure(
            len(files) + 2, args.wave_range, 'Keck/HIRES sky model and the Maui Wowie signal',
            f'All at R = {power:.0f}, continuum subtracted, e$^-$ s$^{{-1}}$ $\\AA^{{-1}}$ '
            'arcsec$^{-2}$; the vertical ranges differ'
        )
        for ax, path in zip(axes, files):
            item = load_exposure(path, 12.)
            # Show the signal and do not mask it
            item['signal'][:] = False
            new = to_common(item, wave, power)
            ax.step(
                wave[inside], np.ma.MaskedArray(new['lines'], mask=new['mask'] == 1)[inside],
                where='mid', color=DATA_COLOR, lw=0.8
            )
            header = item['header']
            ax.text(
                0.01, 0.9, f'UT {header["DATE-OBS"]} {header["UT"][:5]}, {header["TARGET"]}',
                transform=ax.transAxes, ha='left', va='top', fontsize=8
            )
        filled = (combined['FLAGS'] & FLAG_BITS['FILLED']) > 0
        shade(axes[-2], wave[inside], filled[inside], color=FILL_COLOR)
        axes[-2].step(wave[inside], lines[inside], where='mid', color=MODEL_COLOR, lw=0.9)
        axes[-2].text(
            0.99, 0.9, 'Combined sky model (shaded: filled in from Paranal)',
            transform=axes[-2].transAxes, ha='right', va='top', fontsize=8
        )
        axes[-1].plot(wave[inside], paranal[inside], color='k', lw=0.9)
        axes[-1].text(
            0.99, 0.9, 'Paranal atlas, scaled to the model', transform=axes[-1].transAxes,
            ha='right', va='top', fontsize=8
        )
        limits = -0.1, 1.35 * np.amax(lines[inside])
        for ax in axes[-2:]:
            ax.set_ylim(*limits)
        pdf.savefig(fig)
        plt.close(fig)

        models = [load_model(path) for path in paths]
        models = [item for item in models if item['header']['INSTRUME'] == 'keck_hires']
        fig, axes = new_figure(
            len(models), args.wave_range, 'Keck/HIRES sky models by setup',
            'Native resolution, continuum subtracted, e$^-$ s$^{-1}$ $\\AA^{-1}$ arcsec$^{-2}$.  '
            'Shaded: filled in from Paranal.  Gray: no data.  Black: Paranal.'
        )
        for ax, item in zip(axes, models):
            grid = item['WAVELENGTH'].astype(float)
            part = (grid > args.wave_range[0]) & (grid < args.wave_range[1])
            spec = (item['FLUX'] - item['CONTINUUM']) / item['header']['PIXAREA']
            missing = item['FLAGS'] == FLAG_BITS['NODATA']
            shade(ax, grid[part], missing[part], color='0.9')
            shade(
                ax, grid[part], ((item['FLAGS'] & FLAG_BITS['FILLED']) > 0)[part],
                color=FILL_COLOR
            )
            ax.step(
                grid[part], np.ma.MaskedArray(spec, mask=missing)[part], where='mid',
                color=MODEL_COLOR, lw=0.7
            )
            ax.plot(wave[inside], paranal[inside], color='k', lw=0.6)
            ax.set_ylim(-0.25, 1.)
            ax.text(
                0.99, 0.9, f'{item["header"]["SETUP"]}, {item["header"]["NEXPTOT"]} exposures',
                transform=ax.transAxes, ha='right', va='top', fontsize=7
            )
        pdf.savefig(fig)
        plt.close(fig)
    print(f'Wrote: {args.outfile}')


if __name__ == '__main__':
    main(get_parser().parse_args())
