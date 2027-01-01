r"""
Plot the Maui Wowie signal in the Keck/ESI exposures, and the ESI sky models.

The first page shows the sky of every exposure at 6680-6755 Angstroms with the
combined HIRES sky model at the resolution of ESI, and the regions that are
masked.  The second page shows the sky model of each slit in the same range, and
the third page the sky models over the full range.

Run :mod:`maui_wowie.sky_model.combine` for ``keck_esi`` first.

Usage::

    conda run -n pypeit14 python -m maui_wowie.plots.sky_models_esi
"""
import argparse
from pathlib import Path

from astropy.io import fits
from astropy.table import Table
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

from maui_wowie.plots.sky_models_hires import (
    DATA_COLOR, FILL_COLOR, load_model, MODEL_COLOR, new_figure
)
from maui_wowie.plots.stitch_hires import shade
from maui_wowie.sky_model.combine import FLAG_BITS, line_scale, running_continuum
from maui_wowie.sky_model.excess import compare_order, find_order, load_order
from maui_wowie.sky_model.extract import PRODUCTS, SPECTROGRAPHS

#: Color of the masks of the nebular lines
NEBULAR_COLOR = '#cfe3cf'


def get_parser():
    """
    Construct the command-line argument parser.

    Returns
    -------
    parser : :class:`argparse.ArgumentParser`
        The parser.
    """
    parser = argparse.ArgumentParser(description='Plot the ESI sky models.')
    parser.add_argument('--root', type=Path, default=PRODUCTS, help='Folder with the products.')
    parser.add_argument(
        '--paranal', type=Path,
        default=Path(
            '/Users/xavier/Projects/PypeIt/PypeIt/pypeit/data/sky_spec/paranal_sky.fits'
        ),
        help='Paranal sky atlas.'
    )
    parser.add_argument(
        '--signal_range', type=float, nargs=2, default=[6690., 6745.], metavar=('WMIN', 'WMAX'),
        help='Wavelength range of the signal.'
    )
    parser.add_argument(
        '--outfile', type=Path, default=None,
        help='Output PDF file.  Default is sky_models_signal.pdf in the ESI folder.'
    )
    return parser


def plot_exposures(files, args, limits):
    """
    Plot the exposures with the masked regions.

    Parameters
    ----------
    files : :obj:`list` of :class:`pathlib.Path`
        Extracted sky spectra.
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    limits : :obj:`list` of :obj:`float`
        Wavelength range to plot.

    Returns
    -------
    fig : :class:`matplotlib.figure.Figure`
        The figure.
    """
    width = SPECTROGRAPHS['keck_esi']['continuum']
    fig, axes = new_figure(
        len(files), limits, 'Maui Wowie signal in the Keck/ESI exposures',
        'Sky (blue) and HIRES model (orange) above the continuum, 10$^{-3}$ e$^-$ s$^{-1}$ '
        'pixel$^{-1}$; the vertical ranges differ.  Masked: signal (red), nebula (green).'
    )
    for ax, path in zip(axes, files):
        order = find_order(path, args.signal_range)
        data = load_order(path, order, args.root, args.paranal, width)
        result = compare_order(**data, wave_range=args.signal_range, width=width)
        header, spec = fits.getheader(path, 0), Table.read(path, hdu='SPEC')
        spec = spec[spec['ORDER'] == order]
        wave = data['wave']
        part = (wave > limits[0]) & (wave < limits[1])
        shade(ax, wave[part], np.array(spec['SIGNAL'])[part], color=FILL_COLOR)
        shade(ax, wave[part], np.array(spec['NEBULAR'])[part], color=NEBULAR_COLOR)
        sky = np.ma.MaskedArray(data['sky'] - result['base'], mask=np.logical_not(data['good']))
        ax.step(wave[part], 1e3 * sky[part], where='mid', color=DATA_COLOR, lw=1.)
        ax.plot(wave[part], 1e3 * result['airglow'][part], color=MODEL_COLOR, lw=1.)
        ax.text(
            0.01, 0.9, f'UT {header["DATE-OBS"]} {header["UT"][:5]}, {header["TARGET"]}, '
            f'{header["SETUP"]}', transform=ax.transAxes, va='top', fontsize=8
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
    folder = args.root / 'keck_esi'
    outfile = folder / 'sky_models_signal.pdf' if args.outfile is None else args.outfile
    limits = [args.signal_range[0] - 10., args.signal_range[1] + 10.]
    models = [load_model(path) for path in sorted((folder / 'models').glob('sky_model_*.fits'))]
    with PdfPages(outfile) as pdf:
        fig = plot_exposures(sorted((folder / 'exposures').glob('sky_*.fits')), args, limits)
        pdf.savefig(fig)
        plt.close(fig)

        for title, wave_range in [
            ('Keck/ESI sky models in the range of the Maui Wowie signal', limits),
            ('Keck/ESI sky models', [5000., 7500.])
        ]:
            full = wave_range[1] - wave_range[0] > 1000.
            fig, axes = new_figure(
                len(models), wave_range, title,
                'Continuum subtracted, e$^-$ s$^{-1}$ $\\AA^{-1}$ pixel$^{-1}$.  Orange: model.  '
                'Black: Paranal, scaled.  Shaded: filled in from HIRES.', height=2. * len(models)
            )
            for ax, item in zip(axes, models):
                wave, flags = item['WAVELENGTH'].astype(float), item['FLAGS']
                lines = (item['FLUX'] - item['CONTINUUM']).astype(float)
                atlas = item['PARANAL'].astype(float)
                atlas -= running_continuum(wave, atlas, np.ones(wave.size, dtype=bool), 40.)
                filled = (flags & FLAG_BITS['FILLED']) > 0
                atlas *= line_scale(wave, lines, atlas, atlas, np.logical_not(filled))
                part = (wave > wave_range[0]) & (wave < wave_range[1])
                shade(ax, wave[part], filled[part], color=FILL_COLOR)
                ax.step(wave[part], lines[part], where='mid', color=MODEL_COLOR, lw=0.9)
                ax.plot(wave[part], atlas[part], color='k', lw=0.6)
                if full:
                    # The bright lines are cut off, to show the others
                    top = np.percentile(lines, 99.)
                    ax.set_ylim(-0.1 * top, top)
                count = item['header']['NEXPTOT']
                ax.text(
                    0.01, 0.93, f'{item["header"]["SETUP"]}, R = {item["header"]["RESOLVE"]}, '
                    f'{count} exposure{"s" if count > 1 else ""}',
                    transform=ax.transAxes, va='top', fontsize=8
                )
            pdf.savefig(fig)
            plt.close(fig)
    print(f'Wrote: {outfile}')


if __name__ == '__main__':
    main(get_parser().parse_args())
