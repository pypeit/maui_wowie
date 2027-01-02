r"""
Plot the Maui Wowie signal in the Keck/LRIS red exposures, and the sky models.

The pages are:

    - the sky of every exposure at 6620-6800 Angstroms, with the fit of a smooth
      continuum and the airglow lines of the combined HIRES sky model, and the
      regions that are masked (two pages);
    - the sky models in the same range;
    - the sky models over the full range; and
    - the spectrum with the 600/7500 grating compared with the sky spectrum that is
      in PypeIt for the same grating, in which the signal is also measured.

Run :mod:`maui_wowie.sky_model.combine` for ``keck_lris_red`` first.

Usage::

    conda run -n pypeit14 python -m maui_wowie.plots.sky_models_lris
"""
import argparse
from pathlib import Path

from astropy.io import fits
from astropy.table import Table
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

from maui_wowie.plots.sky_models_esi import NEBULAR_COLOR
from maui_wowie.plots.sky_models_hires import (
    DATA_COLOR, FILL_COLOR, load_model, MODEL_COLOR, new_figure
)
from maui_wowie.plots.stitch_hires import shade
from maui_wowie.sky_model.combine import FLAG_BITS
from maui_wowie.sky_model.excess import describe
from maui_wowie.sky_model.extract import PRODUCTS
from maui_wowie.sky_model.multislit import find_excess, load_lines, measure_fwhm, measure_offset


def get_parser():
    """
    Construct the command-line argument parser.

    Returns
    -------
    parser : :class:`argparse.ArgumentParser`
        The parser.
    """
    parser = argparse.ArgumentParser(description='Plot the LRIS red sky models.')
    parser.add_argument('--root', type=Path, default=PRODUCTS, help='Folder with the products.')
    parser.add_argument(
        '--archive', type=Path,
        default=Path(
            '/Users/xavier/Projects/PypeIt/PypeIt/pypeit/data/sky_spec/'
            'sky_LRISr_600_7500_5460_7950.fits'
        ),
        help='Sky spectrum in PypeIt.'
    )
    parser.add_argument(
        '--signal_range', type=float, nargs=2, default=[6675., 6745.], metavar=('WMIN', 'WMAX'),
        help='Wavelength range of the signal.'
    )
    parser.add_argument(
        '--outfile', type=Path, default=None,
        help='Output PDF file.  Default is sky_models_signal.pdf in the LRIS folder.'
    )
    return parser


def plot_exposures(files, model, signal_range, limits):
    """
    Plot the exposures with the masked regions.

    Parameters
    ----------
    files : :obj:`list` of :class:`pathlib.Path`
        Files in the ``stitched`` folder.
    model : :obj:`tuple`
        The output of :func:`~maui_wowie.sky_model.multislit.load_lines`.
    signal_range, limits : :obj:`list` of :obj:`float`
        Wavelength range of the signal, and that to plot.

    Returns
    -------
    fig : :class:`matplotlib.figure.Figure`
        The figure.
    """
    fig, axes = new_figure(
        len(files), limits, 'Maui Wowie signal in the Keck/LRIS red exposures',
        'Sky (blue) and airglow of the HIRES model (orange) above the continuum, in units of the '
        'continuum; the vertical ranges differ.  Masked: signal (red), nebula (green).'
    )
    for ax, path in zip(axes, files):
        header, spec = fits.getheader(path, 0), Table.read(path, hdu='SPEC')
        wave, flux, sigma = (np.array(spec[x], dtype=float) for x in ['WAVE', 'FLUX', 'SIGMA'])
        found = find_excess(
            wave, flux, sigma, np.array(spec['MASK']) == 0, header['FWHM'], model, signal_range
        )
        part = (wave > limits[0]) & (wave < limits[1])
        shade(ax, wave[part], np.array(spec['NEBULAR'])[part], color=NEBULAR_COLOR)
        shade(ax, wave[part], np.array(spec['SIGNAL'])[part], color=FILL_COLOR)
        lines = (flux - found['base'])[part] / found['level']
        ax.step(wave[part], lines, where='mid', color=DATA_COLOR, lw=1.)
        ax.plot(wave[part], found['airglow'][part] / found['level'], color=MODEL_COLOR, lw=1.)
        ax.text(
            0.01, 0.9, f'UT {header["DATE-OBS"]} {header["UT"][:5]}, {header["SETUP"]}, '
            f'FWHM {header["FWHM"]:.1f} $\\AA$', transform=ax.transAxes, va='top', fontsize=8
        )
    return fig


def plot_models(models, limits, title):
    """
    Plot the sky models.

    Parameters
    ----------
    models : :obj:`list` of :obj:`dict`
        The models; see :func:`~maui_wowie.plots.sky_models_hires.load_model`.
    limits : :obj:`list` of :obj:`float`
        Wavelength range.
    title : :obj:`str`
        Title of the page.

    Returns
    -------
    fig : :class:`matplotlib.figure.Figure`
        The figure.
    """
    fig, axes = new_figure(
        len(models), limits, title,
        'Orange: model with its continuum, in units of its continuum at 6700 $\\AA$.  Shaded: '
        'filled in from HIRES.'
    )
    fig.texts[2].set_text('')
    fig.supylabel('Sky', fontsize=9, x=0.008)
    for ax, item in zip(axes, models):
        wave = item['WAVELENGTH'].astype(float)
        level = item['CONTINUUM'][np.argmin(np.absolute(wave - 6700.))]
        flux = np.ma.MaskedArray(item['FLUX'] / level, mask=item['FLAGS'] == FLAG_BITS['NODATA'])
        part = (wave > limits[0]) & (wave < limits[1])
        shade(ax, wave[part], ((item['FLAGS'] & FLAG_BITS['FILLED']) > 0)[part], color=FILL_COLOR)
        ax.step(wave[part], flux[part], where='mid', color=MODEL_COLOR, lw=0.9)
        if limits[1] - limits[0] > 1000.:
            # The brightest lines are cut off, to show the others
            ax.set_ylim(0., 1.2 * np.percentile(flux.compressed(), 97.))
        count = item['header']['NEXPTOT']
        ax.text(
            0.01, 0.93, f'{item["header"]["SETUP"]}, R = {item["header"]["RESOLVE"]}, '
            f'{count} exposure{"s" if count > 1 else ""}',
            transform=ax.transAxes, va='top', fontsize=8
        )
    return fig


def plot_archive(args, model, limits):
    """
    Compare the 600/7500 spectrum and model with the spectrum in PypeIt.

    The signal in the spectrum of PypeIt is measured and printed.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    model : :obj:`tuple`
        The output of :func:`~maui_wowie.sky_model.multislit.load_lines`.
    limits : :obj:`list` of :obj:`float`
        Wavelength range around the signal.

    Returns
    -------
    fig : :class:`matplotlib.figure.Figure`
        The figure.
    """
    with fits.open(args.archive) as hdu:
        archive_wave = hdu['WAVELENGTH'].data.astype(float)
        archive_flux = hdu['FLUX'].data.astype(float)
    folder = args.root / 'keck_lris_red'
    path = next(
        x for x in sorted((folder / 'stitched').glob('sky_*.fits'))
        if fits.getheader(x, 0)['SETUP'] == 'long_600_7500_d560'
    )
    spec = Table.read(path, hdu='SPEC')
    clean = load_model(folder / 'models' / 'sky_model_long_600_7500_d560.fits')
    wave, flux = (np.array(spec[x], dtype=float) for x in ['WAVE', 'FLUX'])
    good = np.array(spec['MASK']) == 0
    # On an even grid; there are no errors, only the scatter about the fit
    grid = np.arange(archive_wave[0], min(archive_wave[-1], 7500.), 1.25)
    sky = np.interp(grid, archive_wave, archive_flux)
    everywhere = np.ones(grid.size, dtype=bool)
    offset, spread, number = measure_offset(grid, sky, everywhere, 4.5, model)
    sky = np.interp(grid + offset, archive_wave, archive_flux)
    fwhm = measure_fwhm(grid, sky, everywhere, 4.5, model, args.signal_range)
    found = find_excess(
        grid, sky, np.zeros(grid.size) + 1e-3 * np.median(sky), everywhere, fwhm, model,
        args.signal_range
    )
    print(
        f'{args.archive.name}: FWHM {fwhm:.1f} A, offset {offset:.2f} A (within {spread:.2f} A '
        f'in {number} windows)'
    )
    for part in found['regions']:
        line = describe(grid, found['excess'], found['base'], found['error'], part)
        print(
            f'  signal at {line["center"]:.1f} A (peak {line["peak"]:.1f}), '
            f'{line["wmin"]:.1f}-{line["wmax"]:.1f} A, EW {line["ew"]:.1f} +/- '
            f'{line["ew_err"]:.1f} A, S/N {np.amax(found["snr"][part]):.0f}'
        )

    date_obs = fits.getheader(path, 0)['DATE-OBS']
    items = [
        ('Spectrum in PypeIt', grid, sky / found['level'], 'k'),
        (f'Exposure of UT {date_obs}', wave, flux, DATA_COLOR),
        ('Sky model', wave, clean['FLUX'].astype(float), MODEL_COLOR)
    ]
    level = clean['CONTINUUM'][np.argmin(np.absolute(wave - 6700.))]
    both = good & (wave > grid[0] + 5.) & (wave < 7490.)
    ratio = (clean['FLUX'] / level)[both] / np.interp(wave[both], grid, sky / found['level'])
    outside = (wave[both] < args.signal_range[0]) | (wave[both] > args.signal_range[1])
    low, middle, high = np.percentile(ratio[outside], [16., 50., 84.])
    print(f'  model / spectrum in PypeIt: median {middle:.2f}, 16-84% {low:.2f}-{high:.2f}')
    fig, axes = plt.subplots(nrows=2, figsize=(10, 7))
    fig.subplots_adjust(left=0.075, right=0.985, bottom=0.075, top=0.9, hspace=0.2)
    fig.text(0.075, 0.96, 'Keck/LRIS red 600/7500: comparison with the spectrum in PypeIt',
             fontsize=12, weight='bold')
    fig.text(0.075, 0.93, 'In units of the continuum at 6700 $\\AA$; not flux calibrated',
             fontsize=8, color='0.3')
    for ax, span in zip(axes, [[5400., 7500.], limits]):
        for name, x, y, color in items:
            y = y if name.startswith('Spectrum') else y / level
            part = (x > span[0]) & (x < span[1])
            if not name.startswith('Spectrum'):
                part &= good
            ax.step(x[part], y[part], where='mid', color=color, lw=0.9, label=name)
        ax.set_xlim(*span)
        ax.set_ylabel('Sky', fontsize=9)
        ax.minorticks_on()
        ax.tick_params(which='both', labelsize=7)
    axes[0].set_ylim(0., 8.)
    axes[0].legend(fontsize=8, frameon=False, loc='upper left')
    axes[1].set_xlabel(r'Vacuum wavelength, observatory frame ($\AA$)', fontsize=9)
    return fig


def main(args):
    """
    Make the figure.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    """
    folder = args.root / 'keck_lris_red'
    outfile = folder / 'sky_models_signal.pdf' if args.outfile is None else args.outfile
    model = load_lines(args.root / 'keck_hires' / 'models' / 'sky_model_combined.fits')
    limits = [6620., 6800.]
    files = sorted((folder / 'stitched').glob('sky_*.fits'))
    # The mask with 13 exposures in one night has its own page
    series = [path for path in files if path.stem.startswith('sky_r170320')]
    models = [load_model(path) for path in sorted((folder / 'models').glob('sky_model_*.fits'))]
    with PdfPages(outfile) as pdf:
        for fig in [
            plot_exposures(
                [x for x in files if x not in series], model, args.signal_range, limits
            ), plot_exposures(series, model, args.signal_range, limits),
            plot_models(models, limits, 'Keck/LRIS red sky models in the range of the signal'),
            plot_models(models, [5000., 7500.], 'Keck/LRIS red sky models'),
            plot_archive(args, model, limits)
        ]:
            pdf.savefig(fig)
            plt.close(fig)
    print(f'Wrote: {outfile}')


if __name__ == '__main__':
    main(get_parser().parse_args())
