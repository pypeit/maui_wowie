r"""
Figure of the Maui Wowie mask in the Keck/HIRES sky spectra.

There is one panel per exposure, in time order, with the sky spectrum, the
wavelengths that are masked and the Paranal sky atlas scaled to the exposure.
Exposures without data at these wavelengths are left out.

Run :mod:`maui_wowie.sky_model.signal_mask` first.

Usage::

    conda run -n pypeit14 python -m maui_wowie.plots.signal_mask_hires
"""
import argparse
from datetime import date
from pathlib import Path

from astropy.io import fits
from astropy.table import Table
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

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
    parser = argparse.ArgumentParser(description='Plot the mask of the signal.')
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
    parser.add_argument(
        '--wave_range', type=float, nargs=2, default=[6690., 6745.], metavar=('WMIN', 'WMAX'),
        help='Wavelength range to plot.'
    )
    parser.add_argument('--nrows', type=int, default=5, help='Number of exposures per page.')
    parser.add_argument(
        '--outfile', type=Path, default=data / 'signal_mask.pdf', help='Output PDF file.'
    )
    return parser


def plot_exposure(ax, path, atlas, wave_range):
    """
    Plot the sky and the mask of one exposure.

    Parameters
    ----------
    ax : :class:`matplotlib.axes.Axes`
        Where to plot.
    path : :class:`pathlib.Path`
        File of the exposure.
    atlas : :obj:`tuple`
        Wavelengths and contrast of the Paranal atlas, and the wavelengths of
        its ghosts.
    wave_range : :obj:`list` of :obj:`float`
        Wavelength range.
    """
    header = fits.getheader(path, 0)
    spec = Table.read(path, hdu='SPEC')
    shown = (spec['WAVE'] > wave_range[0]) & (spec['WAVE'] < wave_range[1])
    # Order with the most data in the range
    numbers, counts = np.unique(
        np.array(spec['ORDER'][shown & (spec['MASK'] == 0)]), return_counts=True
    )
    order = int(numbers[np.argmax(counts)])
    part = spec[spec['ORDER'] == order]
    good = np.array(part['MASK'] == 0)
    signal = np.array(part['SIGNAL'])
    wave, sky = np.array(part['WAVE'], dtype=float), 1e3 * np.array(part['SKY'], dtype=float)
    step = np.median(np.diff(wave))

    # Masked wavelengths
    edges = np.flatnonzero(np.diff(np.concatenate(([0], signal.astype(int), [0]))))
    for start, end in zip(edges[::2], edges[1::2]):
        ax.axvspan(
            wave[start] - step / 2, wave[end-1] + step / 2, color='#f6d9c8', lw=0,
            label='Masked as signal'
        )
    # Atlas on the continuum, which is found without the masked bins
    use = good & np.logical_not(signal)
    base = np.interp(wave, wave[use], continuum(sky[use], step))
    scale = 1e3 * fit_atlas(
        spec, [order - 1, order, order + 1], atlas[0], atlas[1], [tuple(wave_range)] + atlas[2]
    )
    floor = 0.05 * np.median(base)
    ax.step(
        wave, np.ma.MaskedArray(np.maximum(sky, floor), mask=np.logical_not(good)),
        where='mid', color='#257de0', lw=0.7, label='Sky (data)'
    )
    ax.plot(
        wave, np.ma.MaskedArray(
            base + scale * np.interp(wave, atlas[0], atlas[1]), mask=np.logical_not(good)
        ), color='k', lw=0.9, label='Paranal atlas, scaled'
    )
    ax.set_yscale('log')
    inside = good & (wave > wave_range[0]) & (wave < wave_range[1])
    level = np.median(base[inside])
    ax.set_ylim(0.4 * level, max(1.5 * np.amax(sky[inside]), 5. * level))
    ax.set_xlim(*wave_range)
    ax.minorticks_on()
    ax.tick_params(which='both', labelsize=7)
    ax.set_title(
        f'UT {header["DATE-OBS"]} {header["UT"][:5]}   {header["TARGET"]}   '
        f'{header["EXPTIME"]:.0f} s   {header["KOAID"]}   {header["SETUP"][:44]}', fontsize=8,
        loc='left', pad=3
    )


def main(args):
    """
    Make the figure.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    """
    files = []
    for path in sorted(args.indir.glob('sky_*.fits')):
        spec = Table.read(path, hdu='SPEC')
        if 'SIGNAL' not in spec.colnames:
            raise ValueError(f'{path.name} has no mask; run signal_mask first.')
        inside = (spec['WAVE'] > args.wave_range[0]) & (spec['WAVE'] < args.wave_range[1])
        if np.any(inside & (spec['MASK'] == 0)):
            files.append(path)

    wave = np.arange(args.wave_range[0] - 300, args.wave_range[1] + 300, 0.01)
    contrast = load_contrast(args.paranal, wave)
    ghosts = find_ghosts(wave, contrast)
    for start, end in ghosts:
        contrast[(wave > start) & (wave < end)] = 0.

    npage = int(np.ceil(len(files) / args.nrows))
    with PdfPages(args.outfile) as pdf:
        for i in range(npage):
            fig, axes = plt.subplots(nrows=args.nrows, figsize=(11, 2.3 * args.nrows), sharex=True)
            fig.subplots_adjust(left=0.07, right=0.985, bottom=0.05, top=0.935, hspace=0.24)
            group = files[i*args.nrows:(i+1)*args.nrows]
            handles = {}
            for ax, path in zip(axes, group):
                plot_exposure(ax, path, (wave, contrast, ghosts), args.wave_range)
                for handle, label in zip(*ax.get_legend_handles_labels()):
                    handles.setdefault(label, handle)
            for ax in axes[len(group):]:
                ax.set_visible(False)
            last = axes[len(group)-1]
            last.tick_params(labelbottom=True)
            last.set_xlabel(r'Vacuum wavelength, observatory frame ($\AA$)', fontsize=9)
            fig.supylabel('Sky (10$^{-3}$ e$^-$ s$^{-1}$ pix$^{-1}$)', fontsize=9, x=0.012)
            fig.text(
                0.07, 0.978, 'Keck/HIRES: wavelengths masked as Maui Wowie signal', fontsize=12,
                weight='bold'
            )
            fig.legend(
                handles.values(), handles.keys(), loc='upper right',
                bbox_to_anchor=(0.99, 0.993), ncol=3, fontsize=8, frameon=False
            )
            fig.text(
                0.985, 0.006, f'Made {date.today().isoformat()}   |   page {i+1}', ha='right',
                fontsize=7, color='0.4'
            )
            pdf.savefig(fig)
            plt.close(fig)
    print(f'Wrote: {args.outfile} ({npage} pages, {len(files)} exposures)')


if __name__ == '__main__':
    main(get_parser().parse_args())
