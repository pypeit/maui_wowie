r"""
Mask the Maui Wowie signal in the extracted Keck/HIRES sky spectra.

The signal is a set of narrow lines at 6690-6745 Angstroms that vary between
exposures and are absent from the Paranal sky atlas.  In every exposure, the
continuum and the airglow (the atlas scaled to the exposure) are subtracted,
the remaining lines are found with a matched filter, and each line is masked
out to where it meets the continuum.

The mask is written to the column ``SIGNAL`` of the ``SPEC`` extension of the
files made by :mod:`maui_wowie.sky_model.extract`.  It is separate from
``MASK``, and the spectra are not changed, so the signal can be recovered.
Extracting the exposures again removes the column.

The lines are listed in a table, one row per line: its wavelength, its height
above the continuum (electrons per second per pixel), its signal-to-noise
ratio, and the wavelengths where the mask starts and ends.  ``DOUBTFUL`` is set
for the lines of the exposures given with ``--doubtful``, which are masked but
may not be the Maui Wowie signal.

Usage::

    conda run -n pypeit14 python -m maui_wowie.sky_model.signal_mask
"""
import argparse
from pathlib import Path

from astropy.io import fits
from astropy.table import Table
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks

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
    parser = argparse.ArgumentParser(description='Mask the signal in the HIRES sky spectra.')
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
        help='Wavelength range in which to mask lines.'
    )
    parser.add_argument(
        '--doubtful', type=str, nargs='+', default=['HI.20050702'],
        help='Exposures with lines that may not be the signal, by the start of the KOA '
             'identifier.  The default is HS1700+6416, with one line at 6726.5 Angstroms.'
    )
    parser.add_argument(
        '--outfile', type=Path, default=data / 'signal_lines.ecsv', help='Table of the lines.'
    )
    return parser


def matched_filter(excess, sigma, width):
    """
    Smooth a spectrum with a Gaussian and propagate the noise.

    Parameters
    ----------
    excess : :class:`numpy.ndarray`
        Spectrum without its continuum.
    sigma : :class:`numpy.ndarray`
        Error of the spectrum.
    width : :obj:`float`
        Standard deviation of the Gaussian (bins).

    Returns
    -------
    smooth : :class:`numpy.ndarray`
        Smoothed spectrum.
    snr : :class:`numpy.ndarray`
        Smoothed spectrum divided by its error.
    """
    half = int(np.ceil(4. * width))
    kernel = np.exp(-0.5 * (np.arange(-half, half + 1) / width)**2)
    kernel /= np.sum(kernel)
    smooth = np.convolve(excess, kernel, mode='same')
    error = np.sqrt(np.convolve(sigma**2, kernel**2, mode='same'))
    return smooth, smooth / error


def find_signal(
    wave, sky, model, sigma, airglow, contrast, fwhm, wave_range, threshold=5., group=3.5,
    reach=6., margin=0.4, max_airglow=4., min_level=0.3
):
    """
    Find the lines that are not airglow and the wavelengths they cover.

    A line has to be detected at ``threshold``.  The lines come in groups, so
    fainter lines are accepted near one that is.  A line also has to be in
    PypeIt's sky model, which rejects single bad pixels.

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Wavelengths of the good bins of one order.
    sky : :class:`numpy.ndarray`
        Sky spectrum.
    model : :class:`numpy.ndarray`
        PypeIt's sky model.
    sigma : :class:`numpy.ndarray`
        Error of the spectrum.
    airglow : :class:`numpy.ndarray`
        Atlas scaled to the exposure, without its continuum.
    contrast : :class:`numpy.ndarray`
        Contrast of the atlas.
    fwhm : :obj:`float`
        Resolution (Angstroms).
    wave_range : :obj:`list` of :obj:`float`
        Range in which to look for lines.
    threshold : :obj:`float`, optional
        Lowest signal-to-noise ratio of a line.
    group : :obj:`float`, optional
        Lowest signal-to-noise ratio of a line close to another.
    reach : :obj:`float`, optional
        Largest distance to the other line (Angstroms).
    margin : :obj:`float`, optional
        Smallest width to mask on each side of a line (Angstroms).
    max_airglow : :obj:`float`, optional
        A line within 0.25 Angstroms of a line of the atlas is airglow unless
        it is this many times brighter than expected.  The mask of a neighboring
        line stops at an airglow line unless the signal is bright there.
    min_level : :obj:`float`, optional
        Ignore the ends of the order, where the continuum is below this
        fraction of its median.

    Returns
    -------
    lines : :obj:`list` of :obj:`dict`
        For each line, ``wave``, ``height``, ``snr``, ``start`` and ``end``.
    """
    step = np.median(np.diff(wave))
    width = max(fwhm, 0.15) / 2.355 / step
    masked = np.zeros(wave.size, dtype=bool)
    lines = []
    # Wavelengths of the airglow lines that can be seen
    peaks, _ = find_peaks(contrast, height=0.6, prominence=0.4)
    protect = np.zeros(wave.size, dtype=bool)
    for i in peaks:
        protect |= np.absolute(wave - wave[i]) < 0.2
    # The lines raise the continuum estimate, so repeat with the lines masked
    for _ in range(3):
        clean = sky.copy()
        if np.any(masked):
            clean[masked] = np.interp(wave[masked], wave[~masked], sky[~masked])
        base = continuum(clean, step)
        excess = sky - base - airglow
        smooth, snr = matched_filter(excess, sigma, width)
        in_model, _ = matched_filter(model - continuum(model, step) - airglow, sigma, width)
        expected, _ = matched_filter(airglow, sigma, width)
        peaks, _ = find_peaks(snr, height=group, prominence=group / 2.)

        accepted = []
        for i in peaks:
            if wave[i] < wave_range[0] or wave[i] > wave_range[1]:
                continue
            if base[i] < min_level * np.median(base):
                continue
            # Reject bad pixels
            if in_model[i] < 0.3 * smooth[i]:
                continue
            close = np.absolute(wave - wave[i]) < 0.25
            if (
                np.amax(contrast[close]) > 0.4
                and smooth[i] + expected[i] < max_airglow * np.amax(expected[close])
            ):
                continue
            accepted.append(i)
        strong = [i for i in accepted if snr[i] > threshold]
        accepted = [
            i for i in accepted if any(abs(wave[i] - wave[j]) <= reach for j in strong)
        ]

        lines = []
        masked = np.zeros(wave.size, dtype=bool)
        for i in accepted:
            # Follow the line on both sides until it is lost in the noise
            start, end = i, i
            limit = np.where(protect, threshold, 1.)
            while start > 0 and snr[start-1] > limit[start-1]:
                start -= 1
            while end < wave.size - 1 and snr[end+1] > limit[end+1]:
                end += 1
            low = min(wave[start], wave[i] - margin)
            high = max(wave[end], wave[i] + margin)
            masked |= (wave >= low) & (wave <= high)
            lines.append({
                'wave': wave[i], 'height': smooth[i], 'snr': snr[i], 'start': low, 'end': high
            })
    return lines


def mask_exposure(path, atlas, wave_range):
    """
    Mask the signal in one exposure and update its file.

    Parameters
    ----------
    path : :class:`pathlib.Path`
        File made by :mod:`maui_wowie.sky_model.extract`.
    atlas : :obj:`tuple`
        Wavelengths and contrast of the Paranal atlas, and the wavelengths of
        its ghosts.
    wave_range : :obj:`list` of :obj:`float`
        Wavelength range in which to mask lines.

    Returns
    -------
    rows : :obj:`list` of :obj:`dict`
        The lines.
    covered : :obj:`bool`
        Whether the exposure has data in the wavelength range.
    """
    header = fits.getheader(path, 0)
    spec = Table.read(path, hdu='SPEC')
    orders = Table.read(path, hdu='ORDERS')
    signal = np.zeros(len(spec), dtype=bool)
    atlas_wave, contrast, ghosts = atlas

    rows, covered = [], False
    for info in orders:
        if info['WAVEMAX'] < wave_range[0] or info['WAVEMIN'] > wave_range[1]:
            continue
        covered = True
        indx = np.where((spec['ORDER'] == info['ORDER']) & (spec['MASK'] == 0))[0]
        wave, sky, model, sigma = (
            np.array(spec[key][indx], dtype=float)
            for key in ['WAVE', 'SKY', 'SKYMODEL', 'SIGMA']
        )
        # SIGMA of the original detector is too large; use the actual scatter
        sigma *= info['CHI']
        # Smooth the atlas if the exposure has the lower resolution
        kernel = np.sqrt(max(info['FWHM']**2 - 0.18**2, 0.)) / 2.355
        level = contrast
        if kernel > 0:
            level = gaussian_filter1d(contrast, kernel / (atlas_wave[1] - atlas_wave[0]))
        near = [info['ORDER'] - 1, info['ORDER'], info['ORDER'] + 1]
        scale = fit_atlas(spec, near, atlas_wave, level, [tuple(wave_range)] + ghosts)
        level = np.interp(wave, atlas_wave, level)
        lines = find_signal(
            wave, sky, model, sigma, scale * level, level, info['FWHM'], wave_range
        )
        for line in lines:
            # Include the bad bins between the limits
            signal |= np.array(
                (spec['ORDER'] == info['ORDER']) & (spec['WAVE'] >= line['start'] - 1e-6)
                & (spec['WAVE'] <= line['end'] + 1e-6)
            )
            rows.append({
                'koaid': header['KOAID'], 'setup': header['SETUP'],
                'date': header['DATE-OBS'], 'ut': header['UT'][:8], 'order': info['ORDER'],
                **line
            })

    with fits.open(path) as hdu:
        header_list = [hdu[0].copy(), hdu['ORDERS'].copy()]
    spec['SIGNAL'] = signal
    fits.HDUList([
        header_list[0], fits.BinTableHDU(spec, name='SPEC'), header_list[1]
    ]).writeto(path, overwrite=True)
    return rows, covered


def main(args):
    """
    Mask the signal in all exposures.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    """
    files = sorted(args.indir.glob('sky_*.fits'))
    if len(files) == 0:
        raise FileNotFoundError(f'No sky spectra in {args.indir}.')
    # The neighboring orders are needed to scale the atlas
    wave = np.arange(args.wave_range[0] - 300, args.wave_range[1] + 300, 0.01)
    contrast = load_contrast(args.paranal, wave)
    ghosts = find_ghosts(wave, contrast)
    for start, end in ghosts:
        contrast[(wave > start) & (wave < end)] = 0.

    rows = []
    for path in files:
        lines, covered = mask_exposure(path, (wave, contrast, ghosts), args.wave_range)
        for line in lines:
            line['doubtful'] = any(line['koaid'].startswith(x) for x in args.doubtful)
        rows += lines
        text = ' '.join(f'{x["wave"]:.2f}' for x in lines) if covered else 'not covered'
        print(f'{path.stem[4:]}: {len(lines)} lines  {text}')
    table = Table(rows=rows)
    for name, fmt in [
        ('wave', '.2f'), ('height', '.3e'), ('snr', '.1f'), ('start', '.2f'), ('end', '.2f')
    ]:
        table[name].info.format = fmt
    table['wave'].unit = table['start'].unit = table['end'].unit = 'Angstrom'
    table['height'].unit = 'electron / (pixel s)'
    table.write(args.outfile, format='ascii.ecsv', overwrite=True)
    print(f'Wrote: {args.outfile} ({len(table)} lines)')


if __name__ == '__main__':
    main(get_parser().parse_args())
