"""
Inventory of the on-sky frames in the PypeIt development suite that can be
used to build the Keck sky models.

The raw headers of every setup folder of the requested spectrographs are read
with :class:`~pypeit.metadata.PypeItMetaData`, and the frames are typed with
the same (spectrograph-specific) rules as used by ``pypeit_setup``.  Object
frames are those that PypeIt types as ``science`` or ``standard``; exposure
time is never used to select them.  No data are reduced.

Two tables are written to the output directory:

    - ``devsuite_inventory.ecsv``: one row per object frame.
    - ``devsuite_inventory_summary.ecsv``: one row per setup folder.

Usage::

    conda run -n pypeit14 python -m maui_wowie.sky_model.inventory
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

from astropy import units
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import MaskedColumn, Table
from astropy.time import Time
import numpy as np

from pypeit.core import standard
from pypeit.inputfiles import PypeItFile
from pypeit.metadata import PypeItMetaData
from pypeit.spectrographs.util import load_spectrograph


def get_parser():
    """
    Construct the command-line argument parser.

    Returns
    -------
    parser : :class:`argparse.ArgumentParser`
        The parser.
    """
    parser = argparse.ArgumentParser(
        description='Inventory of the object frames in the PypeIt development suite.'
    )
    parser.add_argument(
        '--devsuite', type=str,
        default='/Users/xavier/Projects/PypeIt/PypeIt-development-suite',
        help='Top-level directory of the PypeIt development suite.'
    )
    parser.add_argument(
        '--outdir', type=str, default='/Users/xavier/Astronomy/data/MauiWowie/sky_model',
        help='Directory for the output tables.'
    )
    parser.add_argument(
        '--spectrographs', type=str, nargs='+',
        default=[
            'keck_hires', 'keck_hires_orig', 'keck_esi', 'keck_lris_red', 'keck_lris_red_orig',
            'keck_lris_red_mark4', 'keck_deimos'
        ],
        help='PypeIt names of the spectrographs to include.'
    )
    parser.add_argument(
        '--min_exptime', type=float, default=250.,
        help='Exposure time (s) that defines a long frame in the summary.'
    )
    parser.add_argument(
        '--nproc', type=int, default=6, help='Number of setups to read in parallel.'
    )
    return parser


def load_supported_setups(devsuite):
    """
    Load the setups supported by ``pypeit_test``.

    The dictionary is read by executing ``test_scripts/setups.py`` on its own,
    which avoids importing the rest of the development-suite test code.

    Parameters
    ----------
    devsuite : :class:`pathlib.Path`
        Top-level directory of the development suite.

    Returns
    -------
    setups : :obj:`dict`
        Lists of the supported setup names, keyed by spectrograph.
    """
    spec = spec_from_file_location(
        'devsuite_setups', devsuite / 'test_scripts' / 'setups.py'
    )
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.all_setups


def used_object_frames(pypeit_file):
    """
    Find the object frames listed (not commented out) in a PypeIt file.

    Parameters
    ----------
    pypeit_file : :class:`pathlib.Path`
        PypeIt file used by ``pypeit_test`` for a setup.  It may not exist.

    Returns
    -------
    frames : :obj:`set`
        Names of the ``science`` and ``standard`` frames, without any
        ``.gz`` extension.  Empty if the file does not exist.
    """
    if not pypeit_file.exists():
        return set()
    # Do not vet: the raw-data paths in these files are those of other machines
    data = PypeItFile.from_file(str(pypeit_file), vet=False).data
    return {
        str(row['filename']).strip().removesuffix('.gz') for row in data
        if is_object_type(str(row['frametype']))
    }


def is_object_type(frametype):
    """
    Determine if a PypeIt frame type is that of an on-sky object frame.

    Parameters
    ----------
    frametype : :obj:`str`
        Comma-separated list of PypeIt frame types.

    Returns
    -------
    is_object : :obj:`bool`
        True if the types include ``science`` or ``standard``.
    """
    types = [t.strip() for t in frametype.split(',')]
    return 'science' in types or 'standard' in types


def j2000_coordinates(ra, dec, header):
    """
    Convert the telescope coordinates of a frame to J2000.

    The original HIRES headers can give B1950 coordinates, which PypeIt
    copies without precession.  The offset (about 0.6 deg) would prevent a
    match to the archive of standard stars.

    Parameters
    ----------
    ra, dec : :obj:`float`
        Coordinates from the PypeIt metadata, in degrees.
    header : :class:`astropy.io.fits.Header`
        Primary header, used for its ``EQUINOX`` keyword.

    Returns
    -------
    ra, dec : :obj:`float`
        The J2000 coordinates in degrees.
    """
    try:
        equinox = float(header.get('EQUINOX', 2000.))
    except (TypeError, ValueError):
        # Undefined or non-numeric keyword; assume J2000
        equinox = 2000.
    if equinox != 1950.:
        return float(ra), float(dec)
    coord = SkyCoord(ra * units.deg, dec * units.deg, frame='fk4', equinox='B1950').icrs
    return coord.ra.deg, coord.dec.deg


def as_float(value):
    """
    Convert a metadata value to a float, if possible.

    Parameters
    ----------
    value : object
        Metadata value, which may be missing or non-numeric.

    Returns
    -------
    value : :obj:`float`, None
        The value, or None if it is not a finite number.
    """
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    return value if np.isfinite(value) else None


def read_setup(setup_dir, spectrograph, supported, pypeit_file):
    """
    Type all of the raw frames in one setup folder and collect its object
    frames.

    Only files directly in the folder are read; sub-folders (e.g.,
    ``removed``) are ignored.

    Parameters
    ----------
    setup_dir : :class:`pathlib.Path`
        Folder with the raw frames.
    spectrograph : :obj:`str`
        PypeIt name of the spectrograph.
    supported : :obj:`bool`
        Flag that ``pypeit_test`` supports the setup.
    pypeit_file : :class:`pathlib.Path`
        PypeIt file used by ``pypeit_test`` for this setup.

    Returns
    -------
    rows : :obj:`list`
        One dictionary per object frame.
    nfiles : :obj:`int`
        Number of raw frames in the folder.
    untyped : :obj:`list`
        Names of the frames to which PypeIt could not assign a type.
    """
    # Sort for reproducibility; both compressed and uncompressed files are used
    files = sorted(
        f for f in setup_dir.iterdir() if f.is_file() and f.name.endswith(('.fits', '.fits.gz'))
    )

    # Read the metadata and assign the frame types, as done by pypeit_setup
    spec = load_spectrograph(spectrograph)
    fitstbl = PypeItMetaData(
        spec, spec.default_pypeit_par(), files=[str(f) for f in files], strict=False
    )
    fitstbl.get_frame_types(flag_unknown=True)

    used = used_object_frames(pypeit_file)
    rows, untyped = [], []
    for frame in fitstbl.table:
        # PypeIt prepends "# " to the names of the frames that it cannot type
        filename = str(frame['filename']).lstrip('# ')
        frametype = str(frame['frametype'])
        if frametype == 'None':
            untyped.append(filename)
        if not is_object_type(frametype):
            continue

        # Match the pointing to the PypeIt archive of standard stars, with the
        # tolerance (arcmin) used by PypeIt when it types the frames
        header = fits.getheader(setup_dir / filename)
        ra, dec = j2000_coordinates(frame['ra'], frame['dec'], header)
        is_std = bool(standard.get_archive_standard(ra, dec, tol=10., check=True))

        # Central wavelength; only defined for LRIS and DEIMOS.  PypeIt sets it
        # to 0.1 if it is zero in the LRIS header; treat that as missing.
        cenwave = None
        if 'cenwave' in fitstbl.keys():
            cenwave = as_float(frame['cenwave'])
        elif spectrograph == 'keck_deimos':
            cenwave = as_float(frame['dispangle'])
        if cenwave is not None and cenwave < 1.:
            cenwave = None

        time = Time(float(frame['mjd']), format='mjd', scale='utc')
        rows.append({
            'spectrograph': spectrograph, 'setup': setup_dir.name, 'filename': filename,
            'frametype': frametype, 'archive_std': is_std, 'target': str(frame['target']).strip(),
            'ra': ra, 'dec': dec, 'ut_date': time.strftime('%Y-%m-%d'),
            'ut_time': time.strftime('%H:%M:%S'), 'mjd': time.mjd,
            'exptime': as_float(frame['exptime']), 'airmass': as_float(frame['airmass']),
            'binning': str(frame['binning']), 'decker': str(frame['decker']).strip(),
            'dispname': str(frame['dispname']).strip(),
            'cenwave': cenwave,
            'dichroic': str(frame['dichroic']) if 'dichroic' in fitstbl.keys() else None,
            'supported': supported,
            'in_pypeit_file': filename.removesuffix('.gz') in used
        })
    return rows, len(files), untyped


def build_table(rows):
    """
    Build the inventory table from the rows of all setups.

    Parameters
    ----------
    rows : :obj:`list`
        Dictionaries with the same keys, one per frame.  Missing values are
        None and are masked in the table.

    Returns
    -------
    table : :class:`astropy.table.Table`
        The inventory, with a ``duplicate`` column that flags the second and
        later copies of an exposure that is in more than one setup folder.
    """
    table = Table()
    for key in rows[0].keys():
        values = [row[key] for row in rows]
        mask = [v is None for v in values]
        # The fill value takes its type from the first valid value
        valid = [v for v in values if v is not None]
        fill = type(valid[0])() if len(valid) > 0 else 0.
        filled = [fill if v is None else v for v in values]
        table[key] = MaskedColumn(filled, mask=mask) if any(mask) else filled

    # An exposure is identified by its spectrograph and start time (to 0.1 s).
    # Copies in setups supported by pypeit_test take precedence.
    seen, duplicate = set(), np.zeros(len(table), dtype=bool)
    order = np.argsort(np.logical_not(np.array(table['supported'])), kind='stable')
    for i in order:
        key = (table['spectrograph'][i], round(table['mjd'][i] * 864000))
        duplicate[i] = key in seen
        seen.add(key)
    table['duplicate'] = duplicate

    # Documentation and units for the saved file
    for key in ['ra', 'dec']:
        table[key].unit = 'deg'
        table[key].format = '.5f'
    table['mjd'].unit = 'd'
    table['mjd'].format = '.6f'
    table['exptime'].unit = 's'
    table['exptime'].format = '.1f'
    table['airmass'].format = '.3f'
    if 'cenwave' in table.keys():
        table['cenwave'].unit = 'Angstrom'
        table['cenwave'].format = '.1f'
    descriptions = {
        'frametype': 'Frame type assigned by PypeIt',
        'archive_std': 'Pointing within 10 arcmin of a star in the PypeIt standard archive',
        'ra': 'J2000 (B1950 headers are precessed)', 'binning': 'Spectral,spatial',
        'cenwave': 'Central wavelength requested, from the header',
        'supported': 'Setup is in test_scripts/setups.py',
        'in_pypeit_file': 'Frame is reduced by the PypeIt file of the dev suite',
        'duplicate': 'Copy of an exposure listed in another setup folder'
    }
    for key, description in descriptions.items():
        table[key].description = description
    return table


def standard_frames(table):
    """
    Select the standard-star frames of the inventory.

    Parameters
    ----------
    table : :class:`astropy.table.Table`
        The inventory; see :func:`build_table`.

    Returns
    -------
    is_std : :class:`numpy.ndarray`
        Boolean array that is True for the frames that PypeIt typed as
        ``standard`` or that match its archive of standard stars.
    """
    typed = np.char.find(np.array(table['frametype']).astype(str), 'standard') >= 0
    return np.array(table['archive_std']) | typed


def summarize(table, setups, min_exptime):
    """
    Summarize the inventory by setup.

    Parameters
    ----------
    table : :class:`astropy.table.Table`
        The inventory; see :func:`build_table`.
    setups : :obj:`list`
        Tuples with the spectrograph, setup name, support flag, number of raw
        files and number of untyped files of every folder.  Used so that
        setups without object frames are included.
    min_exptime : :obj:`float`
        Minimum exposure time (s) of a long frame.

    Returns
    -------
    summary : :class:`astropy.table.Table`
        One row per setup.  ``nlong`` counts the long object frames, split
        into ``nlong_std`` (standard stars) and ``nlong_sci`` (the rest).
        ``nights`` and ``nights_sci`` are the number of UT dates on which the
        ``nlong`` and ``nlong_sci`` frames were taken, and ``nlong_sci_used``
        is the number of ``nlong_sci`` frames in the dev-suite PypeIt file.
    """
    is_std = standard_frames(table)
    is_long = np.array(table['exptime']) >= min_exptime
    rows = []
    for spectrograph, setup, supported, nfiles, nuntyped in setups:
        in_setup = (table['spectrograph'] == spectrograph) & (table['setup'] == setup)
        long_frames = in_setup & is_long
        science = long_frames & np.logical_not(is_std)
        rows.append({
            'spectrograph': spectrograph, 'setup': setup, 'supported': supported,
            'nfiles': nfiles, 'nuntyped': nuntyped, 'nobject': int(np.sum(in_setup)),
            'nlong': int(np.sum(long_frames)), 'nights': len(set(table['ut_date'][long_frames])),
            'nlong_std': int(np.sum(long_frames & is_std)), 'nlong_sci': int(np.sum(science)),
            'nights_sci': len(set(table['ut_date'][science])),
            'nlong_sci_used': int(np.sum(science & np.array(table['in_pypeit_file']))),
            'nlong_dup': int(np.sum(long_frames & np.array(table['duplicate'])))
        })
    return Table(rows=rows)


def main(args):
    """
    Build the inventory and write the tables.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    """
    devsuite = Path(args.devsuite)
    supported = load_supported_setups(devsuite)

    # Submit one job per setup folder
    jobs = []
    with ProcessPoolExecutor(max_workers=args.nproc) as pool:
        for spectrograph in args.spectrographs:
            instr_dir = devsuite / 'RAW_DATA' / spectrograph
            for setup_dir in sorted(p for p in instr_dir.iterdir() if p.is_dir()):
                is_supported = setup_dir.name in supported.get(spectrograph, [])
                pypeit_file = (
                    devsuite / 'pypeit_files' / f'{spectrograph}_{setup_dir.name.lower()}.pypeit'
                )
                job = pool.submit(read_setup, setup_dir, spectrograph, is_supported, pypeit_file)
                jobs.append((spectrograph, setup_dir.name, is_supported, job))

    # Collect the results in order; any failure in a job is raised here
    rows, setups = [], []
    for spectrograph, setup, is_supported, job in jobs:
        setup_rows, nfiles, untyped = job.result()
        rows += setup_rows
        setups.append((spectrograph, setup, is_supported, nfiles, len(untyped)))
        if len(untyped) > 0:
            print(f'Untyped frames in {spectrograph}/{setup}: ' + ', '.join(untyped))

    # Write the tables
    table = build_table(rows)
    summary = summarize(table, setups, args.min_exptime)
    summary.meta['min_exptime'] = args.min_exptime
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    table.write(outdir / 'devsuite_inventory.ecsv', overwrite=True)
    summary.write(outdir / 'devsuite_inventory_summary.ecsv', overwrite=True)
    summary.pprint(max_lines=-1, max_width=-1)
    print(f'{len(table)} object frames in {len(summary)} setups; tables written to {outdir}')


if __name__ == '__main__':
    main(get_parser().parse_args())
