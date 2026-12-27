"""
Reduce setups of the PypeIt development suite with ``pypeit_test`` and report
on the results.

By default, ``pypeit_test reduce`` is run for the requested spectrograph and
setups, with the output in the usual ``REDUX_OUT`` folder of the development
suite.  The PypeIt files of the development suite leave out some of the long
science exposures.  With ``--extra``, the setups with such exposures are
instead reduced directly with ``run_pypeit``, using a copy of the
development-suite PypeIt file with the missing exposures added.  Those
reductions are written to a separate folder.

The exposures are taken from the inventory; run
:mod:`maui_wowie.sky_model.inventory` first.

Usage::

    conda run -n pypeit14 python -m maui_wowie.sky_model.run_devsuite keck_hires
    conda run -n pypeit14 python -m maui_wowie.sky_model.run_devsuite keck_hires --extra
"""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import subprocess
import sys
import time

from astropy.table import Table
import numpy as np

from pypeit.inputfiles import PypeItFile
from pypeit.metadata import PypeItMetaData
from pypeit.specobjs import SpecObjs
from pypeit.spectrographs.util import load_spectrograph

from maui_wowie.sky_model.inventory import standard_frames


def get_parser():
    """
    Construct the command-line argument parser.

    Returns
    -------
    parser : :class:`argparse.ArgumentParser`
        The parser.
    """
    parser = argparse.ArgumentParser(
        description='Reduce setups of the PypeIt development suite.'
    )
    parser.add_argument('spectrograph', type=str, help='PypeIt name of the spectrograph.')
    parser.add_argument(
        '-s', '--setups', type=str, nargs='+', default=None,
        help='Setups to reduce.  If not provided, use every supported setup of the inventory '
             'with a long science exposure, apart from the HIRES UV setups.'
    )
    parser.add_argument(
        '-t', '--threads', type=int, default=4, help='Number of setups to reduce in parallel.'
    )
    parser.add_argument(
        '--extra', default=False, action='store_true',
        help='Reduce the setups that have long science exposures missing from the '
             'development-suite PypeIt files, with those exposures added.'
    )
    parser.add_argument(
        '--report_only', default=False, action='store_true',
        help='Report on existing reductions without running anything.'
    )
    parser.add_argument(
        '--devsuite', type=str,
        default='/Users/xavier/Projects/PypeIt/PypeIt-development-suite',
        help='Top-level directory of the PypeIt development suite.'
    )
    parser.add_argument(
        '--outdir', type=str, default='/Users/xavier/Astronomy/data/MauiWowie/sky_model',
        help='Directory with the inventory; also used for the reports and, in its '
             'REDUX_EXTRA folder, for the --extra reductions.'
    )
    parser.add_argument(
        '--min_exptime', type=float, default=250.,
        help='Minimum exposure time (s) of the science exposures to add with --extra.'
    )
    parser.add_argument(
        '--wave_range', type=float, nargs=2, default=[5000., 7500.],
        help='Wavelength range of interest (Angstroms), used in the report.'
    )
    return parser


def select_science(table, spectrograph, min_exptime):
    """
    Select the long science exposures of a spectrograph from the inventory.

    Standard stars, duplicates, setups not supported by ``pypeit_test`` and
    the HIRES setups with the UV cross-disperser are excluded.

    Parameters
    ----------
    table : :class:`astropy.table.Table`
        The inventory.
    spectrograph : :obj:`str`
        PypeIt name of the spectrograph.
    min_exptime : :obj:`float`
        Minimum exposure time in seconds.

    Returns
    -------
    science : :class:`astropy.table.Table`
        The selected rows of the inventory.
    """
    keep = (
        (np.array(table['spectrograph']) == spectrograph)
        & (np.array(table['exptime']) >= min_exptime) & np.array(table['supported'])
        & np.logical_not(standard_frames(table)) & np.logical_not(np.array(table['duplicate']))
    )
    if spectrograph.startswith('keck_hires'):
        keep &= np.array(table['dispname']) != 'UV'
    return table[keep]


def template_file(devsuite, spectrograph, setup):
    """
    Construct the path of the PypeIt file that ``pypeit_test`` uses.

    Parameters
    ----------
    devsuite : :class:`pathlib.Path`
        Top-level directory of the development suite.
    spectrograph, setup : :obj:`str`
        Names of the spectrograph and setup.

    Returns
    -------
    pypeit_file : :class:`pathlib.Path`
        Path to the file.
    """
    return devsuite / 'pypeit_files' / f'{spectrograph}_{setup.lower()}.pypeit'


def science_stems(pypeit_file):
    """
    Get the names of the science frames that a PypeIt file reduces.

    Parameters
    ----------
    pypeit_file : :class:`pathlib.Path`
        The PypeIt file.

    Returns
    -------
    stems : :obj:`list`
        File names without the ``.fits`` or ``.fits.gz`` extension.
    """
    data = PypeItFile.from_file(str(pypeit_file), vet=False).data
    return [
        re.sub(r'\.fits(\.gz)?$', '', str(row['filename']).strip()) for row in data
        if 'science' in str(row['frametype']).split(',')
    ]


def build_row(raw_file, spectrograph, columns, template):
    """
    Build a row of a PypeIt file for a science frame that is not listed.

    Parameters
    ----------
    raw_file : :class:`pathlib.Path`
        The raw frame.
    spectrograph : :obj:`str`
        PypeIt name of the spectrograph.
    columns : :obj:`list`
        Names of the columns of the PypeIt file.
    template : :obj:`list`
        Values in the row of another science frame.  Used for the columns that
        are not header metadata, such as the calibration group.

    Returns
    -------
    values : :obj:`list`
        The value of each column, as strings.
    """
    spec = load_spectrograph(spectrograph)
    frame = PypeItMetaData(
        spec, spec.default_pypeit_par(), files=[str(raw_file)], strict=False
    ).table[0]
    values = []
    for column, default in zip(columns, template):
        if column == 'frametype':
            values.append('science')
        elif column in frame.colnames:
            values.append(str(frame[column]))
        else:
            values.append(default)
    return values


def same_configuration(row, template, columns, config_keys):
    """
    Check that two rows of a PypeIt file have the same instrument setup.

    A setup folder can hold exposures taken in another configuration, which
    must not be reduced with its calibrations.

    Parameters
    ----------
    row, template : :obj:`list`
        Values of the two rows, as strings.
    columns : :obj:`list`
        Names of the columns.
    config_keys : :obj:`list`
        Metadata that define a configuration of the spectrograph.  Those that
        are not in ``columns`` are ignored.

    Returns
    -------
    same : :obj:`bool`
        True if all of the values agree.  Numbers may differ by 0.01 or by
        0.1%, whichever is larger, to allow for the jitter of the encoders.
    """
    for key in config_keys:
        if key not in columns:
            continue
        a, b = row[columns.index(key)], template[columns.index(key)]
        try:
            a, b = float(a), float(b)
        except ValueError:
            # Not a number, e.g., the name of the filter
            if a != b:
                return False
            continue
        if abs(a - b) > max(0.01, 1e-3 * abs(b)):
            return False
    return True


def write_extra_file(template, rawdir, spectrograph, filenames, pypeit_file):
    """
    Copy a PypeIt file, adding science frames and correcting the raw path.

    Frames that are commented out in the original are restored.  Frames that
    are not listed are added at the end of the data block.  The rest of the
    file, including the reduction parameters, is unchanged.  Frames with a
    configuration that differs from that of the science frames already in the
    file are not added.

    Parameters
    ----------
    template : :class:`pathlib.Path`
        PypeIt file of the development suite.  It is not modified.
    rawdir : :class:`pathlib.Path`
        Folder with the raw frames.
    spectrograph : :obj:`str`
        PypeIt name of the spectrograph.
    filenames : :obj:`list`
        Names of the raw frames to add.
    pypeit_file : :class:`pathlib.Path`
        The file to write.  It is only written if a frame is added.

    Returns
    -------
    nadded : :obj:`int`
        Number of frames added.
    """
    lines = template.read_text().splitlines()
    stripped = [line.strip() for line in lines]
    start, end = stripped.index('data read'), stripped.index('data end')

    # Point to the raw data on this machine
    ipath = next(i for i in range(start+1, end) if stripped[i].startswith('path'))
    lines[ipath] = f' path {rawdir}'

    # The first line with column delimiters has the column names.  Some files
    # also have a delimiter at the start and end of each row.
    header = next(i for i in range(start+1, end) if '|' in lines[i])
    columns = [c.strip() for c in lines[header].strip().strip('|').split('|')]
    ifile, itype = columns.index('filename'), columns.index('frametype')

    # Parse the rows, including those that are commented out
    rows = {}
    for i in range(header+1, end):
        row = [c.strip() for c in lines[i].strip().lstrip('# ').strip('|').split('|')]
        if len(row) == len(columns):
            rows[i] = row
    # Use the first active science frame as the template
    template_row = next(
        row for i, row in rows.items()
        if not stripped[i].startswith('#') and 'science' in row[itype].split(',')
    )

    config_keys = load_spectrograph(spectrograph).configuration_keys()
    edge = '|' if stripped[header].startswith('|') else ''
    new, nadded = [], 0
    for filename in filenames:
        # Build the row from the header, whether or not the frame is listed
        row = build_row(rawdir / filename, spectrograph, columns, template_row)
        if not same_configuration(row, template_row, columns, config_keys):
            print(f'Not adding {filename}: its configuration differs from that of the setup.')
            continue
        nadded += 1
        listed = [i for i in rows if rows[i][ifile] == filename]
        if len(listed) > 0:
            # Restore the line that is commented out
            lines[listed[0]] = lines[listed[0]].strip().lstrip('# ')
        else:
            new.append(edge + ' | '.join(row) + edge)
    if nadded == 0:
        return 0
    last = max(rows)
    lines[last+1:last+1] = new
    pypeit_file.parent.mkdir(parents=True, exist_ok=True)
    pypeit_file.write_text('\n'.join(lines) + '\n')
    return nadded


def clear_spec1d(rdxdir):
    """
    Remove the ``spec1d`` files of an earlier reduction of the same setup.

    PypeIt adds to an existing ``spec1d`` file, rather than replacing it, for
    spectrographs with an integer ``detnum`` (e.g., ``keck_hires_orig``), which
    duplicates every object.

    Parameters
    ----------
    rdxdir : :class:`pathlib.Path`
        Folder with the reduction of one setup.
    """
    for spec1d in sorted((rdxdir / 'Science').glob('spec1d_*')):
        print(f'Removing {spec1d}')
        spec1d.unlink()


def run_pypeit_test(devsuite, spectrograph, setups, threads, csv_file, report_file):
    """
    Run ``pypeit_test reduce``.

    Parameters
    ----------
    devsuite : :class:`pathlib.Path`
        Top-level directory of the development suite.
    spectrograph : :obj:`str`
        PypeIt name of the spectrograph.
    setups : :obj:`list`
        Names of the setups.
    threads : :obj:`int`
        Number of setups to reduce in parallel.
    csv_file, report_file : :class:`pathlib.Path`
        Files for the performance table and the report of ``pypeit_test``.
    """
    # The report is opened in append mode by pypeit_test, so start afresh
    for f in [csv_file, report_file]:
        f.unlink(missing_ok=True)
    command = [
        sys.executable, 'pypeit_test', 'reduce', '-i', spectrograph, '-s', *setups, '-t',
        str(threads), '-c', str(csv_file), '-r', str(report_file)
    ]
    print(' '.join(command), flush=True)
    # A non-zero exit status is the number of failures; these are reported below
    subprocess.run(command, cwd=devsuite, check=False)


def read_pypeit_test(spectrograph, setups, csv_file, report_file):
    """
    Read the outcome and run time of each setup reduced by ``pypeit_test``.

    Parameters
    ----------
    spectrograph : :obj:`str`
        PypeIt name of the spectrograph.
    setups : :obj:`list`
        Names of the setups.
    csv_file, report_file : :class:`pathlib.Path`
        Files written by ``pypeit_test``.

    Returns
    -------
    outcome : :obj:`dict`
        For each setup, a tuple with a flag that every test passed and the
        total run time in seconds (None if unavailable).
    """
    # Strip the color codes from the report
    text = re.sub(r'\x1b\[[0-9;]*m', '', report_file.read_text())
    with open(csv_file) as f:
        rows = list(csv.reader(f))
    outcome = {}
    for setup in setups:
        name = f'{spectrograph}/{setup}'
        results = re.findall(rf'^{re.escape(name)} .*Result: --- (\w+)', text, flags=re.M)
        passed = len(results) > 0 and all(r == 'PASSED' for r in results)
        # The rows with the run times have eight columns
        seconds = [float(r[4]) for r in rows if len(r) == 8 and r[0] == name and r[4] != '']
        outcome[setup] = (passed, None if len(seconds) == 0 else sum(seconds))
    return outcome


def run_extra(pypeit_file):
    """
    Run ``run_pypeit`` in the folder of the PypeIt file.

    Parameters
    ----------
    pypeit_file : :class:`pathlib.Path`
        The PypeIt file.

    Returns
    -------
    passed : :obj:`bool`
        Flag that the script ended without an error.
    seconds : :obj:`float`
        The run time.
    """
    start = time.time()
    with open(pypeit_file.with_suffix('.out'), 'w') as log_file:
        result = subprocess.run(
            ['run_pypeit', pypeit_file.name, '-o'], cwd=pypeit_file.parent, stdout=log_file,
            stderr=subprocess.STDOUT, check=False
        )
    return result.returncode == 0, time.time() - start


def report_setup(rdxdir, pypeit_file, wave_range):
    """
    Collect the orders (or slits) and wavelengths reduced for one setup.

    Only the science frames are considered, not the standards.

    Parameters
    ----------
    rdxdir : :class:`pathlib.Path`
        Folder with the reduction.
    pypeit_file : :class:`pathlib.Path`
        The PypeIt file that was reduced.
    wave_range : :obj:`list`
        Lower and upper wavelength of interest in Angstroms.

    Returns
    -------
    row : :obj:`dict`
        The number of science frames requested and the number with a
        ``spec2d`` and ``spec1d`` file; the reduced orders; the number of
        extracted objects; and the wavelength limits, over all frames.  Limits
        are None if nothing was extracted.
    """
    stems = science_stems(pypeit_file)
    n2d, n1d, nobj, orders, limits = 0, 0, 0, set(), []
    for stem in stems:
        n2d += len(list((rdxdir / 'Science').glob(f'spec2d_{stem}-*.fits'))) > 0
        spec1d = sorted((rdxdir / 'Science').glob(f'spec1d_{stem}-*.fits'))
        n1d += len(spec1d) > 0
        for f in spec1d:
            for sobj in SpecObjs.from_fitsfile(str(f), chk_version=False):
                wave = sobj.BOX_WAVE if sobj.BOX_WAVE is not None else sobj.OPT_WAVE
                if wave is None or not np.any(wave > 1.):
                    continue
                nobj += 1
                good = wave[wave > 1.]
                limits.append((good.min(), good.max()))
                if sobj.ECH_ORDER is not None:
                    orders.add(int(sobj.ECH_ORDER))
    limits = np.array(limits)
    # Spectra that overlap the range of interest
    overlap = 0 if len(limits) == 0 else int(np.sum(
        (limits[:,0] < wave_range[1]) & (limits[:,1] > wave_range[0])))
    # List the orders missing between the first and last, if any
    gaps = [] if len(orders) == 0 else sorted(
        set(range(min(orders), max(orders) + 1)) - orders)
    return {
        'nsci': len(stems), 'nspec2d': n2d, 'nspec1d': n1d, 'nobj': nobj,
        'orders': '-' if len(orders) == 0 else f'{min(orders)}-{max(orders)}',
        'norders': len(orders), 'missing': ','.join(str(o) for o in gaps),
        'wave_min': None if len(limits) == 0 else round(float(limits[:,0].min()), 1),
        'wave_max': None if len(limits) == 0 else round(float(limits[:,1].max()), 1),
        'noverlap': overlap
    }


def main(args):
    """
    Run the reductions and write the report.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    """
    devsuite, outdir = Path(args.devsuite), Path(args.outdir)
    table = Table.read(outdir / 'devsuite_inventory.ecsv')
    science = select_science(table, args.spectrograph, args.min_exptime)
    setups = (
        list(dict.fromkeys(str(s) for s in science['setup'])) if args.setups is None
        else args.setups
    )

    # Files with the outcome of the runs, kept so that --report_only works
    label = f'{args.spectrograph}_extra' if args.extra else args.spectrograph
    csv_file = outdir / f'pypeit_test_{label}.csv'
    report_file = outdir / f'pypeit_test_{label}.txt'
    summary_file = outdir / f'reduction_{label}.ecsv'

    # Output folder and PypeIt file of each setup
    jobs = {}
    for setup in setups:
        template = template_file(devsuite, args.spectrograph, setup)
        if not args.extra:
            jobs[setup] = (devsuite / 'REDUX_OUT' / args.spectrograph / setup, template)
            continue
        # Exposures that the development-suite PypeIt file does not reduce
        unused = science[
            (science['setup'] == setup) & np.logical_not(np.array(science['in_pypeit_file']))
        ]
        if len(unused) == 0:
            continue
        rdxdir = outdir / 'REDUX_EXTRA' / args.spectrograph / setup
        pypeit_file = rdxdir / f'{template.stem}_extra.pypeit'
        if not args.report_only:
            nadded = write_extra_file(
                template, devsuite / 'RAW_DATA' / args.spectrograph / setup, args.spectrograph,
                [str(f) for f in unused['filename']], pypeit_file
            )
            if nadded == 0:
                continue
        elif not pypeit_file.exists():
            # Not reduced, because none of the exposures could be added
            continue
        jobs[setup] = (rdxdir, pypeit_file)

    # Run the reductions
    if not args.report_only:
        for rdxdir, _ in jobs.values():
            clear_spec1d(rdxdir)
    if args.extra:
        if args.report_only:
            old = Table.read(summary_file)
            outcome = {str(r['setup']): (bool(r['passed']), float(r['seconds'])) for r in old}
        else:
            with ThreadPoolExecutor(max_workers=args.threads) as pool:
                results = list(pool.map(run_extra, [job[1] for job in jobs.values()]))
            outcome = dict(zip(jobs.keys(), results))
    else:
        if not args.report_only:
            run_pypeit_test(
                devsuite, args.spectrograph, list(jobs.keys()), args.threads, csv_file,
                report_file
            )
        outcome = read_pypeit_test(
            args.spectrograph, list(jobs.keys()), csv_file, report_file
        )

    # Report
    rows = []
    for setup, (rdxdir, pypeit_file) in jobs.items():
        passed, seconds = outcome[setup]
        rows.append({
            'spectrograph': args.spectrograph, 'setup': setup, 'passed': passed,
            'seconds': None if seconds is None else round(seconds, 1),
            **report_setup(rdxdir, pypeit_file, args.wave_range)
        })
    summary = Table(rows=rows)
    summary.write(summary_file, overwrite=True)
    summary.pprint(max_lines=-1, max_width=-1)
    print(f'Report written to {summary_file}')


if __name__ == '__main__':
    main(get_parser().parse_args())
