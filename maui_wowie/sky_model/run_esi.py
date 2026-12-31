"""
Reduce the Keck/ESI science exposures of the PypeIt development suite and
report on the results.

The ESI setups with science exposures are not supported by ``pypeit_test``, so
this script runs ``pypeit_setup`` and ``run_pypeit`` instead.  The output is in
``REDUX_OUT/keck_esi/<setup>``, as for the supported setups.

The PypeIt file made by ``pypeit_setup`` is edited as follows:

    - The standard stars are removed.  The science exposures are those in the
      inventory; run :mod:`maui_wowie.sky_model.inventory` first.
    - The flats are also used to model the scattered light, which PypeIt
      subtracts from ESI data by default.  ``pypeit_setup`` does not assign the
      ``scattlight`` type for ESI, and without it nothing is subtracted.
    - The bias frames are not used, only the overscan.  This and the previous
      item are also done in the PypeIt files of the development suite.
    - If arcs were taken at the pointings of the science exposures, each
      exposure is calibrated with the arcs of its own target.  The spectrum
      moves by up to 0.5 pixels between pointings because of flexure, and PypeIt
      does not correct ESI data for that.

    - Parameters are added for the setups with unusual arcs; see
      :data:`SETUP_PAR`.

Usage::

    conda run -n pypeit14 python -m maui_wowie.sky_model.run_esi
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess

from astropy.table import Table
import numpy as np

from pypeit.inputfiles import PypeItFile
from pypeit.specobjs import SpecObjs

from maui_wowie.sky_model.inventory import standard_frames
from maui_wowie.sky_model.run_devsuite import clear_spec1d, report_setup, run_extra


# PypeIt parameters of individual setups
SETUP_PAR = {
    # The 10 s arcs have few lines in the blue orders.  The cross-correlation with
    # the archived arc finds the right shift, but is weaker than the default limit
    # of 0.5.
    '50arc_1x1': {
        'calibrations': {'wavelengths': {'cc_thresh': '0.25', 'cc_local_thresh': '0.25'}}
    },
    # The lamps were taken separately (two Xe arcs and one CuAr arc).  Clipping
    # removes the CuAr lines, which are in only one of the three frames.
    '75arc_1x1': {
        'calibrations': {
            'arcframe': {'process': {'clip': 'False'}},
            'tiltframe': {'process': {'clip': 'False'}}
        }
    }
}


def get_parser():
    """
    Construct the command-line argument parser.

    Returns
    -------
    parser : :class:`argparse.ArgumentParser`
        The parser.
    """
    parser = argparse.ArgumentParser(
        description='Reduce the ESI science exposures of the PypeIt development suite.'
    )
    parser.add_argument(
        '-s', '--setups', type=str, nargs='+', default=['1arc_1x1', '50arc_1x1', '75arc_1x1'],
        help='Setups to reduce.'
    )
    parser.add_argument(
        '-t', '--threads', type=int, default=3, help='Number of setups to reduce in parallel.'
    )
    parser.add_argument(
        '--setup_only', default=False, action='store_true',
        help='Write the PypeIt files without reducing anything.'
    )
    parser.add_argument(
        '--report_only', default=False, action='store_true',
        help='Report on existing reductions without running anything.'
    )
    parser.add_argument(
        '--devsuite', type=Path,
        default=Path('/Users/xavier/Projects/PypeIt/PypeIt-development-suite'),
        help='Top-level directory of the PypeIt development suite.'
    )
    parser.add_argument(
        '--outdir', type=Path, default=Path('/Users/xavier/Astronomy/data/MauiWowie/sky_model'),
        help='Directory with the inventory; also used for the reports.'
    )
    parser.add_argument(
        '--min_exptime', type=float, default=250.,
        help='Minimum exposure time (s) of the science exposures.'
    )
    parser.add_argument(
        '--wave_range', type=float, nargs=2, default=[5000., 7500.],
        help='Wavelength range of interest (Angstroms), used in the report.'
    )
    return parser


def write_pypeit_file(rawdir, rdxdir, science):
    """
    Write the PypeIt file of a setup.

    Parameters
    ----------
    rawdir : :class:`pathlib.Path`
        Folder with the raw frames.
    rdxdir : :class:`pathlib.Path`
        Folder for the reduction.
    science : :obj:`list`
        File names of the science exposures.

    Returns
    -------
    pypeit_file : :class:`pathlib.Path`
        The file written.
    """
    rdxdir.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [
            'pypeit_setup', '-s', 'keck_esi', '-r', str(rawdir), '-d', str(rdxdir), '-c', 'all',
            '-o'
        ], cwd=rdxdir, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL
    )
    # ESI has a single configuration, "A"
    draft = PypeItFile.from_file(str(rdxdir / 'keck_esi_A' / 'keck_esi_A.pypeit'), vet=False)
    data = draft.data
    names = [str(name).strip() for name in data['filename']]
    missing = set(science) - set(names)
    if len(missing) > 0:
        raise ValueError(f'pypeit_setup did not find {sorted(missing)}.')

    # Frame types
    types = [str(frametype).split(',') for frametype in data['frametype']]
    keep = []
    for i, (name, frametype) in enumerate(zip(names, types)):
        if name in science:
            types[i] = ['science']
        elif 'science' in frametype or 'standard' in frametype:
            continue
        elif 'pixelflat' in frametype:
            types[i] = ['scattlight'] + frametype
        keep.append(i)

    # Calibration groups: one per science target if each has its own arcs
    targets = [str(target).strip() for target in data['target']]
    arc_targets = set(targets[i] for i in keep if 'arc' in types[i])
    science_targets = sorted(set(targets[i] for i in keep if types[i] == ['science']))
    if set(science_targets) <= arc_targets:
        calib = [
            str(science_targets.index(target)) if target in science_targets else 'all'
            for target in targets
        ]
    else:
        calib = ['0' if frametype == ['science'] else 'all' for frametype in types]
    data['frametype'] = [','.join(frametype) for frametype in types]
    data['calib'] = calib

    config = {
        'rdx': {'spectrograph': 'keck_esi'}, 'baseprocess': {'use_biasimage': 'False'},
        **SETUP_PAR.get(rdxdir.name, {})
    }
    pypeit_file = rdxdir / f'keck_esi_{rdxdir.name}.pypeit'
    PypeItFile(
        config=config, file_paths=[str(rawdir)], data_table=data[keep], setup=draft.setup,
        vet=False
    ).write(str(pypeit_file))
    return pypeit_file


def report_orders(setup, rdxdir):
    """
    Collect the wavelength range of every order reduced for one setup.

    Parameters
    ----------
    setup : :obj:`str`
        Name of the setup.
    rdxdir : :class:`pathlib.Path`
        Folder with the reduction.

    Returns
    -------
    rows : :obj:`list` of :obj:`dict`
        One entry per object and order of every exposure.
    """
    rows = []
    for path in sorted((rdxdir / 'Science').glob('spec1d_*.fits')):
        for sobj in SpecObjs.from_fitsfile(str(path), chk_version=False):
            wave = sobj.BOX_WAVE if sobj.BOX_WAVE is not None else sobj.OPT_WAVE
            if wave is None or not np.any(wave > 1.):
                continue
            good = wave[wave > 1.]
            rows.append({
                'setup': setup, 'exposure': path.stem.split('_')[1].split('-')[0],
                'order': int(sobj.ECH_ORDER), 'object': int(sobj.ECH_OBJID),
                'wave_min': round(float(good.min()), 1), 'wave_max': round(float(good.max()), 1)
            })
    return rows


def main(args):
    """
    Run the reductions and write the report.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments; see :func:`get_parser`.
    """
    table = Table.read(args.outdir / 'devsuite_inventory.ecsv')
    keep = (
        (np.array(table['spectrograph']) == 'keck_esi')
        & (np.array(table['exptime']) >= args.min_exptime)
        & np.logical_not(standard_frames(table)) & np.logical_not(np.array(table['duplicate']))
    )
    table = table[keep]

    jobs = {}
    for setup in args.setups:
        science = [str(name) for name in table['filename'][table['setup'] == setup]]
        if len(science) == 0:
            raise ValueError(f'No science exposures for {setup} in the inventory.')
        rdxdir = args.devsuite / 'REDUX_OUT' / 'keck_esi' / setup
        pypeit_file = rdxdir / f'keck_esi_{setup}.pypeit'
        if not args.report_only:
            pypeit_file = write_pypeit_file(
                args.devsuite / 'RAW_DATA' / 'keck_esi' / setup, rdxdir, science
            )
        jobs[setup] = (rdxdir, pypeit_file)
    if args.setup_only:
        return

    # Run the reductions
    summary_file = args.outdir / 'reduction_keck_esi.ecsv'
    outcome = {}
    if summary_file.exists():
        old = Table.read(summary_file)
        outcome = {str(r['setup']): (bool(r['passed']), float(r['seconds'])) for r in old}
    if not args.report_only:
        for rdxdir, _ in jobs.values():
            clear_spec1d(rdxdir)
            # PypeIt would reuse the calibrations, even if the parameters changed
            shutil.rmtree(rdxdir / 'Calibrations', ignore_errors=True)
        with ThreadPoolExecutor(max_workers=args.threads) as pool:
            results = list(pool.map(run_extra, [job[1] for job in jobs.values()]))
        outcome.update(zip(jobs.keys(), results))

    # Report on all setups reduced so far, not only on those of this run
    rows, order_rows = [], []
    for setup, (passed, seconds) in outcome.items():
        rdxdir = args.devsuite / 'REDUX_OUT' / 'keck_esi' / setup
        pypeit_file = rdxdir / f'keck_esi_{setup}.pypeit'
        rows.append({
            'spectrograph': 'keck_esi', 'setup': setup, 'passed': passed,
            'seconds': round(seconds, 1), **report_setup(rdxdir, pypeit_file, args.wave_range)
        })
        order_rows += report_orders(setup, rdxdir)
    summary = Table(rows=rows)
    summary.write(summary_file, overwrite=True)
    summary.pprint(max_lines=-1, max_width=-1)
    if len(order_rows) > 0:
        Table(rows=order_rows).write(
            args.outdir / 'reduction_keck_esi_orders.ecsv', overwrite=True
        )
    print(f'Report written to {summary_file}')


if __name__ == '__main__':
    main(get_parser().parse_args())
