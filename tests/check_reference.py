"""Check that the code still gives the reference outputs.

Runs ARC, DOS, COST and 6S on a copy of the synthetic scene in
``tests/data`` and compares the outputs with ``tests/data/expected``:

* images: same size, georeferencing, data type and pixel values;
* log: same lines, ignoring the timestamp.

Notes
-----
Earth Engine is replaced by ``tests/data/atmosphere.json``, as in
``make_synthetic_sample.py``, so no account or network is needed.

The exit code is 0 when everything matches, 1 otherwise.

Examples
--------
Check the code in ``python/``::

    python tests/check_reference.py

Check code located elsewhere::

    python tests/check_reference.py --code other/

Keep the outputs::

    python tests/check_reference.py --keep out/
"""

import argparse
import json
import sys
import tempfile
from pathlib import Path

import numpy as np
from osgeo import gdal

from make_synthetic_sample import (CODE_DIR, LOG_NAME, corrected_images,
                                   run_code)

gdal.UseExceptions()

TESTS_DIR = Path(__file__).resolve().parent
DATA_DIR = TESTS_DIR / 'data'
EXPECTED_DIR = DATA_DIR / 'expected'
TIMESTAMP = len('2020-01-01 00:00:00 - ')


def run(code_dir, work_dir):
    """Run the code on a copy of the scene in `work_dir`.

    Parameters
    ----------
    code_dir : pathlib.Path
        Folder with the code to run.
    work_dir : pathlib.Path
        Folder where the scene is copied and the outputs are written.

    Returns
    -------
    pathlib.Path
        Folder with the outputs.
    """
    atmosphere = json.loads((DATA_DIR / 'atmosphere.json').read_text())
    scene = next(DATA_DIR.glob('DE2_PM4_*'))
    return run_code(scene, work_dir, code_dir, atmosphere)


def compare_image(expected, actual):
    """Compare two images.

    Parameters
    ----------
    expected : pathlib.Path
        Reference image.
    actual : pathlib.Path
        Image to check.

    Returns
    -------
    list of str
        The differences; empty if the images match.
    """
    with gdal.Open(str(expected)) as a, gdal.Open(str(actual)) as b:
        problems = []
        if a.GetGeoTransform() != b.GetGeoTransform():
            problems.append('different geotransform')
        if a.GetProjection() != b.GetProjection():
            problems.append('different projection')
        pixels_a, pixels_b = a.ReadAsArray(), b.ReadAsArray()
    if pixels_a.dtype != pixels_b.dtype:
        problems.append(f'type {pixels_a.dtype} != {pixels_b.dtype}')
    if pixels_a.shape != pixels_b.shape:
        problems.append(f'shape {pixels_a.shape} != {pixels_b.shape}')
    else:
        diff = np.abs(pixels_a.astype(float) - pixels_b.astype(float))
        if diff.max() > 0:
            problems.append(f'max pixel difference {diff.max()} '
                            f'in {np.count_nonzero(diff)} pixels')
    return problems


def compare_log(expected, actual):
    """Compare two logs, ignoring the timestamps.

    Parameters
    ----------
    expected : pathlib.Path
        Reference log.
    actual : pathlib.Path
        Log to check.

    Returns
    -------
    list of str
        The differences; empty if the logs match.
    """
    lines_a = [line[TIMESTAMP:] for line in expected.read_text().splitlines()]
    lines_b = [line[TIMESTAMP:] for line in actual.read_text().splitlines()]
    problems = [f'line {number}: {a!r} != {b!r}'
                for number, (a, b) in enumerate(zip(lines_a, lines_b), 1)
                if a != b]
    if len(lines_a) != len(lines_b):
        problems.append(f'{len(lines_a)} lines != {len(lines_b)}')
    return problems


def compare(output_dir):
    """Compare `output_dir` with the reference and print the result.

    Parameters
    ----------
    output_dir : pathlib.Path
        Folder with the outputs and the log of a run.

    Returns
    -------
    bool
        True if everything matches.
    """
    expected = corrected_images(EXPECTED_DIR) + [EXPECTED_DIR / LOG_NAME]
    produced = {path.name for path in corrected_images(output_dir)}
    unexpected = produced - {path.name for path in expected}
    all_ok = not unexpected
    for name in sorted(unexpected):
        print(f'EXTRA    {name}')

    for reference in expected:
        actual = output_dir / reference.name
        if not actual.exists():
            problems = ['missing']
        elif reference.suffix == '.tif':
            problems = compare_image(reference, actual)
        else:
            problems = compare_log(reference, actual)
        all_ok &= not problems
        print(f"{'DIFF' if problems else 'OK':8} {reference.name}")
        for problem in problems:
            print(f'           {problem}')

    print('ALL MATCH' if all_ok else 'MISMATCH')
    return all_ok


def parse_args():
    """Read the command-line arguments.

    Returns
    -------
    argparse.Namespace
        The parsed arguments.
    """
    parser = argparse.ArgumentParser(
        description='Compare the code outputs with tests/data/expected.')
    parser.add_argument(
        '--code', type=Path, default=CODE_DIR,
        help='folder with the code to check (default: python)')
    parser.add_argument(
        '--keep', type=Path,
        help='empty or new folder where the outputs are kept')
    return parser.parse_args()


def main():
    """Run the code and compare its outputs.

    Raises
    ------
    SystemExit
        With code 0 if everything matches, 1 on any difference.
    """
    args = parse_args()
    code_dir = args.code.resolve()
    if args.keep:
        args.keep.mkdir(parents=True, exist_ok=True)
        ok = compare(run(code_dir, args.keep.resolve()))
    else:
        with tempfile.TemporaryDirectory() as temp:
            ok = compare(run(code_dir, Path(temp)))
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
