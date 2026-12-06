"""Unzip the GEOSAT images downloaded for the first time.

Each ``NAME.zip`` file is extracted to a ``NAME`` folder next to it.
A zip file whose folder already exists is skipped.

Notes
-----
The exit code is 0 when every image was unzipped or skipped, 1 otherwise.

Each zip file is first extracted to a temporary folder next to it, which
is renamed to ``NAME`` only once the extraction succeeds. A failed
extraction therefore never leaves a partial ``NAME`` folder that a later
run would skip.

Examples
--------
Unzip a single image::

    python unzip.py --zip DE2_PM4_L1C_....zip

Unzip every image held in a folder, then delete the zip files::

    python unzip.py --folder PATH --remove-zip
"""

import argparse
import shutil
import sys
import tempfile
import zipfile
from pathlib import Path


def zip_files(parser, args):
    """Return the absolute path of each zip file to unzip.

    Parameters
    ----------
    parser : argparse.ArgumentParser
        Parser, used to report an unreadable `--folder`.
    args : argparse.Namespace
        Parsed arguments.

    Returns
    -------
    list of pathlib.Path
        Absolute path of each zip file.
    """
    if args.zip is not None:
        return [Path(args.zip).resolve()]

    main_folder = Path(args.folder).resolve()
    try:
        paths = sorted(main_folder.iterdir())
    except OSError as error:
        parser.error(f'--folder: cannot list {main_folder}: {error}')
    # Only zip files: folders and other files are not compressed images
    return [path for path in paths
            if path.is_file() and path.suffix.lower() == '.zip']


def unzip(zip_path, remove_zip=False):
    """Extract a zip file to a folder of the same name next to it.

    Parameters
    ----------
    zip_path : pathlib.Path
        Path of the zip file.
    remove_zip : bool, optional
        Delete the zip file once it has been extracted. A skipped zip
        file is never deleted.

    Returns
    -------
    bool
        True if the file was extracted, False if its folder already
        existed and it was skipped.
    """
    # NAME.zip is extracted to NAME (only the last suffix is removed)
    unzip_folder = zip_path.with_suffix('')
    if unzip_folder.exists():
        return False

    # Extract next to the zip file, so that the rename stays on one disk
    temp_folder = Path(tempfile.mkdtemp(
        prefix=f'.{unzip_folder.name}.', suffix='.partial',
        dir=zip_path.parent))
    try:
        with zipfile.ZipFile(zip_path) as zip_ref:
            zip_ref.extractall(temp_folder)
        temp_folder.rename(unzip_folder)
    except BaseException:
        # Also on Ctrl+C: leave no partial folder behind
        shutil.rmtree(temp_folder, ignore_errors=True)
        raise

    if remove_zip:
        zip_path.unlink()
    return True


def parse_args(argv=None):
    """Read the command-line arguments.

    Parameters
    ----------
    argv : list of str, optional
        Arguments to parse. None reads `sys.argv`.

    Returns
    -------
    parser : argparse.ArgumentParser
        The argument parser.
    args : argparse.Namespace
        The parsed arguments.
    """
    parser = argparse.ArgumentParser(
        description='Unzip the GEOSAT images downloaded for the first time.')
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument(
        '--zip', help='one zip file, such as DE2_PM4_L1C_....zip')
    source.add_argument(
        '--folder', help='folder that holds several zip files')
    parser.add_argument(
        '--remove-zip', action='store_true',
        help='delete each zip file once it has been extracted')
    return parser, parser.parse_args(argv)


def main(argv=None):
    """Read the command-line arguments and unzip each zip file.

    Parameters
    ----------
    argv : list of str, optional
        Arguments to parse. None reads `sys.argv`.

    Returns
    -------
    int
        Exit code: 0 if every image was unzipped or skipped, 1 otherwise.
    """
    parser, args = parse_args(argv)

    all_ok = True
    for zip_path in zip_files(parser, args):
        try:
            if unzip(zip_path, args.remove_zip):
                print(f'Unzipped {zip_path.name}')
            else:
                print(f'Skipped {zip_path.name}: '
                      f'{zip_path.with_suffix("").name} already exists')
        except Exception as error:
            # Report the real cause, then go on with the next zip file
            all_ok = False
            print(f'{zip_path.name}: {type(error).__name__}: {error}')
    return 0 if all_ok else 1


if __name__ == '__main__':
    sys.exit(main())
