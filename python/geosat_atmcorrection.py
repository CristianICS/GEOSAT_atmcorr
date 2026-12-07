"""Apply an atmospheric correction to GEOSAT image folders.

Command-line interface that corrects the image folder given, or every
image folder inside the folder given, using the selected atmospheric
correction method.

Notes
-----
An image folder is a folder whose name holds ``_PM4_``, such as
``DE2_PM4_L1C_...``. When the path given is not one, its image folders
are corrected; other files and folders inside it are ignored.

The exit code is 0 when every image was corrected or skipped, 1 otherwise.

Examples
--------
Correct a single image folder::

    python geosat_atmcorrection.py PATH/DE2_PM4_L1C_... --atm-key ARC

Correct every image folder inside a folder with 6S, using the ID of a
Google Cloud project linked to Earth Engine::

    python geosat_atmcorrection.py PATH --atm-key 6S --geecloud-id ID
"""

import argparse
import sys
from pathlib import Path

import geosat

# Name pattern of a GEOSAT image folder
IMAGE_PATTERN = '*_PM4_*'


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
        description='Apply an atmospheric correction to GEOSAT images.')
    parser.add_argument(
        'path', type=Path,
        help='one image folder (DE2_PM4_L1C_...) or a folder that holds '
             'several image folders')
    parser.add_argument(
        '--atm-key', required=True, type=str.upper,
        choices=list(geosat.CORRECTIONS),
        help='atmospheric correction method')
    parser.add_argument(
        '--geecloud-id',
        help='Google Cloud project ID linked to Earth Engine (needed by 6S)')
    return parser, parser.parse_args(argv)


def is_image_folder(path):
    """Tell whether a path is a GEOSAT image folder.

    Parameters
    ----------
    path : pathlib.Path
        Path to test.

    Returns
    -------
    bool
        True if `path` is a folder whose name matches `IMAGE_PATTERN`.
    """
    return path.is_dir() and path.match(IMAGE_PATTERN)


def image_folders(parser, args):
    """Return the absolute path of each image folder to correct.

    Parameters
    ----------
    parser : argparse.ArgumentParser
        Parser, used to report a path without image folders.
    args : argparse.Namespace
        Parsed arguments.

    Returns
    -------
    list of pathlib.Path
        Absolute path of each image folder.
    """
    path = args.path.absolute()
    if is_image_folder(path):
        return [path]

    try:
        folders = [p for p in sorted(path.iterdir()) if is_image_folder(p)]
    except OSError as error:
        parser.error(f'cannot list {path}: {error}')
    if not folders:
        parser.error(f'{path} is not an image folder and holds none '
                     f'(names like {IMAGE_PATTERN})')
    return folders


def main(argv=None):
    """Read the command-line arguments and correct each image folder.

    Parameters
    ----------
    argv : list of str, optional
        Arguments to parse. None reads `sys.argv`.

    Returns
    -------
    int
        Exit code: 0 if every image was corrected or skipped, 1 otherwise.
    """
    parser, args = parse_args(argv)

    all_ok = True
    for folder in image_folders(parser, args):
        try:
            img = geosat.Geosat(folder)
            print(f'Correcting {folder.name}')
            all_ok &= img.atm_corr(args.atm_key, gee_id=args.geecloud_id)
        except Exception as error:
            # Report the real cause, then go on with the next folder
            all_ok = False
            print(f'{folder.name}: {type(error).__name__}: {error}')
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
