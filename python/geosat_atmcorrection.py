"""Apply an atmospheric correction to GEOSAT image folders.

Command-line interface that corrects every image found in the given
folder(s) using the selected atmospheric correction method.

Notes
-----
The exit code is 0 when every image was corrected or skipped, 1 otherwise.

Examples
--------
Correct a single folder::

    python geosat_atmcorrection.py --folder PATH --atm-key ARC

Correct several folders using 6S and a Google Earth Engine cloud ID::

    python geosat_atmcorrection.py --folders PATH --atm-key 6S --geecloud-id ID
"""

import argparse
import os
import sys

import geosat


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
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument(
        '--folder', help='one image folder, such as DE2_PM4_L1C_...')
    source.add_argument(
        '--folders', help='folder that holds several image folders')
    parser.add_argument(
        '--atm-key', required=True, type=str.upper,
        choices=list(geosat.CORRECTIONS),
        help='correction. Every one reads the original (DN) image.')
    parser.add_argument(
        '--geecloud-id',
        help='Google Earth Engine cloud project id (needed by 6S)')
    return parser, parser.parse_args(argv)


def image_folders(parser, args):
    """Return the absolute path of each image folder to correct.

    Parameters
    ----------
    parser : argparse.ArgumentParser
        Parser, used to report an unreadable `--folders`.
    args : argparse.Namespace
        Parsed arguments.

    Returns
    -------
    list of str
        Absolute path of each image folder.
    """
    if args.folder is not None:
        return [os.path.abspath(args.folder)]

    main_folder = os.path.abspath(args.folders)
    try:
        names = sorted(os.listdir(main_folder))
    except OSError as error:
        parser.error(f'--folders: cannot list {main_folder}: {error}')
    # Only folders: files such as a log are not image folders
    paths = [os.path.join(main_folder, name) for name in names]
    return [path for path in paths if os.path.isdir(path)]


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
            print(f'Compute image folder {os.path.basename(folder)}')
            all_ok &= img.atm_corr(args.atm_key, gee_id=args.geecloud_id)
        except Exception as error:
            # Report the real cause, then go on with the next folder
            all_ok = False
            print(f'{os.path.basename(folder)}: '
                  f'{type(error).__name__}: {error}')
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
