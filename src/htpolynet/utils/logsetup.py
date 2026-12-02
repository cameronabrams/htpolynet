"""Shared logging configuration for HTPolyNet subcommands.

Author: Cameron F. Abrams <cfa22@drexel.edu>
"""
import logging
import logging.handlers
import os
import shutil

from ..utils.banner import banner

_logger = logging.getLogger(__name__)


_FILE_FORMAT = '%(asctime)s %(name)s.%(funcName)s %(levelname)s> %(message)s'


def _rotate(path):
    """Renames an existing file to ``#n#<name>`` in its own directory, as GROMACS backs up.

    Args:
        path (str): the file; nothing happens if it does not exist
    """
    if not os.path.exists(path):
        return
    d, b = os.path.split(path)
    n = 1
    while os.path.exists(os.path.join(d, f'#{n}#{b}')):
        n += 1
    shutil.copyfile(path, os.path.join(d, f'#{n}#{b}'))


def setup_logging(loglevel, diag=None, no_banner=False, hold_for_project=False):
    """Configures the root logger with optional file and console handlers.

    Args:
        loglevel (str): log level name for the diagnostic file (e.g. 'debug', 'info')
        diag (str): path to the diagnostic log file; if None, file logging is skipped
        no_banner (bool): if True, suppresses the HTPolyNet startup banner
        hold_for_project (bool): also hold every record in memory until
            :func:`attach_project_log` names the project's own copy of the log, defaults to False
    """
    loglevel_numeric = getattr(logging, loglevel.upper())
    if diag:
        # File-only basicConfig; then add a console handler so INFO-level
        # messages also reach the terminal.
        _rotate(diag)
        logging.basicConfig(
            filename=diag, filemode='w',
            format=_FILE_FORMAT,
            level=loglevel_numeric,
        )
        console = logging.StreamHandler()
        console.setLevel(logging.INFO)
        console.setFormatter(logging.Formatter('%(levelname)s> %(message)s'))
        logging.getLogger('').addHandler(console)
    else:
        # Console-only — basicConfig already installs a StreamHandler on
        # the root logger by default.  Adding another would emit every
        # record twice (this was the bug behind double-printed INFO lines
        # under `htpolynet plots`, `analyze`, `postsim`).
        logging.basicConfig(
            format='%(levelname)s> %(message)s',
            level=loglevel_numeric,
        )
    if hold_for_project:
        # records before the project directory exists wait here; capacity is
        # far above what a run logs before pfs_setup, and flushLevel above
        # CRITICAL means nothing but attach_project_log flushes it
        held = logging.handlers.MemoryHandler(capacity=10**6, flushLevel=logging.CRITICAL + 1)
        held.setLevel(loglevel_numeric)
        held.set_name(_HELD)
        logging.getLogger('').addHandler(held)
    if not no_banner:
        banner(_logger.info)


_HELD = 'htpolynet-held-for-project'


def attach_project_log(path):
    """Starts the project's own copy of the diagnostic log.

    Writes every record held since :func:`setup_logging` (``hold_for_project=True``)
    to ``path``, then keeps writing there.  An existing file at ``path`` (a
    restart) is first backed up as ``#n#<name>``.

    Args:
        path (str): the project's log file

    Returns:
        logging.FileHandler: the new handler, or None if nothing was held
    """
    root = logging.getLogger('')
    held = next((h for h in root.handlers if h.get_name() == _HELD), None)
    if held is None:
        return None
    _rotate(path)
    fh = logging.FileHandler(path, mode='w')
    fh.setLevel(held.level)
    fh.setFormatter(logging.Formatter(_FILE_FORMAT))
    held.setTarget(fh)
    held.flush()
    root.removeHandler(held)
    held.close()
    root.addHandler(fh)
    return fh


def keep_copy(src, destdir):
    """Copies a file into a directory, backing up a different file already there.

    An identical copy is left alone, so a restart with an unchanged config adds
    nothing; a changed one keeps the earlier copy as ``#n#<name>``.

    Args:
        src (str): the file to copy
        destdir (str): the directory to copy it into

    Returns:
        str: the copy's path, or None if src does not exist
    """
    if not os.path.isfile(src):
        return None
    dest = os.path.join(destdir, os.path.basename(src))
    if os.path.exists(dest):
        if os.path.samefile(src, dest):
            return dest
        with open(src, 'rb') as a, open(dest, 'rb') as b:
            if a.read() == b.read():
                return dest
        _rotate(dest)
    shutil.copyfile(src, dest)
    _logger.info(f'Copied {src} to {dest}')
    return dest
