# Copyright Michka Popoff (2011-2014) michkapopoff@gmail.com
# Copyright Antoine Dujardin (2016-2017) toine.dujardin@gmail.com
# Copyright Sébastien Janel (2024- ) sebastien.janel@cnrs.fr
#
# This software is a computer program whose purpose is to analyze force curves
# recorded with an atomic force microscope.
#
# This software is governed by the CeCILL license under French law and
# abiding by the rules of distribution of free software. You can use, modify
# and/ or redistribute the software under the terms of the CeCILL license as
# circulated by CEA, CNRS and INRIA at the following URL
# "http://www.cecill.info".
#
# As a counterpart to the access to the source code and rights to copy,
# modify and redistribute granted by the license, users are provided only
# with a limited warranty and the software's author, the holder of the
# economic rights, and the successive licensors have only limited liability.
#
# In this respect, the user's attention is drawn to the risks associated
# with loading, using, modifying and/or developing or reproducing the
# software by the user in light of its specific status of free software,
# that may mean that it is complicated to manipulate, and that also
# therefore means that it is reserved for developers and experienced
# professionals having in-depth computer knowledge. Users are therefore
# encouraged to load and test the software's suitability as regards their
# requirements in conditions enabling the security of their systems and/or
# data to be ensured and, more generally, to use and operate it in the
# same conditions as regards security.
#
# The fact that you are presently reading this means that you have had
# knowledge of the CeCILL license and that you accept its terms.

import multiprocessing
import sys
import os
import logging

# Child processes of the application built with PyInstaller (computations,
# resource tracker of multiprocessing) re-run this script: they must be
# handled before importing pyAF, whose import starts multiprocessing
# objects (else each child starts a new one, in a loop)
multiprocessing.freeze_support()

# Qt binding used through QtPy: "pyqt5", "pyqt6" or "pyside6".
# Can be overridden with the QT_API environment variable.
os.environ.setdefault("QT_API", "pyside6")

# Linux: VTK draws the 3D view in an X11 window: nothing is displayed under
# Wayland. X11 through XWayland when available (DISPLAY is set).
if sys.platform.startswith("linux") and os.environ.get("DISPLAY"):
    os.environ.setdefault("QT_QPA_PLATFORM", "xcb")

def matplotlib_cache(bundle):
    """Settings folder of matplotlib (font cache) for the application
    built with PyInstaller: kept between the launches. PyInstaller gives it a
    new temporary folder at each launch, the cache of the fonts was built
    again each time (several seconds). One folder per location of the
    application (the fonts of matplotlib are in it)."""
    import hashlib
    if sys.platform == "darwin":
        root = os.path.expanduser("~/Library/Caches")
    elif sys.platform == "win32":
        root = os.environ.get("LOCALAPPDATA") or \
            os.path.expanduser("~\\AppData\\Local")
    else:
        root = os.environ.get("XDG_CACHE_HOME") or \
            os.path.expanduser("~/.cache")
    key = hashlib.sha1(bundle.encode("utf-8", "replace")).hexdigest()[:12]
    folder = os.path.join(root, "pyAF", "matplotlib-" + key)
    try:
        os.makedirs(folder, exist_ok=True)
    except OSError:
        # Not writable: the temporary folder of PyInstaller
        return
    if os.access(folder, os.W_OK):
        os.environ["MPLCONFIGDIR"] = folder


if getattr(sys, 'frozen', False):
    # Running in a bundle
    base_path = sys._MEIPASS
    matplotlib_cache(base_path)
else:
    # Running in normal Python
    base_path = os.path.abspath(os.path.dirname(__file__))

# We need to add the parent folder of the inner "pyAF" package.
parent_path = os.path.abspath(os.path.join(base_path, '..'))
if parent_path not in sys.path:
    sys.path.insert(0, parent_path)

# Now import using the absolute package path:
from pyAF.src.pyaf import main as pyaf_main

if __name__ == "__main__":
    logging.basicConfig(level=logging.WARNING)
    logger = logging.getLogger(__name__)

    logger.debug("Starting main.py")

    logger.debug("Calling pyaf_main")
    pyaf_main()
    logger.debug("Finished pyaf_main")
