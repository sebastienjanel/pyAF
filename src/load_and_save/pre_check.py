# Copyright Michka Popoff (2011-2014) michkapopoff@gmail.com
# Copyright Antoine Dujardin (2016-2017) toine.dujardin@gmail.com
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

"""Module to get the type of file to load."""

import os
import logging
import pickle
import re
import warnings
import zipfile

import tables
from dateutil.parser import parse

from .. import consts
from ..tools import pickle_tools
from ..tools import project_codec
from .. import widgets_list
from .file_loader.nanoscope import extract_text, extract_num
from .file_loader.jpk import extract_int, has_force_curves, \
    extract_jpk_date
from .file_loader.jpk_smart import check_smart_mapping
from .file_loader.nanosurf import check_nanosurf, nanosurf_date
from ..widgets.progressbar import Progressbar


class CheckFiles:
    """Class to check the files before loading.

    This class allows to pre-check files before loading.
    The check_single_file method allows to see if a file is a valid.
    It tries to detect if the file is corrupted, incomplete or has any
    other problem which would make pyAF crash. It is of course impossible
    to predict when a file will make pyAF crash, but the most common cases
    are taken into account here.

    (Thanks to the CMIP/BICEL teams in in Lille, which provided most of
    those files during the development of pyAF).

    The self.infos variable is filled with all the needed informations about
    the loaded files and can be accessed from outside the class.
    """

    def __init__(self, files):
        self.logger = logging.getLogger()
        self.logger.debug("Pre-checking files")

        self.infos = []

        # Set first label for the progressbar
        # Get path as string, unicode is there for paths with
        # non ASCII characters
        path = str(files[0])

        Progressbar("Checking files", os.path.basename(path))

        # Check each file
        for i in range(len(files)):
            path = str(files[i])
            self.logger.debug("Checking %s", path)

            widgets_list.widget_progressbar.set_label(os.path.basename(path))

            # Check the file
            result = check_single_file(path)
            self.infos.append(result)
            self.logger.debug("File info : %s", result)

        widgets_list.widget_progressbar.close()


def check_single_file(path):
    """Get the information and type of a single file."""
    filename = os.path.basename(path)

    result = {"enabled": False,
              "checked": False,
              "filename": filename,
              "file_type": "",
              "error": "",
              "version": None,
              "path": path,
              "nbrcurves": 0,
              "date": ""}

    # Check if the file can be opened
    try:
        with open(path, "rb"):
            pass
    except IOError as err:
        if err.errno == 13:
            result["error"] = "Permission denied"
        else:
            result["error"] = "IOError"
        return result

    file_type = get_file_type(path)
    result["file_type"] = file_type
    nbrcurves = 0

    if file_type == "":
        result["error"] = "Not a valid AFM file"
        return result

    else:
        # If it's a Nanoscope file, check for version and number of points
        if file_type == "Nanoscope (Force Volume)" \
                or file_type == "Nanoscope (Single File)" \
                or file_type == "Nanoscope (Peak Force)":
            nanofile = open(path, mode="r", encoding="latin_1")
            for line in nanofile:
                if line.find("\\Version:") + 1:
                    version = extract_num(line, -1)

                if line.find("\\force/line") + 1:
                    nbr_points_per_line = extract_num(line)
                    break

            nanofile.close()

            if file_type == "Nanoscope (Single File)":
                nbr_points_per_line = 1

            # 128x128 (and more) files have often a wrong version number.
            # This is not a bug, it's only due to bad Veeco/Bruker code
            if version == 5120000 and nbr_points_per_line >= 128:
                result["error"] = "Nanoscope version error"

                if consts.AUTOLOAD:
                    # Disable the error in case of debugging, we want the
                    # file to load anyway.
                    result["error"] = ""

            # The nanoscope files can only be squares
            nbrcurves = nbr_points_per_line * nbr_points_per_line

        if file_type == "JPK (Force Map)" or file_type == "JPK (QI)":
            # Check if the file is a valid zip file
            # It can happen that files get corrupted during transfers
            # between computers or with USB Keys ... often there are some
            # bytes missing in the file.
            try:
                jpkfile = zipfile.ZipFile(path, "r")
            except zipfile.BadZipfile:
                result["error"] = "Corrupted file"

            # Check if there are no curves missing as it is possible to
            # save incomplete files in the JPK software
            if not result["error"]:
                if file_type == "JPK (Force Map)":
                    prefix = "force-scan-map"
                elif file_type == "JPK (QI)":
                    prefix = "quantitative-imaging-map"

                # Get the wanted number of pixels and the real number of pixels
                for line in jpkfile.read("header.properties").splitlines():
                    line = line.decode()
                    theline = prefix + ".position-pattern.grid.ilength"
                    if line.find(theline) != -1:
                        nbr_pixels_x = extract_int(line)
                    theline = prefix + ".position-pattern.grid.jlength"
                    if line.find(theline) != -1:
                        nbr_pixels_y = extract_int(line)
                    theline = prefix + ".indexes.max"
                    if line.find(theline) != -1:
                        real_nbr_pixels = extract_int(line)

                nbrcurves = nbr_pixels_x * nbr_pixels_y

                if real_nbr_pixels != nbrcurves - 1:
                    result["error"] = "Incomplete file"
                    result["enabled"] = True
                    result["checked"] = True

                # No curve at all (damaged file, or no deflection saved)
                if not has_force_curves(jpkfile):
                    result["error"] = "No force curves in the file"
                    result["enabled"] = False
                    result["checked"] = False

                jpkfile.close()

        if file_type == "JPK (Smart Mapping)":
            # Pixels outside of the region of the map have no curve: not an
            # incomplete file
            result["error"], nbrcurves = check_smart_mapping(path)

        if file_type == "Nanosurf (Force Map)":
            result["error"], nbrcurves = check_nanosurf(path)

        if file_type == "pyAF":
            # Projects of format 6 (HDF5, see project_codec), or of format 5
            # (the first line gives the format). A file that can not be read
            # could be corrupted (happens sometimes while using USB sticks to
            # transfer files, or due to bad transfers through networks).
            result["error"], nbrcurves = check_any_project(path)

        if result["error"] == "":
            # If no error is found, enable the loading of this file and
            # check the checkbox in the GUI.
            result["enabled"] = True
            result["checked"] = True

        result["nbrcurves"] = nbrcurves
        result["date"] = file_date(path, file_type)
        return result


def file_date(path, file_type):
    """Date of the acquisition of a file ("YYYY-MM-DD HH:MM:SS", as in the
    file list after the loading), "" if it is not known (projects, files
    that can not be read)."""
    try:
        if file_type in ("JPK (Force Map)", "JPK (QI)"):
            prefix = "force-scan-map" if file_type == "JPK (Force Map)" \
                else "quantitative-imaging-map"
            with zipfile.ZipFile(path, "r") as jpkfile:
                for line in jpkfile.read("header.properties").splitlines():
                    line = line.decode()
                    if line.find(prefix + ".start-time") != -1:
                        return extract_jpk_date(line)
        elif file_type == "JPK (Single File)":
            # In the first segment for the single curves
            with zipfile.ZipFile(path, "r") as jpkfile:
                header = jpkfile.read("segments/0/segment-header.properties")
                for line in header.splitlines():
                    line = line.decode()
                    if line.find("force-segment-header.time-stamp") != -1:
                        return extract_jpk_date(line)
        elif file_type == "JPK (Smart Mapping)":
            with warnings.catch_warnings():
                warnings.simplefilter("ignore",
                                      tables.exceptions.DataTypeWarning)
                with tables.open_file(path, "r") as h5file:
                    attrs = h5file.get_node("/Measurement_000/Map")._v_attrs
                    start = attrs["multi-scan-series.map.header.start-time"]
                    if isinstance(start, bytes):
                        start = start.decode()
                    date = parse(str(start), ignoretz=True)
                    return str(date).split(".")[0]
        elif file_type == "Nanosurf (Force Map)":
            return nanosurf_date(path)
        elif file_type.startswith("Nanoscope"):
            with open(path, mode="r", encoding="latin_1") as nanofile:
                for line in nanofile:
                    if line.find("\\Date:") + 1:
                        return str(parse(line[7:].strip()))
                    if line.find("\\*File list end") + 1:
                        break
    except (OSError, KeyError, ValueError, zipfile.BadZipFile,
            tables.exceptions.HDF5ExtError, tables.NoSuchNodeError):
        pass
    return ""


def natural_key(text):
    """Key of the natural order of names (map2 before map10)."""
    return [int(part) if part.isdigit() else part.lower()
            for part in re.split(r"(\d+)", text)]


def sort_infos(infos, by="name", descending=False):
    """Files sorted by name (natural order) or by date (the files without
    date at the end)."""
    if by == "date":
        dated = [info for info in infos if info["date"]]
        undated = [info for info in infos if not info["date"]]
        dated.sort(key=lambda info: (info["date"],
                                     natural_key(info["filename"])),
                   reverse=descending)
        undated.sort(key=lambda info: natural_key(info["filename"]))
        return dated + undated
    return sorted(infos, key=lambda info: natural_key(info["filename"]),
                  reverse=descending)


def check_any_project(path):
    """(error, 0) of a project, for the pre_check: error is "" if it can be
    loaded."""
    if project_codec.is_hdf5(path):
        try:
            with tables.open_file(path, "r") as h5file:
                info = project_codec.project_info(h5file)
                if info is None:
                    return "Corrupted file", 0
                if info["format"] != consts.PROJECT_FORMAT:
                    newer = info["format"].isdigit() and \
                        int(info["format"]) > int(consts.PROJECT_FORMAT)
                    return (consts.NEWER_PROJECT_ERROR if newer
                            else "Corrupted file"), 0
                project_codec.read_project(h5file)
        except (OSError, ValueError, KeyError, IndexError, TypeError,
                AttributeError, tables.HDF5ExtError, tables.NoSuchNodeError):
            return "Corrupted file", 0
        return "", 0
    with open(path, "rb") as pyaffile:
        line = pyaffile.readline()
        if line != str.encode("Format=" + consts.LEGACY_PROJECT_FORMAT +
                              "\n"):
            return consts.OLD_PROJECT_ERROR, 0
        try:
            check_project(pyaffile)
        except (ValueError, IndexError, EOFError, ImportError,
                AttributeError, pickle.UnpicklingError):
            return "Corrupted file", 0
    return "", 0


def check_project(pyaffile):
    """Reads the header and the general preferences of a project, after its
    first line (exceptions if the file can not be read)."""
    line = pyaffile.readline().decode()
    while line.find("Nbr_of_files=") != 0:
        line = pyaffile.readline().decode()
    nbr_files = int(line.split("=")[1].splitlines()[0])
    line = pyaffile.readline().decode()
    globaloffset = int(line.split("=")[1].splitlines()[0])
    for _ in range(nbr_files):
        int(pyaffile.readline().decode().split("=")[1].splitlines()[0])
    pickle_tools.loads_project(pyaffile.read(globaloffset))


def get_file_type(path):
    """Tries to guess the file type.

    Different strategies are used until no corresponging file type is found.
    When this happens the function returns and empty string.
    """
    file_type = ""

    # Check if file is not a dir (can happend for .app folder in OS X)
    if os.path.isdir(path):
        return file_type

    # Split the name with a dot to get the extension
    splitted_name = os.path.basename(path).split(".")

    # If there are more dots in the name we have to take the last element of
    # the splitted list to get the extension
    # (JPK has these strange filenames for example)
    extension = splitted_name[-1]

    if extension == "pyaf":
        file_type = "pyAF"
    elif extension == "jpk-force":
        file_type = "JPK (Single File)"
    elif extension == "jpk-force-map":
        file_type = "JPK (Force Map)"
    elif extension == "jpk-qi-data":
        file_type = "JPK (QI)"
    elif extension == "h5-jpk":
        file_type = "JPK (Smart Mapping)"
    elif extension == "nhf":
        file_type = "Nanosurf (Force Map)"
    elif extension == "pfc":
        file_type = "Nanoscope (Peak Force)"
    else:
        is_nanoscope = False

        thefile = open(path, "r")
        first_line = thefile.readline()
        if first_line.find("\\*Force file list") + 1:
            is_nanoscope = True
        thefile.close()

        if is_nanoscope:
            thefile = open(path, "r")
            for line in thefile:
                if line.find("\\Start context:") + 1:
                    value = extract_text(line)
                    if value == "FOL":
                        file_type = "Nanoscope (Single File)"
                        break
                    elif value == "FVOL":
                        file_type = "Nanoscope (Force Volume)"
                        break
            thefile.close()

    return file_type
