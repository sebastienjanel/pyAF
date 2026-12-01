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

"""Loads .pyaf files."""

import os

import tables

from ... import consts
import logging
from ... import widgets_list
from ... import shared
from ...tools import misc_tools
from ...tools import pickle_tools
from ...tools import project_codec

class LoaderPYAF:
    """Class used to load pyAF files."""

    def __init__(self, file_info, more_offset, load_more):
        logger = logging.getLogger()

        wl = widgets_list

        self.path = file_info["path"]
        self.load_more = load_more

        # Settings of the experiment and of the files, and start of the
        # HDF5 data in the file
        if project_codec.is_hdf5(self.path):
            nbr_files, general_prefs, single_prefs_list, f_version = \
                read_project(self.path)
            data_start = 0
            legacy = False
        else:
            nbr_files, general_prefs, single_prefs_list, f_version, \
                data_start = read_legacy_project(self.path)
            legacy = True
        logger.debug("pyAF file version %s, pyAF version %s", f_version,
                     consts.VERSION)

        inputfile = open(self.path, "rb")
        inputfile.seek(data_start)

        # Get size of the file to load it piecewise
        size = os.path.getsize(self.path) - data_start
        blocksize = 100000.0

        tf = shared.exp.temp_file

        if not self.load_more and len(shared.exp.list) == 0:
            more_offset = 0
            wl.widget_progressbar.set_range(0, int(size / blocksize))
            tf.load_old_file(inputfile, size, blocksize)
            # The settings are in the objects of pyAF, not in the data
            if project_codec.PROJECT_GROUP in tf.file:
                tf.file.remove_node(project_codec.PROJECT_GROUP,
                                    recursive=True)
            # Delete old temporary files from tmp folder
            shared.exp.temp_file.clean_temp_folder()
        else:
            # Copy data (can be slow)
            wl.widget_progressbar.set_range(0, int(size / blocksize))
            tf.load_more_old_file(inputfile, shared.exp,
                                  nbr_files, more_offset, size, blocksize)
        inputfile.close()

        # Flush file to be sure everything is written on the disc
        shared.exp.temp_file.flush_file()

        # Saved in the format 5: the next save is in the current format
        if legacy:
            shared.exp.legacy_project = True

        if not self.load_more:
            # Load general prefs (only for the first load)
            # In load more, the preferences from the first .pyAF file are kept.
            # The theme is a preference of the application, not of the file
            # The lists of the attributes not saved (dontsave, saved in the
            # projects of format 5) are the ones of the running code
            do_not_copy = ["filenames_list", "results_list", "current_theme",
                           "dontsave", "legacy_project"]
            for key in list(general_prefs.keys()):
                # Do not copy some stuff, those are updated separatly because
                # we don't want to overwrite those lists.
                if key not in do_not_copy:
                    value = general_prefs[key]
                    misc_tools.setattr_special(shared.exp, key, value)

        # Update the results_list, the id's have to be shifted !
        new_list = general_prefs["results_list"]
        old_list = shared.exp.results_list
        max_id = len(old_list)

        added_one_result = False

        old_list = shared.exp.groups_list
        group_max_id = len(old_list)

        # Add to results
        for i in range(len(new_list)):

            # Append the result
            shared.exp.results_list.append(new_list[i])
            # Update the id's
            result = shared.exp.results_list[max_id + i]
            result.result_id = max_id + i
            result.data_id = more_offset + new_list[i].data_id
            added_one_result = True
            if self.load_more:
                # Update the group id for the new results. The corresponding
                # groups will be added below.
                result.group += group_max_id - 1

        # At least one result was added, if there was none in the previous
        # file, we need to update the result's type to have one. Else it
        # will remain set to None ...
        if added_one_result:
            shared.exp.results_type = general_prefs["results_type"]

        if self.load_more:
            fname = os.path.basename(self.path)

            # Update the groups list. Create new groups from the new file.
            # The groups names are updated with the name of the file they are
            # comming from.

            # The groups ids in the results_list have already been updated
            # above.

            # Append new groups (skip first one, is None group)
            for i in range(1, len(general_prefs["groups_list"]), 1):

                value = general_prefs["groups_list"][i]

                shared.exp.groups_list.append(value)

                # Update the name before adding the row to the tablewidget
                nm = " (from " + fname + ")"
                shared.exp.groups_list[group_max_id + i - 1].name += nm

            if wl.widget_results_groups is not None:
                wl.widget_results_groups.reset_table()

        # Create the datasets
        for i in range(more_offset, more_offset + nbr_files, 1):
            filename = general_prefs["filenames_list"][i - more_offset]
            shared.exp.addData(filename, i)

            if self.load_more and wl.widget_results is not None:
                # Add the names to the list (only when loading more, on first
                # load this is done during UI initialisation)
                wl.widget_results.list_exp.addItem(filename)
                wl.widget_compute.list_exp2.addItem(filename)

            # Load single prefs in the datasets
            single_prefs = single_prefs_list[i - more_offset]

            for key in single_prefs:
                if key == "dontsave":
                    continue
                misc_tools.setattr_special(shared.exp.list[i], key,
                                           single_prefs[key])

            # Update the id
            shared.exp.list[i].unique_id = i


def read_project(path):
    """Settings of a project of the current format (see project_codec):
    (number of files, settings of the experiment, [settings of each file],
    version of pyAF)."""
    with tables.open_file(path, "r") as h5file:
        info = project_codec.project_info(h5file)
        general_prefs, single_prefs = project_codec.read_project(h5file)
    return info["nbr_files"], general_prefs, single_prefs, info["version"]


def read_legacy_project(path):
    """Settings of a project of format 5 (pickled settings before the HDF5
    data, read with the restricted unpickler): (number of files, settings of
    the experiment, [settings of each file], version of pyAF, start of the
    HDF5 data in the file)."""
    with open(path, "rb") as inputfile:
        line = inputfile.readline().decode()
        while line.find("Version=") != 0:
            line = inputfile.readline().decode()
        f_version = line.split("=")[1].splitlines()[0]
        while line.find("Nbr_of_files=") != 0:
            line = inputfile.readline().decode()
        nbr_files = int(line.split("=")[1].splitlines()[0])
        while line.find("Global_Prefs_Offset=") != 0:
            line = inputfile.readline().decode()
        globaloffset = int(line.split("=")[1].splitlines()[0])
        single_offsets = [int(inputfile.readline().decode().split("=")[1]
                              .splitlines()[0]) for _ in range(nbr_files)]
        general_prefs = pickle_tools.loads_project(
            inputfile.read(globaloffset))
        single_prefs = [pickle_tools.loads_project(inputfile.read(offset))
                        for offset in single_offsets]
        data_start = inputfile.tell()
    return nbr_files, general_prefs, single_prefs, f_version, data_start
