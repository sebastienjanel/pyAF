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



"""Settings of the saved projects as JSON, the arrays as HDF5 datasets.

A project (.pyaf, format PROJECT_FORMAT) is the HDF5 file of the data of
pyAF (curves, maps, results of the computations) with a group PROJECT_GROUP
holding the settings: the ones of the experiment and the ones of each file
(the attributes of the Experiment and SingleFile objects, see their
dontsave lists), as JSON (UTF-8 text in uint8 datasets), and the arrays of
the settings as datasets (arrays/a0, arrays/a1...). Attributes of the group:
format, version of pyAF, number of files. The whole file is described in
docs/file_format.md.

The JSON is standard (no NaN): the values which are not JSON values are
written as objects with a single key starting with "__":

    {"__float__": "nan"}            nan, inf or -inf
    {"__scalar__": dtype, "value"}  numpy scalar (numpy.float32...)
    {"__tuple__": [...]}            tuple
    {"__set__": [...]}              set
    {"__dict__": [[key, value]...]} dict whose keys are not all strings (or
                                    with keys starting with "__"); the
                                    other dicts are JSON objects
    {"__array__": n}                numpy array (dataset arrays/a<n>)
    {"__ndarray__": dtype, "shape", "values"}  numpy array in the JSON
                                    (inline arrays, see Encoder)
    {"__strings__": dtype, "shape", "values"}  array of strings
    {"__object__": name, "state"}   object of a class of CLASSES (its
                                    attributes)

Nothing in a project is executed when it is read (unlike pickle): only these
values are rebuilt, and only the classes of CLASSES.
"""

import json
import math

import numpy
import tables

from .. import consts

# Format of the projects (Format=5: pickle, see pickle_tools)
PROJECT_FORMAT = consts.PROJECT_FORMAT
PROJECT_GROUP = "/pyaf_project"
ARRAYS = PROJECT_GROUP + "/arrays"
# Arrays of the settings: same compression as the data of pyAF
FILTERS = tables.Filters(complevel=9, complib="blosc")


class UnsupportedValue(TypeError):
    """A value which can not be saved in a project."""


def classes():
    """Classes of the objects saved in the projects ({name: class})."""
    from .. import experiment
    return {cls.__name__: cls for cls in (
        experiment.ResultGroup, experiment.ConditionGroup,
        experiment.SampleGroup, experiment.Result, experiment.ROI)}


class Encoder:
    """Converts settings to JSON values, the numeric arrays being kept in
    self.arrays (see the module)."""

    def __init__(self, inline_arrays=False):
        # With inline_arrays, the numeric arrays are written in the JSON
        # (small files, e.g. the 3D scenes)
        self.inline_arrays = inline_arrays
        self.arrays = []
        self.classes = {cls: name for name, cls in classes().items()}

    def encode(self, value, path="value"):
        """JSON value of value (path: its name in the errors)."""
        if value is None or isinstance(value, (bool, str)):
            return value
        if isinstance(value, int) and not isinstance(value, numpy.integer):
            return value
        if isinstance(value, float) and not isinstance(value, numpy.floating):
            if math.isfinite(value):
                return value
            return {"__float__": repr(value)}
        if isinstance(value, numpy.generic):
            if value.dtype.kind not in "biuf":
                raise UnsupportedValue(path + ": numpy " + str(value.dtype))
            return {"__scalar__": value.dtype.str,
                    "value": self.encode(value.item(), path)}
        if isinstance(value, list):
            return [self.encode(item, path + "[" + str(i) + "]")
                    for i, item in enumerate(value)]
        if isinstance(value, tuple):
            return {"__tuple__": [self.encode(item, path + "[" + str(i) + "]")
                                  for i, item in enumerate(value)]}
        if isinstance(value, (set, frozenset)):
            if isinstance(value, frozenset):
                raise UnsupportedValue(path + ": frozenset")
            return {"__set__": [self.encode(item, path + "{}")
                                for item in sorted(value, key=repr)]}
        if isinstance(value, dict):
            if all(isinstance(key, str) and not key.startswith("__")
                   for key in value):
                return {key: self.encode(item, path + "[" + repr(key) + "]")
                        for key, item in value.items()}
            return {"__dict__": [
                [self.encode(key, path + " key"),
                 self.encode(item, path + "[" + repr(key) + "]")]
                for key, item in value.items()]}
        if isinstance(value, numpy.ndarray):
            return self.encode_array(value, path)
        name = self.classes.get(type(value))
        if name is not None:
            return {"__object__": name,
                    "state": self.encode(dict(value.__dict__),
                                         path + "." + name)}
        raise UnsupportedValue(path + ": " + type(value).__module__ + "." +
                               type(value).__name__)

    def encode_array(self, array, path):
        """JSON value of a numpy array."""
        if type(array) is not numpy.ndarray:
            raise UnsupportedValue(path + ": " + type(array).__name__)
        if array.dtype.kind == "U":
            return {"__strings__": array.dtype.str,
                    "shape": list(array.shape),
                    "values": array.ravel().tolist()}
        if array.dtype.kind not in "biuf":
            raise UnsupportedValue(path + ": array of " + str(array.dtype))
        if self.inline_arrays:
            return {"__ndarray__": array.dtype.str, "shape": list(array.shape),
                    "values": [self.encode(item, path)
                               for item in array.ravel().tolist()]}
        self.arrays.append(array)
        return {"__array__": len(self.arrays) - 1}


class Decoder:
    """Rebuilds the settings from their JSON values (see Encoder), the arrays
    being read with read_array(n)."""

    def __init__(self, read_array):
        self.read_array = read_array
        self.classes = classes()

    def decode(self, value):
        """Value of a JSON value."""
        if isinstance(value, list):
            return [self.decode(item) for item in value]
        if not isinstance(value, dict):
            return value
        if not any(key.startswith("__") for key in value):
            # Dict with string keys
            return {key: self.decode(item) for key, item in value.items()}
        if len(value) == 1 or "__scalar__" in value or \
                "__strings__" in value or "__object__" in value or \
                "__ndarray__" in value:
            if "__float__" in value:
                return float(value["__float__"])
            if "__scalar__" in value:
                return numpy.dtype(value["__scalar__"]).type(
                    self.decode(value["value"]))
            if "__tuple__" in value:
                return tuple(self.decode(item) for item in value["__tuple__"])
            if "__set__" in value:
                return {self.decode(item) for item in value["__set__"]}
            if "__dict__" in value:
                return {self.decode(key): self.decode(item)
                        for key, item in value["__dict__"]}
            if "__array__" in value:
                return self.read_array(int(value["__array__"]))
            if "__ndarray__" in value:
                return numpy.array(
                    [self.decode(item) for item in value["values"]],
                    numpy.dtype(value["__ndarray__"])).reshape(value["shape"])
            if "__strings__" in value:
                return numpy.array(value["values"],
                                   numpy.dtype(value["__strings__"])) \
                    .reshape(value["shape"])
            if "__object__" in value:
                cls = self.classes.get(value["__object__"])
                if cls is None:
                    raise ValueError("Unknown class in the project: " +
                                     str(value["__object__"]))
                obj = cls.__new__(cls)
                obj.__dict__.update(self.decode(value["state"]))
                return obj
        raise ValueError("Unknown value in the project: " + str(value)[:100])


def dumps(value):
    """JSON text (str) of a value, arrays included (see Encoder): for the
    small files (3D scenes)."""
    return json.dumps(Encoder(inline_arrays=True).encode(value),
                      allow_nan=False, indent=1)


def loads(text):
    """Value of a JSON text written by dumps."""
    return Decoder(lambda index: None).decode(json.loads(text))


def to_json(value):
    """JSON text (UTF-8 bytes), standard JSON (allow_nan=False: the
    non-finite numbers are encoded by Encoder)."""
    return json.dumps(value, allow_nan=False,
                      separators=(",", ":")).encode("utf-8")


def from_json(data):
    """JSON value of UTF-8 bytes."""
    return json.loads(bytes(data).decode("utf-8"))


def write_project(h5file, version, experiment_prefs, file_prefs):
    """Writes the settings (dicts) of the experiment and of the files in the
    open PyTables file h5file (see the module). Raises UnsupportedValue
    (nothing written) if a value can not be saved."""
    encoder = Encoder()
    experiment_json = to_json(encoder.encode(experiment_prefs, "experiment"))
    files_json = [to_json(encoder.encode(prefs, "file " + str(i + 1)))
                  for i, prefs in enumerate(file_prefs)]

    if PROJECT_GROUP in h5file:
        h5file.remove_node(PROJECT_GROUP, recursive=True)
    group = h5file.create_group("/", PROJECT_GROUP[1:], "pyAF project")
    group._v_attrs.format = PROJECT_FORMAT
    group._v_attrs.version = version
    group._v_attrs.nbr_files = len(file_prefs)
    h5file.create_array(group, "experiment",
                        numpy.frombuffer(experiment_json, numpy.uint8))
    for i, text in enumerate(files_json):
        h5file.create_array(group, "file_" + str(i),
                            numpy.frombuffer(text, numpy.uint8))
    arrays = h5file.create_group(group, "arrays")
    for i, array in enumerate(encoder.arrays):
        name = str(i)
        if array.size == 0 or array.ndim == 0:
            # Not chunked (CArray needs a shape with values)
            h5file.create_array(arrays, "a" + name, array)
        else:
            h5file.create_carray(arrays, "a" + name, obj=array,
                                 filters=FILTERS)


def project_info(h5file):
    """Attributes of the project of an open PyTables file (format, version,
    number of files), None if it is not a project."""
    if PROJECT_GROUP not in h5file:
        return None
    attrs = h5file.get_node(PROJECT_GROUP)._v_attrs
    return {"format": str(getattr(attrs, "format", "")),
            "version": str(getattr(attrs, "version", "")),
            "nbr_files": int(getattr(attrs, "nbr_files", 0))}


def read_project(h5file):
    """Settings of the experiment and of the files ([dict]) of an open
    PyTables file (see write_project)."""
    info = project_info(h5file)
    if info is None or info["format"] != PROJECT_FORMAT:
        raise ValueError("Not a pyAF project of format " + PROJECT_FORMAT)
    group = h5file.get_node(PROJECT_GROUP)

    def read_array(index):
        return numpy.array(h5file.get_node(group.arrays, "a" + str(index))
                           .read())

    decoder = Decoder(read_array)
    experiment_prefs = decoder.decode(from_json(group.experiment.read()))
    file_prefs = [decoder.decode(from_json(
        h5file.get_node(group, "file_" + str(i)).read()))
        for i in range(info["nbr_files"])]
    return experiment_prefs, file_prefs


HDF5_SIGNATURE = b"\x89HDF\r\n\x1a\n"


def is_hdf5(path):
    """True if the file is an HDF5 file (projects of format 6)."""
    with open(path, "rb") as afile:
        return afile.read(8) == HDF5_SIGNATURE
