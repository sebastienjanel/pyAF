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



"""Filters of the events, by class (bonds or tethers), by distance from the
jump of contact and by slope.

Each file has the filters of the Results tab (attributes events_results_*
of the dataset) and each row of the Plots table has its own filters
(attributes filter_* of the result).

The distance filter removes the events between two distances from the jump
of contact (in nm, positive away from the surface), or keeps only them.
The slope filter keeps only the events whose slope is between two values.
A filter is off when its maximum is not larger than its minimum (0 and 0 by
default).

The class of each event is found when the events are computed (see
events_tools.event_classes): the slope of the line fitted before the
rupture (side of the surface) is compared with the slope of the baseline
(free cantilever, after the last event). A tether has the slope of the
baseline (plateau of force); a bond has a loading slope. The class
filter keeps all the events, the bonds, or the tethers: only the last event
of the curve (the farthest from the surface), when it is a tether (the
force of the last step is the one of a single tether).
"""

# Classes of the events (stored with the events)
UNDETERMINED = 0
BOND = 1
TETHER = 2
CLASS_NAMES = {UNDETERMINED: "Undetermined", BOND: "Bond", TETHER: "Tether"}

# Choices of the class filter
CLASS_FILTERS = ("All", "Bonds", "Tethers")
ALL, BONDS, TETHERS = range(3)

CLASS_TOOLTIP = (
    "Events kept by their class:\n"
    "All: all the events.\n"
    "Bonds: events with a loading slope on the side of the surface "
    "(unbinding of bonds, adhesion),\nas used by dynamic force "
    "spectroscopy.\n"
    "Tethers: the last event of the curve, if its slope before the rupture "
    "is the one of the free cantilever\n(plateau of force), within 3 "
    "standard errors of the fits.\n"
    "The slope and distance filters apply too.")


def keep_class(class_filter, event_class, index):
    """True if the event passes the class filter.

    index is the position of the event in the events of its curve (0: the
    last one, the farthest from the surface).
    """
    if class_filter == BONDS:
        return event_class == BOND
    if class_filter == TETHERS:
        return index == 0 and event_class == TETHER
    return True


def keep_event(distance, slope, dist_min, dist_max, dist_keep,
               slope_min, slope_max, class_filter=ALL, event_class=None,
               index=0):
    """True if the event passes the filters.

    distance is the distance of the event from the jump of contact (nm).
    """
    if not keep_class(class_filter, event_class, index):
        return False

    if slope_max > slope_min:
        if slope < slope_min or slope > slope_max:
            return False

    if dist_max > dist_min:
        inside = dist_min <= distance <= dist_max
        return inside if dist_keep else not inside

    return True


def format_number(value):
    """Short text of a value (no useless decimals)."""
    return "{:g}".format(value)


def dist_filter_text(dist_min, dist_max, dist_keep, compact=False):
    """Short description of a distance filter (compact: for the Plots
    table, in nm, the removed range after ✕)."""
    if dist_max <= dist_min:
        return "None"
    if compact:
        return ("" if dist_keep else "✕ ") + format_number(dist_min) + \
            "–" + format_number(dist_max)
    action = "Keep only" if dist_keep else "Remove"
    return action + " " + format_number(dist_min) + "–" + \
        format_number(dist_max) + " nm"


def slope_filter_text(slope_min, slope_max, compact=False):
    """Short description of a slope filter (compact: without the unit, for
    the Plots table)."""
    if slope_max <= slope_min:
        return "None"
    if compact:
        return format_number(slope_min) + "–" + format_number(slope_max)
    return format_number(slope_min) + "–" + format_number(slope_max) + \
        " nN/nm"
