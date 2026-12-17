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


"""
Python application for fitting Hertz model to different force curves
"""
from qtpy.QtGui import QGuiApplication
from qtpy.QtWidgets import QApplication
import os
import sys
from qtpy.QtCore import QDir, QEvent, QFile, QObject, QSettings, \
    QTextStream, QTimer, Qt
from qtpy.QtWidgets import QGroupBox, QWidget
from ..tools.misc_tools import get_resource_path
import matplotlib.pyplot as plt
from . import breeze_resources  # Do not delete, important for making the style themes work.


# Theme applied by theme_handler ("Dark" or "Light")
current_theme = "Dark"

# Choices of the preferences: the theme of the system (followed when it
# changes), or a fixed theme
AUTOMATIC = "Automatic"
THEME_CHOICES = (AUTOMATIC, "Light", "Dark")

# Colours of the curves: the light theme needs darker colours on the white
# plot background
CURVE_COLORS = {
    "Dark": {"approach": "#00FFFF", "retraction": "#FFA500",
             "pause": "#FF0000", "modulation": "#00FF80",
             "breakthrough": "#FF6B6B",
             # Classes of the events (tools.event_filter_tools)
             "bond": "#FF66FF", "tether": "#66FF66",
             "undetermined": "#B0B0B0"},
    "Light": {"approach": "#007C99", "retraction": "#C25E00",
              "pause": "#B00000", "modulation": "#00884A",
              "breakthrough": "#D00000",
              "bond": "#B000B0", "tether": "#008A00",
              "undetermined": "#707070"}}


def curve_color(name):
    """Colour of a curve (approach, retraction, pause or modulation), of
    the breakthroughs or of a class of events (bond, tether, undetermined)
    for the current theme."""
    return CURVE_COLORS.get(current_theme, CURVE_COLORS["Dark"])[name]


def saved_choice():
    """Theme chosen in the preferences (kept between the launches of pyAF),
    the theme of the system at the first launch."""
    choice = QSettings().value("theme", AUTOMATIC)
    return choice if choice in THEME_CHOICES else AUTOMATIC


def system_theme():
    """Light or dark theme of the system (Qt 6.5+), dark if it is not known
    (some Linux desktops do not give it)."""
    try:
        scheme = QGuiApplication.styleHints().colorScheme()
    except AttributeError:
        return "Dark"
    return "Light" if scheme == Qt.ColorScheme.Light else "Dark"


def resolve(choice):
    """Theme to apply ("Light" or "Dark") for a choice of the preferences."""
    return system_theme() if choice == AUTOMATIC else choice


def saved_theme():
    """Theme to apply at the launch: the choice of the preferences, or the
    theme of the system (see saved_choice)."""
    return resolve(saved_choice())


def set_theme(choice):
    """Apply a choice of the preferences and keep it for the next
    launches."""
    theme_handler(resolve(choice))
    QSettings().setValue("theme", choice)


def follow_system(app, on_change):
    """With the Automatic choice, the theme follows the system when it
    changes (e.g. macOS between day and night): theme applied, then
    on_change() (to redraw the plots)."""
    hints = app.styleHints()
    if not hasattr(hints, "colorSchemeChanged"):
        return

    def changed(_scheme):
        if saved_choice() != AUTOMATIC:
            return
        theme = system_theme()
        if theme != current_theme:
            theme_handler(theme)
            on_change()

    hints.colorSchemeChanged.connect(changed)
    # Kept with the application (not garbage collected)
    app._pyaf_follow_system = changed


def theme_handler(theme):
    global current_theme
    current_theme = theme
    # Get paths of the stylesheets and custom plot styles.

    # Apply theme selected by the user.
    if theme == "Light":
        switch_theme(get_resource_path("light.qss"))
        plt.style.use("default")
    elif theme == "Dark":
        switch_theme(get_resource_path("dark.qss"))
        plt.style.use(get_resource_path("dark_plot.mplstyle"))

class GroupBoxTitles(QObject):
    """Displays the titles of the group boxes in uppercase (section
    headers, distinct from the labels; the style sheets can not change the
    case of a text)."""

    def eventFilter(self, obj, event):
        if event.type() == QEvent.Polish and isinstance(obj, QGroupBox):
            title = obj.title()
            if title and title != title.upper():
                obj.setTitle(title.upper())
        return False


class CenteredWindows(QObject):
    """Centres the windows (dialogs, messages, tools such as the ROI
    manager or the 3D view, figures) on the main window when they are first
    shown, inside its screen. Not the menus, tooltips and lists, nor the
    main window itself."""

    def eventFilter(self, obj, event):
        if event.type() == QEvent.Show and isinstance(obj, QWidget) and \
                obj.isWindow() and \
                obj.windowType() in (Qt.Window, Qt.Dialog, Qt.Tool, Qt.Sheet) \
                and not obj.property("pyaf_centered"):
            # Not imported at the top (the widgets import this module)
            from .. import widgets_list
            main = widgets_list.widget_main
            if main is not None and obj is not main and main.isVisible():
                obj.setProperty("pyaf_centered", True)
                center_on(obj, main)
                # Again once its layout has its final size (the windows can
                # grow just after they are shown)
                QTimer.singleShot(0, lambda: center_on(obj, main))
        return False


def center_on(window, main):
    """Moves a window to the centre of the main window, inside the screen of
    the main window."""
    try:
        geometry = window.frameGeometry()
        geometry.moveCenter(main.frameGeometry().center())
        screen = main.screen().availableGeometry()
        geometry.moveLeft(max(screen.left(), min(
            geometry.left(), screen.right() - geometry.width())))
        geometry.moveTop(max(screen.top(), min(
            geometry.top(), screen.bottom() - geometry.height())))
        window.move(geometry.topLeft())
    except RuntimeError:
        # The window was closed and deleted in between
        pass


def install_group_box_titles(app):
    """Install the GroupBoxTitles and CenteredWindows filters on the
    application (once)."""
    if getattr(app, "_pyaf_group_box_titles", None) is None:
        app._pyaf_group_box_titles = GroupBoxTitles(app)
        app.installEventFilter(app._pyaf_group_box_titles)
        app._pyaf_centered_windows = CenteredWindows(app)
        app.installEventFilter(app._pyaf_centered_windows)


def get_icons_path():
    """Folder of the icons used in the stylesheets (url(pyaf:name.svg))."""
    if hasattr(sys, "_MEIPASS"):
        # Application built with PyInstaller (see pyAF.spec)
        return os.path.join(sys._MEIPASS, "gui_styles", "icons")
    return os.path.join(os.path.dirname(os.path.abspath(__file__)), "icons")


def switch_theme(path):
    # get the QApplication instance
    app = QApplication.instance()
    if app is None:
        raise RuntimeError("No Qt Application running.")

    QDir.setSearchPaths("pyaf", [get_icons_path()])
    install_group_box_titles(app)

    file = QFile(path)
    file.open(QFile.ReadOnly | QFile.Text)
    stream = QTextStream(file)
    style = stream.readAll()
    if sys.platform == "win32":
        # Simple lists for the selectors (compact, the unavailable items in
        # gray, nothing cut; as a menu with Fusion: the maps of the Results
        # tab could not be told apart in the light theme)
        style += "\nQComboBox { combobox-popup: 0; }\n"
    app.setStyleSheet(style)
