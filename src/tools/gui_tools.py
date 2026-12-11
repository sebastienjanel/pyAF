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

"""Some tools for the graphical interface of PYAF."""

import logging
import sys
import os
import re
from .. import shared
from .. import widgets_list
from qtpy import QtCore, QtGui, QtWidgets
from ..plots.PYAFPlot import PYAFPlot


# Height of the buttons, lists and input fields as drawn [px] (the buttons
# have margins of 5 px in the style sheets around it)
CONTROL_HEIGHT = 26
BUTTON_MARGIN = 5


# Height of the toggles in the option boxes of the plots tabs (lists of
# toggles: compact, the switch is smaller than the lists)
COMPACT_TOGGLE_HEIGHT = 21
# Vertical gap between the rows of the option boxes (forms) [px]
FORM_ROW_SPACING = 6

# Height of the rows of the tables with widgets (lists, short names): room
# for the margins and padding of the cells of the style sheets
TABLE_ROW_HEIGHT = CONTROL_HEIGHT + 8


def control_height(widget):
    """Height of a button, list or input field: CONTROL_HEIGHT, or more if
    its font needs it (larger fonts on some systems: no clipped text)."""
    return max(CONTROL_HEIGHT, widget.fontMetrics().height() + 10)


def box_button(button):
    """A button in the rows of a box: no margin (they would make its row
    taller than the others), as high as the lists and fields."""
    button.setStyleSheet("QPushButton { margin: 0px; }")
    button.setFixedHeight(control_height(button))
    return button


def even_box_rows(root, spacing=None):
    """Same vertical gap between the rows of all the boxes in root (grids,
    forms and vertical layouts, also nested): the system default differs
    (larger on macOS)."""
    spacing = FORM_ROW_SPACING if spacing is None else spacing
    for box in root.findChildren(QtWidgets.QGroupBox):
        widgets = [box] + box.findChildren(QtWidgets.QWidget)
        for widget in widgets:
            layout = QtWidgets.QWidget.layout(widget)
            if layout is None:
                continue
            for item in [layout] + layout.findChildren(QtWidgets.QLayout):
                if isinstance(item, (QtWidgets.QGridLayout,
                                     QtWidgets.QFormLayout)):
                    item.setVerticalSpacing(spacing)
                elif isinstance(item, QtWidgets.QVBoxLayout):
                    item.setSpacing(spacing)


class BoxData(QtWidgets.QWidget):
    """A box with the piezo meshgrid and minimal information for the data tab."""

    def __init__(self, i):
        super().__init__()

        self.setFixedSize(290, 72)

        sizePolicy = QtWidgets.QSizePolicy(QtWidgets.QSizePolicy.Minimum, QtWidgets.QSizePolicy.MinimumExpanding)
        self.setSizePolicy(sizePolicy)

        self.data_id = i
        data = shared.exp.list[self.data_id]
        self.smallfont = QtWidgets.QApplication.font()
        self.smallfont.setPointSize(small_size(10))
        self.smallfontbold = QtWidgets.QApplication.font()
        self.smallfontbold.setPointSize(small_size(10))
        self.smallfontbold.setBold(True)

        self.VL = QtWidgets.QVBoxLayout()
        self.VL.setContentsMargins(0, 0, 0, 0)

        self.widget = QtWidgets.QWidget()
        self.widget.setObjectName("data_" + str(i))

        self.widget.mousePressEvent = lambda event: self.change_id()

        self.HL_widget = QtWidgets.QHBoxLayout()
        self.HL_widget.setContentsMargins(0, 0, 0, 0)

        self.VL_labels = QtWidgets.QVBoxLayout()

        self.label_name = QtWidgets.QLabel()
        self.label_type_of_file = QtWidgets.QLabel()
        self.label_date = QtWidgets.QLabel()

        self.VL_labels.addStretch(1)
        self.VL_labels.addWidget(self.label_name)
        self.VL_labels.addWidget(self.label_type_of_file)
        self.VL_labels.addWidget(self.label_date)
        self.VL_labels.addStretch(1)

        # Canvas Meshgrid
        self.VL_canvas = QtWidgets.QVBoxLayout()
        self.canvas = QtWidgets.QWidget()
        self.canvas.setFixedSize(72, 72)

        if data.is_single is False:
            self.meshgrid = PYAFPlot(
                self, "small_meshgrid", self.canvas,
                [72.0 / 72.0, 72.0 / 72.0, 72.0],
                data_id=self.data_id)
            # The clicks on the map select the file, as on the rest of the
            # box (matplotlib would keep them)
            self.canvas.setAttribute(QtCore.Qt.WA_TransparentForMouseEvents)
        else:
            self.meshgrid = None
            # On the color of the item, selected or not
            self.canvas.setStyleSheet("background-color: transparent;")
            # Number of the file in the list, as on the maps where the
            # single curves are recorded (see plot_meshgrid)
            self.number = QtWidgets.QLabel(str(i + 1), self.canvas)
            self.number.setGeometry(0, 0, 72, 72)
            self.number.setAlignment(QtCore.Qt.AlignCenter)
            # (stylesheet: the font of the application style sheet would be
            # used otherwise)
            # (transparent: the color of the item, selected or not)
            self.number.setStyleSheet("font-size: 26px; font-weight: bold; "
                                      "background-color: transparent;")

        self.VL_canvas.addWidget(self.canvas)
        self.VL_canvas.addStretch(1)

        self.HL_widget.addLayout(self.VL_canvas)
        self.HL_widget.addLayout(self.VL_labels)

        self.widget.setLayout(self.HL_widget)

        self.VL.addWidget(self.widget)

        self.setLayout(self.VL)

        self.update_widget()

    def setStyleSheet(self, styleSheet):
        """Set the styleSheet. (Used to change the background color)"""
        self.widget.setStyleSheet(styleSheet)

    def update_widget(self):
        """Called to update the widget."""
        data = shared.exp.list[self.data_id]

        if self.meshgrid is not None:
            self.meshgrid.update_plot()

        self.label_name.setText(str(data.filename))
        self.label_type_of_file.setText(data.file_type)
        self.label_date.setText(data.date)

        # Reupdate the fonts each time or it will not work here, I don't
        # really know why I can't directly do self.setFont() ...
        self.label_name.setFont(self.smallfontbold)
        self.label_type_of_file.setFont(self.smallfont)
        self.label_date.setFont(self.smallfont)

    def change_id(self):
        """When there is a click on the box, go to the selected file."""
        # Set the id of the selected file
        shared.exp.id_selected = self.data_id

        # Update the two other lists
        # The main widget is not directly registered in widgets_list,
        # but we can access it trough the parent of one of the tabs.
        widgets_list.widget_data.parent.file_changed("box")


class PYAFTableWidget(QtWidgets.QTableWidget):
    """Custom tablewidget which allows to redefine the widget's size."""

    def __init__(self, width, height, length, nbr):
        super().__init__(length, nbr)

        self.width = width
        self.height = height

    def sizeHint(self):
        """Redefine the sizehint."""
        return QtCore.QSize(self.width, self.height)


class PYAFButtonGroup(QtWidgets.QButtonGroup):
    """Custom button group."""

    def __init__(self, parent, name):
        super().__init__()

        self.name = name
        self.parent = parent

        self.logger = logging.getLogger()

        self.buttonClicked.connect(self.button_clicked)

    def button_clicked(self):
        """Called when the button is clicked.

        Calls the parent button_clicked method and logs the button which was
        clicked.
        """
        self.logger.debug("GroupButton clicked : %s", self.name)

        self.parent.button_clicked(self.name)


class PYAFInput(QtWidgets.QWidget):
    """An input field with a label on the left."""

    def __init__(self, parent, name, label_text, width=50, height=None):
        super().__init__()

        self.layout = QtWidgets.QHBoxLayout()
        self.layout.setContentsMargins(0, 0, 0, 0)
        self.layout.setSpacing(0)

        self.name = name

        self.logger = logging.getLogger()

        self.input = QtWidgets.QLineEdit()
        # Same height as the buttons and the lists
        if height is None:
            height = control_height(self.input)
        self.input.setFixedSize(width, height)

        # Last accepted value, restored when the user leaves the input with
        # a value refused by its validator (e.g. 0 for a fit length)
        self.last_text = ""
        self.input.editingFinished.connect(self.save_last_text)
        self.input.installEventFilter(self)

        if "_input_updated" in dir(parent):
            # If the parent class is a PYAFWidget (that's what the dir() check
            # is for), then it has an _input_updated method. This method
            # catches the editingFinished signal and sends it to input_updated
            # method defined in the "real" parent class which is you widget.
            # See in PYAFWidget how this works. In your code, just use
            # input_updated without the first underscore.
            self.input.editingFinished.connect(
                lambda: parent._input_updated(name))
        else:
            # In case the parent is not a PYAFWidget but for example a QWidget,
            # it has not _input_updated method (or it has one if you implented)
            # one, but normally you just have an input_updated method, so
            # that's what is called here.
            self.input.editingFinished.connect(
                lambda: parent.input_updated(name))
        self.label = QtWidgets.QLabel()
        # Add label text plus some space between label and Input
        self.label.setText("  " + label_text)

        self.layout.addWidget(self.input)
        self.layout.addWidget(self.label)
        self.layout.addStretch(1)
        self.setLayout(self.layout)

    def changeValue(self, value):
        """Change the value in the input field."""
        self.logger.debug("Input updated: %s, value: %s", self.name, value)

        self.input.setText(str(value))
        self.last_text = self.input.text()

    def save_last_text(self):
        """Keep the accepted value (editingFinished is only emitted for
        the values accepted by the validator)."""
        self.last_text = self.input.text()

    def eventFilter(self, obj, event):
        """Restore the last accepted value when leaving the input with a
        refused value."""
        if obj is self.input and event.type() == QtCore.QEvent.FocusOut and \
                not self.input.hasAcceptableInput():
            self.input.setText(self.last_text)
        return super().eventFilter(obj, event)

    def setEnabled(self, value):
        """Enable or disable the input."""
        self.input.setEnabled(value)

    def setFont(self, value):
        """Set the font of the input and of the label."""
        self.input.setFont(value)
        self.label.setFont(value)

    def get_float_value(self):
        """Returns the value in the input as a python float."""
        return float(str(self.input.text()).replace(",", "."))

    def get_str_value(self, use_replace=False):
        """Returns the value in the input as a python string.

        If the use_replace argument is set to True, the commas are replaced
        by dots (useful for transforming it in float afterwards).
        """
        if use_replace:
            val = str(self.input.text()).replace(",", ".")
        else:
            val = str(self.input.text())

        return val

    def get_int_value(self):
        """Returns the value in the input as a python int."""
        return int(str(self.input.text()))


class QLineEditForTableWidet(QtWidgets.QLineEdit):
    """This is a subclass of a QtWidgets.QLineEdit.

    It adds directly the connected signal, and passes the row/column.
    """

    def __init__(self, parent, col, row):
        super().__init__()

        self.editingFinished.connect(lambda: parent.input_updated(col, row))


class CenteredCellwidget(QtWidgets.QWidget):
    """A centered widget, can be used for tablewidgets."""

    def __init__(self, item):
        super().__init__()

        self.item = item
        layout = QtWidgets.QVBoxLayout()
        layout.setAlignment(QtCore.Qt.AlignHCenter)
        layout.addWidget(item)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        self.setLayout(layout)


class CenteredCellwidget2(QtWidgets.QWidget):
    """A centered widget, can be used for tablewidgets."""

    def __init__(self, items):
        super().__init__()

        self.items = items
        layout = QtWidgets.QHBoxLayout()
        layout.setAlignment(QtCore.Qt.AlignHCenter)
        for item in items:
            layout.addWidget(item)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        self.setLayout(layout)


class ClickableCellLabel(QtWidgets.QLabel):
    """A text for the tablewidgets, which can be clicked."""

    clicked = QtCore.Signal()

    def __init__(self):
        super().__init__()
        self.setAlignment(QtCore.Qt.AlignCenter)
        self.setCursor(QtCore.Qt.PointingHandCursor)

    def mouseReleaseEvent(self, event):
        """Emit clicked when the left button is released on the text."""
        if event.button() == QtCore.Qt.LeftButton and \
                self.rect().contains(event.position().toPoint()):
            self.clicked.emit()
        super().mouseReleaseEvent(event)


class CenteredCellCheckbox(QtWidgets.QWidget):
    """A centered checkbox for the tablewidgets."""

    def __init__(self, parent, name, cell_id):
        super().__init__()

        self.cell_id = cell_id
        layout = QtWidgets.QVBoxLayout()
        layout.setAlignment(QtCore.Qt.AlignHCenter)
        self.checkbox = QtWidgets.QCheckBox()
        layout.addWidget(self.checkbox)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        self.setLayout(layout)

        self.checkbox.clicked.connect(
            lambda: parent.checkbox_clicked(name, cell_id))



class CenteredCellRadioButton(QtWidgets.QWidget):
    """A centered radiobutton for the tablewidgets."""

    def __init__(self):
        super().__init__()

        layout = QtWidgets.QVBoxLayout()
        layout.setAlignment(QtCore.Qt.AlignHCenter)
        self.radio_button = QtWidgets.QRadioButton()
        layout.addWidget(self.radio_button)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        self.setLayout(layout)


class FullCellWidget(QtWidgets.QWidget):
    """A widget filling its cell of a tablewidget.

    A widget put directly in a cell takes the size of its contents when it
    is added to a visible table: in a layout, it keeps the size of the cell.
    """

    def __init__(self, widget):
        super().__init__()

        self.widget = widget
        # As high as the buttons and the lists, centred in the row (short
        # names, lists and inputs of the tables have the same height)
        self.widget.setFixedHeight(control_height(self.widget))
        layout = QtWidgets.QVBoxLayout()
        layout.addWidget(self.widget, 0, QtCore.Qt.AlignVCenter)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        self.setLayout(layout)


class CenteredCellComboBox(QtWidgets.QWidget):
    """A centered drop down list for the tablewidgets."""

    def __init__(self, combobox):
        super().__init__()

        self.list = combobox
        layout = QtWidgets.QVBoxLayout()
        layout.setAlignment(QtCore.Qt.AlignHCenter)
        layout.addWidget(self.list)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        self.setLayout(layout)


class PYAFButton(QtWidgets.QPushButton):
    """Reimplementation of the PyQT QPushButton.

    Will create a QPushButton, connected to the parent's button_clicked method.
    """

    def __init__(self, parent, name, text, size=None):
        super().__init__()

        self.parent = parent
        self.name = name

        # Load the logger
        self.logger = logging.getLogger()

        if size is None:
            size = 150
        # Width chosen for the layout, enlarged if the text does not fit
        # (the fonts are wider on some systems, e.g. on Linux)
        self.base_width = size
        # Height of the lists and fields, with the margins of the style
        # sheets
        self.setFixedHeight(control_height(self) + 2 * BUTTON_MARGIN)
        self.setText(text)
        self.clicked.connect(self.button_clicked)

    def setText(self, text):
        """Set the text, and adapt the width of the button to it."""
        super().setText(text)
        self.update_width()

    def update_width(self):
        """Width of the button: the chosen one, or the width needed by the
        text with the style sheets (padding, border, margin) if larger."""
        self.ensurePolished()
        QtWidgets.QPushButton.setFixedWidth(
            self, max(self.base_width, self.sizeHint().width()))

    def setFixedWidth(self, width):
        """The chosen width (enlarged if the text does not fit)."""
        self.base_width = width
        self.update_width()

    def setFixedSize(self, *args):
        """The chosen size (enlarged if the text does not fit)."""
        super().setFixedSize(*args)
        self.base_width = self.minimumWidth()
        self.update_width()

    def changeEvent(self, event):
        """Adapt the width when the font or the style sheets change."""
        super().changeEvent(event)
        if event.type() in (QtCore.QEvent.FontChange,
                            QtCore.QEvent.StyleChange):
            self.update_width()

    def button_clicked(self):
        """Called when the button is clicked.

        Calls the parent button_clicked method and logs the button which was
        clicked.
        """
        self.logger.debug("Button clicked : %s", self.name)

        self.parent.button_clicked(self.name)


class PYAFCheckBox(QtWidgets.QCheckBox):
    """Reimplementation of the PyQT QCheckBox.

    Will create a QCheckBox, connected to the parent's checkbox_clicked method.
    """

    def __init__(self, parent, name, text):
        super().__init__()

        self.parent = parent
        self.name = name

        # Load the logger
        self.logger = logging.getLogger()

        self.setText(text)
        self.clicked.connect(self.checkbox_clicked)

    def checkbox_clicked(self):
        """Called when the checkbox is clicked.

        Calls the parent checkbox_clicked method and logs the checkbox which
        was clicked.
        """
        self.logger.debug("Checkbox clicked : %s", self.name)

        self.parent.checkbox_clicked(self.name)


class PYAFTabWidget(QtWidgets.QTabWidget):
    """Tabs whose minimum height includes the padding of their pane (style
    sheets): Qt does not count it, and the tabs could be made shorter than
    their pages, which are then squeezed (boxes cut at the bottom)."""

    def minimumSizeHint(self):
        hint = super().minimumSizeHint()
        stack = self.findChild(QtWidgets.QStackedWidget,
                               options=QtCore.Qt.FindDirectChildrenOnly)
        if stack is not None and stack.y() > 0:
            # Above the pages: the tab bar, then the padding of the pane,
            # also below them (the pages lag behind the tabs while they are
            # resized: not their bottom)
            padding = max(stack.y() - self.tabBar().height(), 0)
            around = stack.y() + padding
            hint.setHeight(max(hint.height(),
                               stack.minimumSizeHint().height() + around))
        return hint

    def resizeEvent(self, event):
        super().resizeEvent(event)
        # The minimum height is known once the pages are placed
        if not self._placed and \
                self.findChild(QtWidgets.QStackedWidget).y() > 0:
            self._placed = True
            self.updateGeometry()

    _placed = False


class PYAFComboBox(QtWidgets.QComboBox):
    """Reimplementation of the PyQT QComboBox.

    The difference here is that scrolling with the mouse through the list is
    disabled, because this is a little bugged under OS X. Sometimes you would
    scroll through the list without wanting to do it, which can be confusing.

    The activated signal is connected to the parent's list_updated method.
    """

    def __init__(self, parent, name):
        super().__init__()

        self.name = name
        self.parent = parent

        # Load the logger
        self.logger = logging.getLogger()

        if name is not None:
            self.activated.connect(self.list_updated)

        self.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToContents)
        # Same height as the buttons and the input fields
        self.setFixedHeight(control_height(self))

    def list_updated(self):
        """Catch the list updated signal, and trigger the parent call.

        Adds a log input for debugging.
        """
        self.logger.debug("List updated : %s", self.name)

        self.parent.list_updated(self.name)

    def wheelEvent(self, event):
        """Redefine wheelEvent. It will be disabled."""
        pass

    def fit_to_contents(self, margin=30):
        """Make the list wide enough for its longest item (and margin px
        for the arrow).

        The style sheets define a min-width, which overrides
        setMinimumWidth, so the width is set with a style sheet.
        """
        # Bold font: the widest text (bold in some style sheets)
        font = QtGui.QFont(self.font())
        font.setBold(True)
        metrics = QtGui.QFontMetrics(font)
        longest = max((metrics.horizontalAdvance(self.itemText(i))
                       for i in range(self.count())), default=0)
        self.setStyleSheet(
            "QComboBox { min-width: " + str(longest + margin) + "px; }")


class ToggleSwitch(QtWidgets.QCheckBox):
    """A checkbox drawn as an on/off switch."""

    # Height of the switch [px], twice as wide
    HEIGHT = 17

    def __init__(self, checked_color="#3b8eea", parent=None):
        super().__init__(parent)
        self.checked_color = QtGui.QColor(checked_color)
        self.setCursor(QtCore.Qt.PointingHandCursor)
        self.setFixedHeight(self.HEIGHT)

    def sizeHint(self):
        return QtCore.QSize(2 * self.HEIGHT + 6, self.HEIGHT)

    def hitButton(self, pos):
        # The whole widget is clickable
        return self.contentsRect().contains(pos)

    def paintEvent(self, event):
        rect = self.contentsRect()
        height = min(rect.height(), self.HEIGHT)
        width = min(rect.width(), 2 * height)
        radius = height / 2.0

        painter = QtGui.QPainter(self)
        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        painter.setPen(QtCore.Qt.NoPen)
        if not self.isEnabled():
            # Disabled: faded
            painter.setOpacity(0.4)

        # Bar
        bar = QtCore.QRectF(rect.x(), rect.y() + (rect.height() - height) / 2,
                            width, height)
        if self.isChecked():
            painter.setBrush(self.checked_color.lighter())
        else:
            painter.setBrush(QtGui.QColor(QtCore.Qt.gray))
        painter.drawRoundedRect(bar, radius, radius)

        # Handle
        if self.isChecked():
            painter.setBrush(self.checked_color)
            x_center = bar.right() - radius
        else:
            painter.setBrush(QtGui.QColor(QtCore.Qt.white))
            x_center = bar.left() + radius
        painter.drawEllipse(QtCore.QPointF(x_center, bar.center().y()),
                            radius - 2, radius - 2)
        painter.end()


class PYAFToggle(QtWidgets.QWidget):
    """Reimplementation of the PyQT Toggle.

    Will create a Toggle, connected to the parent's toggle_clicked method.
    """

    def __init__(self, parent, name, text, size=None):
        super().__init__()

        self.parent = parent
        self.name = name

        self.layout = QtWidgets.QHBoxLayout()
        self.layout.setContentsMargins(0, 0, 0, 0)
        self.layout.setSpacing(0)

        # Load the logger
        self.logger = logging.getLogger()

        if size is None:
            size = 100

        self.toggle = ToggleSwitch(checked_color="#3b8eea")
        self.toggle.setFixedWidth(2 * ToggleSwitch.HEIGHT + 6)
        self.toggle.clicked.connect(self.toggle_clicked)

        self.label = QtWidgets.QLabel()
        # Add label text plus some space between label and Toggle
        self.label.setText(text + "  ")

        self.layout.addWidget(self.label)
        self.layout.addWidget(self.toggle)
        self.setLayout(self.layout)
        # As high as the buttons, lists and fields: the rows of the boxes
        # are evenly spaced
        self.setFixedHeight(control_height(self.label))
        # Width of the label and the switch (like a checkbox)
        self.setSizePolicy(QtWidgets.QSizePolicy.Maximum,
                           QtWidgets.QSizePolicy.Fixed)

    def setText(self, text):
        """Changes the text of the label."""
        self.label.setText(text + "  ")

    def isChecked(self):
        """State of the toggle."""
        return self.toggle.isChecked()

    def setChecked(self, value):
        """Changes the state of the toggle (without calling the parent)."""
        self.toggle.setChecked(value)

    def toggle_clicked(self):
        """Called when the toggle is clicked.

        Calls the parent toggle_clicked method (or checkbox_clicked, the
        toggles replacing checkboxes) and logs the toggle which was clicked.
        """
        self.logger.debug("Toggle clicked : %s", self.name)

        if hasattr(self.parent, "toggle_clicked"):
            self.parent.toggle_clicked(self.name)
        else:
            self.parent.checkbox_clicked(self.name)


class ClearWidgetsFromLayout:
    """This class lets you remove all widgets from a layout."""

    def __init__(self, layout):
        while layout.count() > 0:
            item = layout.takeAt(0)
            if not item:
                continue
            widget = item.widget()
            if widget:
                widget.deleteLater()


def disable_combobox_item(combobox, position):
    """Function used to disable a row in a qcombobox."""
    # http://theworldwideinternet.blogspot.fr/
    # 2011/01/disabling-qcombobox-items.html

    index = combobox.model().index(position, 0)
    combobox.model().setData(index, 0, QtCore.Qt.UserRole - 1)


def enable_combobox_item(combobox, position):
    """Function used to enable a row in a qcombobox."""
    index = combobox.model().index(position, 0)
    combobox.model().setData(index, 1 | 32, QtCore.Qt.UserRole - 1)


MAX_LISTED = 10


def screen_scroll_area(layout, fraction=0.6):
    """Scroll area with the layout (a list of fields, one per replicate...):
    as tall as its contents, at most a fraction of the height of the screen
    (the window grew taller than the screen with many rows)."""
    layout.setContentsMargins(0, 0, 0, 0)
    inner = QtWidgets.QWidget()
    inner.setLayout(layout)
    area = QtWidgets.QScrollArea()
    area.setWidgetResizable(True)
    area.setFrameShape(QtWidgets.QFrame.NoFrame)
    area.setWidget(inner)
    screen = QtGui.QGuiApplication.screenAt(QtGui.QCursor.pos()) or \
        QtGui.QGuiApplication.primaryScreen()
    limit = int(screen.availableGeometry().height() * fraction)
    hint = inner.sizeHint()
    area.setMinimumHeight(min(hint.height(), limit))
    # Room for the scrollbar when the list is cut
    bar = area.verticalScrollBar().sizeHint().width() \
        if hint.height() > limit else 0
    area.setMinimumWidth(hint.width() + bar)
    return area


def limited_list(items, name, limit=MAX_LISTED):
    """The first items of a list of a message (files, settings...) and a
    last one "... and n other <name>s": the message boxes grew taller than
    the screen with many files. Returns the shown items and the whole list
    as text for the "Show Details..." button of the box (None when all the
    items are shown)."""
    items = [str(item) for item in items]
    # No "... and 1 other": the item takes the same room
    if len(items) <= limit + 1:
        return items, None
    others = len(items) - limit
    shown = items[:limit] + ["... and %d other %s%s" % (
        others, name, "s" if others > 1 else "")]
    return shown, "\n".join(re.sub(r"<[^>]+>", "", item) for item in items)


def show_success(parent, text, details=None, warning=False, more=None):
    """Message box for an operation completed successfully, with a green
    check mark, or a warning sign if something needs the attention of the
    user (explained in the details). more: text of the "Show Details..."
    button (the whole list of a long message, see limited_list)."""
    # Imported here to avoid a circular import
    from ..gui_styles.theme_handler import get_icons_path

    msg = QtWidgets.QMessageBox(parent)
    msg.setWindowTitle("pyAF")
    msg.setText("<b>" + text + "</b>")
    if details:
        msg.setInformativeText(no_wrap_items(details))
    name = "warning.svg" if warning else "success.svg"
    icon = QtGui.QIcon(os.path.join(get_icons_path(), name))
    msg.setIconPixmap(icon.pixmap(48, 48))
    msg.setStandardButtons(QtWidgets.QMessageBox.Ok)
    if more:
        msg.setDetailedText(more)
    msg.exec_()


def no_wrap_items(details):
    """The items of the lists of a message (a file name and its result)
    on one row: the message box takes their width when it sizes itself
    (within its limits, about 1000 px)."""
    return re.sub(r"<li>", '<li style="white-space:pre">', details)


def small_size(size):
    """Point size of a small text: at most the size of the default font of
    the system (13 points on macOS, 9 on Windows, usually 10 or 11 on Linux):
    a fixed size is larger than the other texts on some systems."""
    default = QtWidgets.QApplication.font().pointSize()
    if default <= 0:
        return size
    # On Linux, one point less: the default font looks larger
    if sys.platform.startswith("linux"):
        default -= 1
    return min(size, default)


def font_of_size(size):
    """The default font of the application, with the given point size (at
    most its default size)."""
    font = QtGui.QFont()
    font.setPointSize(small_size(size))
    return font
