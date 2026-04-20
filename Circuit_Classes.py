# region imports
from X2Q2_SP24 import doPlot, simulate
from PyQt5 import QtWidgets as qtw
from PyQt5 import QtGui as qtg
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg
from matplotlib.backends.backend_qt5agg import NavigationToolbar2QT
from matplotlib.figure import Figure
# endregion

# region RLC circuit classes (MVC)
class circuitModel():
    def __init__(self):
        self.nodes = []
        self.resistors = []
        self.capacitors = []
        self.inductors = []
        self.voltageSources = []
        self.wires = []


class circuitView():
    def __init__(self, dw=None):
        if dw is not None:
            self.setDisplayWidgets(dw)
            self.setupImageLabel()
            self.setupPlot()

    def setDisplayWidgets(self, dw=None):
        if dw is not None:
            self.layout_VertMain, self.layout_VertInput, self.form = dw

    def setupImageLabel(self):
        """
        Displays picture of circuit from Circuit1.png in a label widget
        """
        self.pixMap = qtg.QPixmap()
        self.pixMap.load("Circuit1.png")
        self.image_label = qtw.QLabel()
        self.image_label.setPixmap(self.pixMap)
        self.layout_VertInput.addWidget(self.image_label)

    def setupPlot(self):
        """
        Create the figure, canvas, axes and toolbar objects and place them on GUI
        """
        self.figure = Figure(figsize=(8, 8), tight_layout=True, frameon=True, facecolor='none')
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.ax = self.figure.add_subplot()
        self.toolbar = NavigationToolbar2QT(self.canvas, self.form)
        self.layout_VertMain.addWidget(self.toolbar)
        self.layout_VertMain.addWidget(self.canvas)

    def doPlot(self, args):
        self.canvas.figure.clear()
        self.ax = self.figure.add_subplot()
        doPlot(args, ax=self.ax)
        self.canvas.draw()


class circuitController():
    def __init__(self, args):
        """
        This is the class for a circuitController.  It has a model and view for the circuit.
        :param args: a tuple with input widgets and display widgets
        """
        self.inputWidgets, self.displayWidgets = args

        # unpack the input widgets
        (
            self.le_Inductance,
            self.le_Resistance,
            self.le_Capacitence,
            self.le_Amplitude,
            self.le_Freq,
            self.le_Phase,
            self.le_simTime,
            self.le_simPts
        ) = self.inputWidgets

        self.Model = circuitModel()
        self.View = circuitView(dw=self.displayWidgets)

    def calculate(self):
        """
        Simulates the circuit and updates the GUI plot.
        """
        L = float(self.le_Inductance.text())
        R = float(self.le_Resistance.text())
        C = float(self.le_Capacitence.text())
        A = float(self.le_Amplitude.text())
        f = float(self.le_Freq.text())
        p = float(self.le_Phase.text())
        t = float(self.le_simTime.text())
        pts = float(self.le_simPts.text())

        I = simulate(L=L, R=R, C=C, A=A, f=f, p=p, t=t, pts=pts)
        self.View.doPlot((R, I.t, I))

# endregion