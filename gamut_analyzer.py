"""
CIE 1931 Color Gamut Analyzer - PyQt6
安裝依賴: pip install PyQt6 matplotlib numpy
執行: python gamut_analyzer.py
"""

import os, sys
import numpy as np

from PyQt6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QLabel, QLineEdit, QPushButton, QButtonGroup, QRadioButton,
    QGroupBox, QGridLayout, QFrame, QSizePolicy, QFileDialog, QMessageBox
)
from PyQt6.QtCore import Qt, QSize
from PyQt6.QtGui import QColor, QPalette, QIcon

import matplotlib
matplotlib.use("QtAgg")   # matplotlib ≥ 3.5 統一 backend，自動偵測 PyQt6
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure
from matplotlib.patches import Polygon as MplPolygon
from matplotlib.path import Path as MplPath

# ─── Install ─────────────────────────────────────────────
def resource_path(relative_path):
    """PyInstaller 打包後資源路徑處理"""
    if hasattr(sys, '_MEIPASS'):
        return os.path.join(sys._MEIPASS, relative_path)
    return os.path.join(os.path.dirname(__file__), relative_path)

# ── 色域標準定義 ──────────────────────────────────────────
GAMUTS = {
    "sRGB": {
        "coords": [(0.640, 0.330), (0.300, 0.600), (0.150, 0.060)],
        "color":  "#00e87a",
        "linestyle": "--",
    },
    "DCI-P3": {
        "coords": [(0.680, 0.320), (0.265, 0.690), (0.150, 0.060)],
        "color":  "#38bdf8",
        "linestyle": "--",
    },
    "BT.2020": {
        "coords": [(0.708, 0.292), (0.170, 0.797), (0.131, 0.046)],
        "color":  "#fb923c",
        "linestyle": "--",
    },
}

D65 = (0.3127, 0.3290)

# CIE 1931 2° 標準觀測者光譜軌跡 (380-700nm, 5nm steps + 封閉)
SPECTRAL_LOCUS = np.array([
    [0.1741,0.0050],[0.1740,0.0050],[0.1738,0.0049],[0.1736,0.0049],
    [0.1733,0.0048],[0.1730,0.0048],[0.1726,0.0048],[0.1721,0.0048],
    [0.1714,0.0051],[0.1703,0.0058],[0.1689,0.0069],[0.1669,0.0086],
    [0.1644,0.0109],[0.1611,0.0138],[0.1566,0.0177],[0.1510,0.0227],
    [0.1440,0.0297],[0.1355,0.0399],[0.1241,0.0578],[0.1096,0.0868],
    [0.0913,0.1327],[0.0687,0.2007],[0.0454,0.2950],[0.0235,0.4127],
    [0.0082,0.5384],[0.0039,0.6548],[0.0139,0.7502],[0.0389,0.8120],
    [0.0743,0.8338],[0.1142,0.8262],[0.1547,0.8059],[0.1929,0.7816],
    [0.2296,0.7543],[0.2658,0.7243],[0.3016,0.6923],[0.3373,0.6589],
    [0.3731,0.6245],[0.4087,0.5896],[0.4441,0.5547],[0.4788,0.5202],
    [0.5125,0.4866],[0.5448,0.4544],[0.5752,0.4242],[0.6029,0.3965],
    [0.6270,0.3725],[0.6482,0.3514],[0.6658,0.3340],[0.6801,0.3197],
    [0.6915,0.3083],[0.7006,0.2993],[0.7079,0.2920],[0.7140,0.2859],
    [0.7190,0.2809],[0.7230,0.2770],[0.7260,0.2740],[0.7283,0.2717],
    [0.7300,0.2700],[0.7311,0.2689],[0.7320,0.2680],[0.7327,0.2673],
    [0.7334,0.2666],[0.7340,0.2660],[0.7344,0.2656],[0.7347,0.2653],
    [0.1741,0.0050],
])

# ── 幾何計算 ──────────────────────────────────────────────
def poly_area(pts):
    pts = np.array(pts)
    x, y = pts[:, 0], pts[:, 1]
    return 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def sutherland_hodgman(subject, clip_poly):
    def inside(p, a, b):
        return (b[0]-a[0])*(p[1]-a[1]) - (b[1]-a[1])*(p[0]-a[0]) >= 0

    def intersect(p1, p2, p3, p4):
        d1 = (p2[0]-p1[0], p2[1]-p1[1])
        d2 = (p4[0]-p3[0], p4[1]-p3[1])
        denom = d1[0]*d2[1] - d1[1]*d2[0]
        if abs(denom) < 1e-12:
            return p1
        t = ((p3[0]-p1[0])*d2[1] - (p3[1]-p1[1])*d2[0]) / denom
        return (p1[0]+t*d1[0], p1[1]+t*d1[1])

    output = list(subject)
    for i in range(len(clip_poly)):
        if not output:
            break
        a, b = clip_poly[i], clip_poly[(i+1) % len(clip_poly)]
        inp = output[:]
        output = []
        for j in range(len(inp)):
            cur, prev = inp[j], inp[j-1]
            if inside(cur, a, b):
                if not inside(prev, a, b):
                    output.append(intersect(prev, cur, a, b))
                output.append(cur)
            elif inside(prev, a, b):
                output.append(intersect(prev, cur, a, b))
    return output


def intersection_area(p1, p2):
    result = sutherland_hodgman(p1, p2)
    return poly_area(result) if result else 0.0


# ── Matplotlib Canvas ─────────────────────────────────────
class CIECanvas(FigureCanvas):
    def __init__(self, parent=None):
        self._theme = THEMES["dark"]
        self.fig = Figure(figsize=(6, 5.5), facecolor=self._theme["PLOT_FIG"])
        self.ax  = self.fig.add_subplot(111)
        super().__init__(self.fig)
        self.setParent(parent)
        # PyQt6: QSizePolicy.Policy 列舉
        self.setSizePolicy(
            QSizePolicy.Policy.Expanding,
            QSizePolicy.Policy.Expanding,
        )
        self._last_plot_args = None
        self._draw_base()

    def set_theme(self, theme: dict):
        self._theme = theme
        self.fig.patch.set_facecolor(theme["PLOT_FIG"])
        # if a gamut was already plotted, re-plot with new theme
        if self._last_plot_args:
            self.plot_gamuts(*self._last_plot_args)
        else:
            self._draw_base()
            self.fig.canvas.draw_idle()

    @staticmethod
    def _build_cie_image(res=500):
        """
        xy 網格 → sRGB RGBA 圖。
        修正重點：
        1. 使用完整光譜軌跡做 contains_points，邊界準確
        2. xy → XYZ → linear sRGB → gamma，不做最大值正規化
           （正規化會破壞藍紫/紅紫區域的色相）
        3. 對 out-of-gamut 像素做 desaturate（壓比例），保留色相
        """
        locus_path = MplPath(SPECTRAL_LOCUS)
        xs = np.linspace(0.0, 0.82, res)
        ys = np.linspace(0.0, 0.92, res)
        xv, yv = np.meshgrid(xs, ys)

        pts    = np.column_stack([xv.ravel(), yv.ravel()])
        inside = locus_path.contains_points(pts).reshape(res, res)

        # xy → XYZ (Y=1，代表最大亮度)
        safe_y = np.where(yv > 1e-9, yv, 1e-9)
        Y = np.ones_like(xv)
        X = xv / safe_y
        Z = (1.0 - xv - yv) / safe_y

        # XYZ → linear sRGB (IEC 61966-2-1, D65)
        M = np.array([
            [ 3.2406254773200533, -1.5372079722103187, -0.4986285986982479],
            [-0.9689307147293197,  1.8757560608852415,  0.0415560175304878],
            [ 0.0557101204011167, -0.2040211505529070,  1.0569959422543882],
        ])
        xyz     = np.stack([X, Y, Z], axis=-1)          # (res,res,3)
        rgb_lin = xyz @ M.T                              # (res,res,3)

        # out-of-gamut 壓縮：沿白點方向縮放，保色相
        # 找每個像素最大超出比例
        max_neg = np.abs(np.minimum(rgb_lin, 0)).max(axis=-1, keepdims=True)
        max_pos = np.maximum(rgb_lin.max(axis=-1, keepdims=True), 1e-9)
        # 縮放使負值歸零同時保色相
        scale   = max_pos / (max_pos + max_neg + 1e-12)
        # 白點對應的 linear sRGB = (1,1,1)，D65 在 xy=(0.3127,0.3290)
        # 用簡單 clip-then-rescale（業界常用 relative colorimetric）
        rgb_lin = np.clip(rgb_lin, 0, None)
        # 再正規化使最亮通道 = 1（只在馬蹄形內才做，保留色相方向）
        maxv = rgb_lin.max(axis=-1, keepdims=True)
        rgb_lin = np.where(maxv > 1e-9, rgb_lin / maxv, rgb_lin)

        # sRGB gamma (IEC 61966-2-1)
        rgb = np.where(
            rgb_lin <= 0.0031308,
            12.92 * rgb_lin,
            1.055 * np.power(np.maximum(rgb_lin, 0), 1.0 / 2.4) - 0.055,
        )
        rgb = np.clip(rgb, 0.0, 1.0)

        # 增加飽和度（視覺補償，馬蹄形中心偏白）
        white  = rgb.mean(axis=-1, keepdims=True)
        rgb    = np.clip(white + 1.35 * (rgb - white), 0.0, 1.0)

        alpha = np.where(inside, 0.90, 0.0)[..., np.newaxis]
        return np.concatenate([rgb, alpha], axis=-1), [xs[0], xs[-1], ys[0], ys[-1]]

    def _draw_base(self):
        t  = self._theme
        ax = self.ax
        ax.set_facecolor(t["PLOT_BG"])
        self.fig.patch.set_facecolor(t["PLOT_FIG"])

        img, extent = self._build_cie_image()
        ax.imshow(img, extent=extent, origin="lower",
                  aspect="auto", interpolation="bilinear", zorder=1)

        ax.plot(SPECTRAL_LOCUS[:, 0], SPECTRAL_LOCUS[:, 1],
                color=t["LOCUS_CLR"], linewidth=0.8, alpha=0.5, zorder=2)

        ax.set_xticks(np.arange(0, 0.9, 0.1))
        ax.set_yticks(np.arange(0, 0.9, 0.1))
        ax.grid(True, color=t["GRID_CLR"], linewidth=0.3,
                linestyle="-", alpha=0.15, zorder=3)
        ax.tick_params(colors=t["TICK_CLR"], labelsize=7)
        for spine in ax.spines.values():
            spine.set_edgecolor(t["SPINE_CLR"])

        ax.plot(*D65, marker="+", color=t["D65_CLR"], markersize=10,
                markeredgewidth=1.5, zorder=10, label="D65")

        ax.set_xlim(-0.02, 0.82)
        ax.set_ylim(-0.02, 0.92)
        ax.set_xlabel("CIE x", color=t["LABEL_CLR"], fontsize=8)
        ax.set_ylabel("CIE y", color=t["LABEL_CLR"], fontsize=8)
        ax.set_title("CIE 1931 Chromaticity Diagram",
                     color=t["LABEL_CLR"], fontsize=10, pad=10)

    def plot_gamuts(self, native_coords, target_key, coverage, volume):
        self._last_plot_args = (native_coords, target_key, coverage, volume)
        t  = self._theme
        self.ax.clear()
        self._draw_base()
        ax = self.ax
        g  = GAMUTS[target_key]

        # 目標色域
        t_closed = g["coords"] + [g["coords"][0]]
        ax.add_patch(MplPolygon(g["coords"], closed=True,
                                facecolor=g["color"] + "18", edgecolor="none"))
        ax.plot([p[0] for p in t_closed], [p[1] for p in t_closed],
                color=g["color"], linewidth=1.8,
                linestyle=g["linestyle"], label=f'{target_key} (ref)', zorder=6)
        for (px, py), vc in zip(g["coords"], ["#ff3333", "#33ff55", "#3366ff"]):
            ax.plot(px, py, "o", color=vc, markersize=6,
                    markeredgecolor=g["color"], markeredgewidth=1.2, zorder=8)

        # Native 色域
        n_closed = native_coords + [native_coords[0]]
        ax.add_patch(MplPolygon(native_coords, closed=True,
                                facecolor="#ff445510", edgecolor="none"))
        ax.plot([p[0] for p in n_closed], [p[1] for p in n_closed],
                color=t["NATIVE_LN"], linewidth=1.8, linestyle="-",
                alpha=0.6, label="Native Panel", zorder=7)

        for (px, py), vc, vl in zip(
            native_coords,
            ["#ff3333", "#33ff55", "#3366ff"],
            ["R", "G", "B"],
        ):
            ax.plot(px, py, "o", color=vc, markersize=8,
                    markeredgecolor="white", markeredgewidth=0.8, zorder=9)
            ax.annotate(vl, (px, py), textcoords="offset points",
                        xytext=(6, 4), fontsize=8, color=vc,
                        fontweight="bold", zorder=10)

        ax.plot(*D65, marker="+", color=t["D65_CLR"], markersize=10,
                markeredgewidth=1.5, zorder=10)

        ax.text(
            0.98, 0.97,
            f"Coverage  {coverage:.1f}%\nVolume    {volume:.1f}%",
            transform=ax.transAxes, fontsize=9,
            va="top", ha="right", fontfamily="monospace", color=t["STATS_FG"],
            bbox=dict(boxstyle="round,pad=0.5", facecolor=t["STATS_BOX"],
                      edgecolor=t["STATS_EDG"], alpha=0.92),
        )
        ax.legend(loc="lower right", fontsize=8,
                  facecolor=t["LEG_FC"], edgecolor=t["LEG_EC"],
                  labelcolor=t["LEG_LC"])
        self.fig.canvas.draw_idle()

# ── Theme 定義 ────────────────────────────────────────────
THEMES = {
    "dark": {
        "BG":       "#07090f",
        "PANEL_BG": "#0c1220",
        "BORDER":   "#1a2840",
        "TEXT":     "#ffffff",
        "ACCENT":   "#38bdf8",
        "INPUT_FG": "#88ccff",
        "STAT_FG":  "#ffffff",
        "PLOT_BG":  "#07090f",
        "PLOT_FIG": "#070d18",
        "GRID_CLR": "white",
        "TICK_CLR": "white",
        "SPINE_CLR":"#0e1e30",
        "LABEL_CLR":"white",
        "LOCUS_CLR":"white",
        "D65_CLR":  "white",
        "STATS_FG": "#c8e8ff",
        "STATS_BOX":"#0a1828",
        "STATS_EDG":"#1a3a5a",
        "LEG_FC":   "#0a1828",
        "LEG_EC":   "#1a3a5a",
        "LEG_LC":   "#88aacc",
        "BTN_HOVER":"#1a3a5a",
        "BTN_PRESS":"#0f2840",
        "NATIVE_LN":"white",
    },
    "light": {
        "BG":       "#f0f2f5",
        "PANEL_BG": "#ffffff",
        "BORDER":   "#c8d4e0",
        "TEXT":     "#1a2030",
        "ACCENT":   "#0077cc",
        "INPUT_FG": "#0055aa",
        "STAT_FG":  "#1a2030",
        "PLOT_BG":  "#f8f9fb",
        "PLOT_FIG": "#f0f2f5",
        "GRID_CLR": "#aaaaaa",
        "TICK_CLR": "#444444",
        "SPINE_CLR":"#cccccc",
        "LABEL_CLR":"#333333",
        "LOCUS_CLR":"#333333",
        "D65_CLR":  "#222222",
        "STATS_FG": "#1a2030",
        "STATS_BOX":"#ffffffcc",
        "STATS_EDG":"#aabbcc",
        "LEG_FC":   "#ffffff",
        "LEG_EC":   "#aabbcc",
        "LEG_LC":   "#334455",
        "BTN_HOVER":"#ddeeff",
        "BTN_PRESS":"#c8e0f8",
        "NATIVE_LN":"#222222",
    },
}

# ── 主視窗 ────────────────────────────────────────────────
class GamutAnalyzer(QMainWindow):

    def __init__(self):
        super().__init__()
        self._is_dark = True
        self.setWindowIcon(QIcon(resource_path("Ilitek_256x256.ico")))
        self.setWindowTitle("Ilitek Color Gamut Analyzer — CIE 1931")
        self.setMinimumSize(QSize(980, 640))
        self._build_ui()
        self._apply_theme()

    @property
    def T(self):
        return THEMES["dark"] if self._is_dark else THEMES["light"]

    def _apply_theme(self):
        t = self.T
        CR  = QPalette.ColorRole
        pal = QPalette()
        pal.setColor(CR.Window,     QColor(t["BG"]))
        pal.setColor(CR.WindowText, QColor(t["TEXT"]))
        pal.setColor(CR.Base,       QColor(t["PANEL_BG"]))
        pal.setColor(CR.Text,       QColor(t["TEXT"]))
        pal.setColor(CR.Button,     QColor(t["PANEL_BG"]))
        pal.setColor(CR.ButtonText, QColor(t["TEXT"]))
        self.setPalette(pal)
        self.setStyleSheet(f"""
            QMainWindow, QWidget {{
                background: {t["BG"]};
                color: {t["TEXT"]};
                font-family: 'Consolas', 'Courier New', monospace;
            }}
            QGroupBox {{
                border: 1px solid {t["BORDER"]};
                border-radius: 6px;
                margin-top: 10px;
                padding-top: 8px;
                font-size: 10px;
                color: {t["TEXT"]};
                letter-spacing: 1px;
            }}
            QGroupBox::title {{
                subcontrol-origin: margin;
                subcontrol-position: top left;
                padding: 0 6px;
                color: {t["TEXT"]};
            }}
            QLineEdit {{
                background: {t["PANEL_BG"]};
                border: 1px solid {t["BORDER"]};
                border-radius: 4px;
                padding: 4px 8px;
                color: {t["INPUT_FG"]};
                font-family: 'Consolas', monospace;
                font-size: 12px;
            }}
            QLineEdit:focus {{ border: 1px solid {t["ACCENT"]}; }}
            QLabel          {{ color: {t["TEXT"]}; }}
            QRadioButton {{
                color: {t["TEXT"]};
                font-size: 11px;
                spacing: 8px;
            }}
            QRadioButton::indicator {{
                width: 14px; height: 14px;
                border-radius: 7px;
                border: 2px solid {t["BORDER"]};
                background: {t["PANEL_BG"]};
            }}
            QRadioButton::indicator:checked {{
                background: {t["ACCENT"]};
                border: 2px solid {t["ACCENT"]};
            }}
            QPushButton#analyzeBtn {{
                background: {t["PANEL_BG"]};
                border: 1px solid {t["ACCENT"]};
                border-radius: 5px;
                color: {t["ACCENT"]};
                font-size: 12px;
                letter-spacing: 2px;
                padding: 10px 0;
            }}
            QPushButton#analyzeBtn:hover   {{ background: {t["BTN_HOVER"]}; }}
            QPushButton#analyzeBtn:pressed {{ background: {t["BTN_PRESS"]}; }}
            QPushButton#themeBtn {{
                background: {t["PANEL_BG"]};
                border: 1px solid {t["BORDER"]};
                border-radius: 5px;
                color: {t["TEXT"]};
                font-size: 11px;
                padding: 6px 0;
            }}
            QPushButton#themeBtn:hover {{ background: {t["BTN_HOVER"]}; }}
            QPushButton#saveBtn {{
                background: {t["PANEL_BG"]};
                border: 1px solid #22c55e;
                border-radius: 5px;
                color: #22c55e;
                font-size: 11px;
                padding: 6px 0;
            }}
            QPushButton#saveBtn:hover   {{ background: {t["BTN_HOVER"]}; }}
            QPushButton#saveBtn:pressed {{ background: {t["BTN_PRESS"]}; }}
            QPushButton#saveBtn:disabled {{
                border-color: {t["BORDER"]};
                color: {t["BORDER"]};
            }}
            QFrame#statCard {{
                background: {t["PANEL_BG"]};
                border: 1px solid {t["BORDER"]};
                border-radius: 6px;
            }}
        """)

        # Update stat card title labels
        for _, t_lbl, _ in [self.stat_coverage, self.stat_volume]:
            t_lbl.setStyleSheet(f"color:{self.T['TEXT']};font-size:9px;letter-spacing:1px;")

        # Update x/y labels
        for xl, yl in self._xy_labels:
            xl.setStyleSheet(f"color:{self.T['TEXT']};font-size:9px;")
            yl.setStyleSheet(f"color:{self.T['TEXT']};font-size:9px;")

        # Update theme toggle button label
        self.theme_btn.setText("☀  Light Mode" if self._is_dark else "🌙  Dark Mode")

        # Redraw matplotlib with new theme
        self.canvas.set_theme(self.T)
        self.canvas._draw_base()
        self.canvas.fig.canvas.draw_idle()

    def _toggle_theme(self):
        self._is_dark = not self._is_dark
        self._apply_theme()

    def _build_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        root = QHBoxLayout(central)
        root.setContentsMargins(16, 16, 16, 16)
        root.setSpacing(16)

        # ── 左側面板 ──────────────────────────────────────
        left = QWidget()
        left.setFixedWidth(280)
        lv = QVBoxLayout(left)
        lv.setContentsMargins(0, 0, 0, 0)
        lv.setSpacing(14)

        # Native 輸入
        native_box = QGroupBox("NATIVE PANEL PRIMARIES")
        ng = QGridLayout(native_box)
        ng.setSpacing(6)
        labels     = ["Red Primary", "Green Primary", "Blue Primary"]
        defaults   = [("0.691","0.299"), ("0.222","0.726"), ("0.153","0.102")]
        dot_colors = ["#ff4455", "#44cc66", "#4488ff"]
        self.inputs = []
        self._xy_labels = []

        for row, (lbl, (dx, dy), dc) in enumerate(zip(labels, defaults, dot_colors)):
            dot = QLabel("●")
            dot.setStyleSheet(f"color:{dc};font-size:10px;")
            ng.addWidget(dot,         row*2,   0, 1, 1)
            ng.addWidget(QLabel(lbl), row*2,   1, 1, 4)

            # PyQt6: Qt.AlignmentFlag 列舉
            xl = QLabel("x")
            xl.setAlignment(Qt.AlignmentFlag.AlignCenter)
            xl.setStyleSheet("color:#ffffff;font-size:9px;")
            yl = QLabel("y")
            yl.setAlignment(Qt.AlignmentFlag.AlignCenter)
            yl.setStyleSheet("color:#ffffff;font-size:9px;")

            xe = QLineEdit(dx); xe.setMaximumWidth(80)
            ye = QLineEdit(dy); ye.setMaximumWidth(80)

            ng.addWidget(xl, row*2+1, 0, 1, 1)
            ng.addWidget(xe, row*2+1, 1, 1, 2)
            ng.addWidget(yl, row*2+1, 3, 1, 1)
            ng.addWidget(ye, row*2+1, 4, 1, 2)
            self.inputs.append((xe, ye))
            self._xy_labels.append((xl, yl))
        lv.addWidget(native_box)

        # 參考色域
        ref_box = QGroupBox("REFERENCE GAMUT")
        rv = QVBoxLayout(ref_box)
        rv.setSpacing(4)
        self.radio_group = QButtonGroup(self)
        self.radios = {}
        for key, g in GAMUTS.items():
            rb = QRadioButton(f"  {key}")
            rb.setStyleSheet(f"""
                QRadioButton {{ color: {g['color']}; font-size: 12px; }}
                QRadioButton::indicator:checked {{
                    background: {g['color']};
                    border: 2px solid {g['color']};
                }}
            """)
            coords = g["coords"]
            rb.setToolTip(
                f"R({coords[0][0]:.3f},{coords[0][1]:.3f})  "
                f"G({coords[1][0]:.3f},{coords[1][1]:.3f})  "
                f"B({coords[2][0]:.3f},{coords[2][1]:.3f})"
            )
            self.radio_group.addButton(rb)
            self.radios[key] = rb
            rv.addWidget(rb)
        self.radios["DCI-P3"].setChecked(True)
        lv.addWidget(ref_box)

        # 分析按鈕
        self.btn = QPushButton("▶  ANALYZE GAMUT")
        self.btn.setObjectName("analyzeBtn")
        self.btn.clicked.connect(self._analyze)
        lv.addWidget(self.btn)

        # 統計卡片
        self.stat_coverage = self._make_stat_card("DCI-P3 Coverage", "—", "#00e87a")
        self.stat_volume   = self._make_stat_card("DCI-P3 Volume",   "—", "#fb923c")
        lv.addWidget(self.stat_coverage[0])
        lv.addWidget(self.stat_volume[0])

        # Save image button
        self.save_btn = QPushButton("💾  Save Image")
        self.save_btn.setObjectName("saveBtn")
        self.save_btn.setEnabled(False)
        self.save_btn.clicked.connect(self._save_image)
        lv.addWidget(self.save_btn)

        # Theme toggle button
        self.theme_btn = QPushButton("☀  Light Mode")
        self.theme_btn.setObjectName("themeBtn")
        self.theme_btn.clicked.connect(self._toggle_theme)
        lv.addWidget(self.theme_btn)
        
        lv.addStretch()
        root.addWidget(left)

        # ── 右側：CIE 圖 ──────────────────────────────────
        self.canvas = CIECanvas()
        root.addWidget(self.canvas, stretch=1)

    def _make_stat_card(self, title, value, color):
        card = QFrame()
        card.setObjectName("statCard")
        cv = QVBoxLayout(card)
        cv.setContentsMargins(12, 8, 12, 8)
        cv.setSpacing(2)
        t_lbl = QLabel(title)
        t_lbl.setStyleSheet("color:#ffffff;font-size:9px;letter-spacing:1px;")
        v_lbl = QLabel(value)
        v_lbl.setStyleSheet(f"color:{color};font-size:22px;font-weight:700;")
        cv.addWidget(t_lbl)
        cv.addWidget(v_lbl)
        return card, t_lbl, v_lbl

    def _apply_palette(self):
        pass  # kept for compatibility, use _apply_theme instead

    def _analyze(self):
        try:
            native = []
            for xe, ye in self.inputs:
                x, y = float(xe.text()), float(ye.text())
                assert 0 <= x <= 1 and 0 <= y <= 1
                native.append((x, y))
        except Exception:
            self.btn.setText("⚠  Invalid coordinates")
            return

        target_key = next(k for k, rb in self.radios.items() if rb.isChecked())
        g = GAMUTS[target_key]

        area_n   = poly_area(native)
        area_t   = poly_area(g["coords"])
        inter    = intersection_area(native, g["coords"])
        coverage = inter  / area_t * 100
        volume   = area_n / area_t * 100

        self.stat_coverage[1].setText(f"{target_key} Coverage")
        self.stat_coverage[2].setText(f"{coverage:.1f}%")
        self.stat_volume[1].setText(f"{target_key} Volume")
        self.stat_volume[2].setText(f"{volume:.1f}%")

        self.canvas.plot_gamuts(native, target_key, coverage, volume)
        self.btn.setText("▶  ANALYZE GAMUT")
        self.save_btn.setEnabled(True)


    def _save_image(self):
        """開啟檔案對話框，儲存 CIE 圖為 PNG / JPEG"""
        filters = "PNG Image (*.png);;JPEG Image (*.jpg)"
        path, selected_filter = QFileDialog.getSaveFileName(
            self,
            "Save CIE Diagram",
            "gamut_analysis",
            filters,
        )
        if not path:
            return  # user cancelled

        # 確保副檔名正確
        ext_map = {"PNG Image (*.png)": ".png",
                   "JPEG Image (*.jpg)": ".jpg"}
        expected_ext = ext_map.get(selected_filter, ".png")
        if not path.lower().endswith(tuple(ext_map.values())):
            path += expected_ext

        try:
            dpi = 150 if path.endswith(".jpg") else 200
            self.canvas.fig.savefig(
                path,
                dpi=dpi,
                bbox_inches="tight",
                facecolor=self.canvas.fig.get_facecolor(),
            )
            QMessageBox.information(self, "Saved", f"Image saved to:\n{path}")
        except Exception as e:
            QMessageBox.critical(self, "Save Failed", str(e))


# ── Entry point ───────────────────────────────────────────
if __name__ == "__main__":
    app = QApplication(sys.argv)
    app.setStyle("Fusion")
    win = GamutAnalyzer()
    win.show()
    sys.exit(app.exec())
