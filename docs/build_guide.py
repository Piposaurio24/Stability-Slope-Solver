"""Build docs/Slope_Stability_Solver_project_guide.pdf, the project guide.

    python docs/build_guide.py

Needs reportlab and matplotlib (pip install -e ".[dev]"). Draws its two
figures into docs/figures/ first. Rerun it after each step: update the STAGES
list (step status, details, checkpoint notes) and anything in the sections that changed.
"""

from __future__ import annotations

import math
from datetime import date
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import inch
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (
    Image,
    KeepTogether,
    ListFlowable,
    ListItem,
    PageBreak,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)

from slope import Circle, load_model, slice_circle
from slope.inputs import FT_PER_M
from slope.plot import plot_cross_section

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "docs" / "Slope_Stability_Solver_project_guide.pdf"
FIG_DIR = ROOT / "docs" / "figures"
FIG_SLOPE = FIG_DIR / "guide_slope.png"
FIG_SLICE = FIG_DIR / "guide_slice.png"
FIG_ACADS = FIG_DIR / "guide_slices_acads_1c.png"
FIG_CONVERGENCE = FIG_DIR / "convergence.png"  # these three are drawn by docs/make_figures.py (step 13)
FIG_HERO = FIG_DIR / "cross_section_acads_1c.png"
FIG_CONTOURS = FIG_DIR / "fs_contours_acads_1c.png"
REPO = "https://github.com/Piposaurio24/Stability-Slope-Solver"

INK = colors.HexColor("#191919")
INK_2 = colors.HexColor("#666666")
RULE = colors.HexColor("#e7e7e7")
ACCENT = colors.HexColor("#257de0")
TINT = colors.HexColor("#f3f7fd")
PLANNED = colors.HexColor("#b5b5b5")


# --- figures ---------------------------------------------------------------


def _aspect(path: Path) -> float:
    """Height over width of an image file, to place it in the guide undistorted."""
    rows, cols = plt.imread(str(path)).shape[:2]
    return rows / cols


def _style_axes(ax) -> None:
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#999999")
    ax.tick_params(colors="#666666", labelsize=8)


def draw_slope_figure() -> None:
    """The step 3 example slope with a trial circle cut into slices by slope.slices."""
    model = load_model(ROOT / "examples" / "homogeneous_dry.yaml")
    sx, sy = model.surface[:, 0], model.surface[:, 1]

    # A trial circle through the toe (20, 0), centred above the slope face.
    xc, yc = 24.0, 48.0
    r = math.hypot(20 - xc, 0 - yc)
    slices = slice_circle(model, Circle(xc, yc, r), n_slices=10)
    x_in, x_out = slices.x_left[0], slices.x_right[-1]

    def circle_y(x):
        return yc - np.sqrt(r**2 - (x - xc) ** 2)

    fig, ax = plt.subplots(figsize=(7.4, 4.3), dpi=220)
    ax.fill_between(sx, sy, -12, color="#eee6d8", lw=0)
    xm = np.linspace(x_in, x_out, 200)
    ax.fill_between(xm, circle_y(xm), model.ground_elevation(xm), color="#d4e5fa", lw=0)

    edges = np.r_[slices.x_left, x_out]
    for x in edges[1:-1]:
        ax.plot([x, x], [circle_y(x), model.ground_elevation(x)], color="#257de0", lw=0.8)

    theta = np.linspace(0, 2 * np.pi, 400)
    ax.plot(xc + r * np.cos(theta), yc + r * np.sin(theta), color="#257de0", lw=0.6, ls=(0, (3, 3)), alpha=0.5)
    ax.plot(xm, circle_y(xm), color="#257de0", lw=1.8)
    ax.plot(sx, sy, color="#191919", lw=1.6)

    ax.plot([xc], [yc], "o", color="#191919", ms=3.5)
    ax.plot([xc, x_out], [yc, 20], color="#666666", lw=0.8)
    ax.text(xc - 1.5, yc + 1.5, "Centre", fontsize=8.5, color="#191919", ha="right")
    ax.text((xc + x_out) / 2 + 1.2, (yc + 20) / 2 + 1.0, "R", fontsize=9, color="#666666")

    ax.annotate(
        "Toe", (20, 0), (8, 6), fontsize=8.5, color="#191919", arrowprops=dict(arrowstyle="-", color="#999999", lw=0.7)
    )
    ax.annotate(
        "Crest",
        (60, 20),
        (68, 27),
        fontsize=8.5,
        color="#191919",
        arrowprops=dict(arrowstyle="-", color="#999999", lw=0.7),
    )
    ax.annotate(
        "Trial slip circle",
        (45, circle_y(45)),
        (58, 2),
        fontsize=8.5,
        color="#257de0",
        arrowprops=dict(arrowstyle="-", color="#257de0", lw=0.7),
    )
    xs5 = (edges[5] + edges[6]) / 2
    ax.annotate(
        "One slice",
        (xs5, (circle_y(xs5) + model.ground_elevation(xs5)) / 2),
        (64, 11),
        fontsize=8.5,
        color="#191919",
        arrowprops=dict(arrowstyle="-", color="#999999", lw=0.7),
    )
    ax.text(84, -8, "Silty clay\nγ = 120 pcf, c′ = 200 psf, φ′ = 20°", fontsize=8, color="#666666", ha="center")

    ax.set_xlim(0, 100)
    ax.set_ylim(-12, 56)
    ax.set_aspect("equal")
    ax.set_xlabel("x (ft)", fontsize=8.5, color="#666666")
    ax.set_ylabel("Elevation (ft)", fontsize=8.5, color="#666666")
    _style_axes(ax)
    fig.tight_layout()
    fig.savefig(FIG_SLOPE)
    plt.close(fig)


def draw_acads_figure() -> None:
    """ACADS 1(c) cut into slices on Slide's critical circle: the checkpoint 2 picture."""
    model = load_model(ROOT / "examples" / "acads_1c.yaml")
    circle = Circle(34.121 * FT_PER_M, 43.254 * FT_PER_M, 18.781 * FT_PER_M)
    fig, ax = plt.subplots(figsize=(8.2, 3.3), dpi=220)
    plot_cross_section(model, slice_circle(model, circle), ax=ax)
    ax.set_xlim(85, 200)  # the slope and its surroundings; the model runs from 66 to 230 ft
    ax.set_ylim(64, 146)
    for t in ax.texts:  # the "base" label sits at the model's right edge, outside this view
        t.set_visible(False)
    _style_axes(ax)
    fig.savefig(FIG_ACADS, bbox_inches="tight")
    plt.close(fig)


def draw_slice_figure() -> None:
    """Forces on one slice, as Spencer's method treats them."""
    fig, ax = plt.subplots(figsize=(5.0, 4.8), dpi=220)

    bl, br = np.array([0.0, 0.0]), np.array([4.0, 1.6])  # base: rises to the right at alpha
    tr, tl = np.array([4.0, 6.0]), np.array([0.0, 5.2])  # top: the ground surface
    ax.fill([bl[0], br[0], tr[0], tl[0]], [bl[1], br[1], tr[1], tl[1]], color="#d4e5fa", ec="#191919", lw=1.4)

    d = (br - bl) / np.linalg.norm(br - bl)  # along the base, up-slope
    n = np.array([-d[1], d[0]])  # normal to the base, into the slice

    def arrow(start, end, color="#191919", ls="-"):
        ax.annotate(
            "",
            end,
            start,
            arrowprops=dict(arrowstyle="-|>", color=color, lw=1.4, ls=ls, shrinkA=0, shrinkB=0, mutation_scale=11),
        )

    # Weight
    cen = np.array([2.0, 3.2])
    arrow(cen, cen + [0, -2.3])
    ax.text(cen[0] + 0.15, cen[1] - 1.2, "W", fontsize=15, style="italic")

    # Effective normal force and pore force on the base (both act normal to it)
    base = br - bl
    p_n = bl + 0.35 * base
    arrow(p_n - 1.7 * n, p_n)
    ax.text(*(p_n - 1.7 * n + [-0.45, -0.45]), "N′", fontsize=15, style="italic")
    p_u = bl + 0.6 * base
    arrow(p_u - 1.4 * n, p_u, color="#666666", ls=(0, (3, 2)))
    ax.text(*(p_u - 1.4 * n + [0.1, -0.4]), "u·l", fontsize=13, style="italic", color="#666666")

    # Mobilized shear, along the base resisting the slide (toward the crest)
    p_s = bl + 0.74 * base - 0.3 * n
    arrow(p_s, p_s + 1.0 * d)
    ax.text(*(p_s + 0.5 * d - 0.55 * n), "S", fontsize=15, style="italic")

    # Interslice forces, parallel, at angle theta
    th = math.radians(14)
    u_th = np.array([math.cos(th), math.sin(th)])
    pl = np.array([0.0, 2.4])
    arrow(pl - 1.9 * u_th, pl)
    ax.text(pl[0] - 2.2, pl[1] - 0.05, "Z", fontsize=15, style="italic")
    ax.text(pl[0] - 1.95, pl[1] - 0.2, "L", fontsize=10, style="italic")
    pr = np.array([4.0, 3.9])
    arrow(pr + 1.9 * u_th, pr)
    ax.text(pr[0] + 2.0, pr[1] + 0.35, "Z", fontsize=15, style="italic")
    ax.text(pr[0] + 2.25, pr[1] + 0.2, "R", fontsize=10, style="italic")
    ax.plot([pr[0], pr[0] + 1.6], [pr[1], pr[1]], color="#999999", lw=0.7, ls=(0, (2, 2)))
    a = np.linspace(0, th, 20)
    ax.plot(pr[0] + 1.25 * np.cos(a), pr[1] + 1.25 * np.sin(a), color="#999999", lw=0.7)
    ax.text(pr[0] + 1.35, pr[1] + 0.05, "θ", fontsize=13, color="#666666")

    # Base angle alpha
    ax.plot([-0.2, 1.4], [0, 0], color="#999999", lw=0.7, ls=(0, (2, 2)))
    a = np.linspace(0, math.atan2(d[1], d[0]), 20)
    ax.plot(1.0 * np.cos(a), 1.0 * np.sin(a), color="#999999", lw=0.7)
    ax.text(1.1, 0.08, "α", fontsize=13, color="#666666")

    # Width b, above the slice
    for x in (0.0, 4.0):
        ax.plot([x, x], [6.25 if x else 5.45, 6.95], color="#999999", lw=0.6)
    ax.annotate(
        "", (4, 6.8), (0, 6.8), arrowprops=dict(arrowstyle="<->", color="#666666", lw=0.8, shrinkA=0, shrinkB=0)
    )
    ax.text(2, 7.0, "b", fontsize=13, style="italic", color="#666666", ha="center")

    ax.set_xlim(-2.8, 7.0)
    ax.set_ylim(-1.9, 7.6)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(FIG_SLICE)
    plt.close(fig)


# --- fonts and styles ------------------------------------------------------


def _register_fonts() -> tuple[str, str, str]:
    fonts = Path("C:/Windows/Fonts")
    faces = {"Sans": "segoeui.ttf", "Sans-Bold": "segoeuib.ttf", "Sans-Italic": "segoeuii.ttf"}
    if all((fonts / f).exists() for f in faces.values()):
        for name, f in faces.items():
            pdfmetrics.registerFont(TTFont(name, str(fonts / f)))
        pdfmetrics.registerFontFamily(
            "Sans", normal="Sans", bold="Sans-Bold", italic="Sans-Italic", boldItalic="Sans-Bold"
        )
        return "Sans", "Sans-Bold", "Sans-Italic"
    return "Helvetica", "Helvetica-Bold", "Helvetica-Oblique"


REG, BOLD, ITAL = _register_fonts()

S = {
    "title": ParagraphStyle("title", fontName=BOLD, fontSize=26, leading=32, textColor=INK, spaceAfter=10),
    "subtitle": ParagraphStyle("subtitle", fontName=REG, fontSize=13, leading=18, textColor=INK_2, spaceAfter=4),
    "h1": ParagraphStyle("h1", fontName=BOLD, fontSize=17, leading=22, textColor=INK, spaceBefore=6, spaceAfter=8),
    "h2": ParagraphStyle("h2", fontName=BOLD, fontSize=12.5, leading=17, textColor=INK, spaceBefore=10, spaceAfter=4),
    "stage": ParagraphStyle(
        "stage", fontName=BOLD, fontSize=14, leading=19, textColor=INK, spaceBefore=14, spaceAfter=8
    ),
    "body": ParagraphStyle("body", fontName=REG, fontSize=10.5, leading=15, textColor=INK, spaceAfter=6),
    "small": ParagraphStyle("small", fontName=REG, fontSize=9, leading=12.5, textColor=INK_2, spaceAfter=4),
    "cell": ParagraphStyle("cell", fontName=REG, fontSize=9, leading=12, textColor=INK),
    "cellb": ParagraphStyle("cellb", fontName=BOLD, fontSize=9, leading=12, textColor=INK),
    "box": ParagraphStyle("box", fontName=REG, fontSize=8.3, leading=10.5, textColor=INK, alignment=TA_CENTER),
    "boxb": ParagraphStyle("boxb", fontName=BOLD, fontSize=9.3, leading=12, textColor=INK, alignment=TA_CENTER),
    "eq": ParagraphStyle("eq", fontName=REG, fontSize=10.5, leading=16, textColor=INK, leftIndent=24, spaceAfter=6),
    "code": ParagraphStyle(
        "code",
        fontName="Courier",
        fontSize=8.8,
        leading=12,
        textColor=INK,
        leftIndent=8,
        backColor=colors.HexColor("#f5f5f5"),
        borderPadding=(6, 6, 6, 6),
        spaceBefore=4,
        spaceAfter=10,
    ),
}


def P(text: str, style: str = "body") -> Paragraph:
    return Paragraph(text, S[style])


def code(text: str) -> str:
    return f"<font face='Courier'>{text}</font>"


def bullets(items: list[str], style: str = "body") -> ListFlowable:
    return ListFlowable(
        [ListItem(P(i, style), leftIndent=12, bulletColor=INK_2) for i in items],
        bulletType="bullet",
        start="•",
        leftIndent=12,
        bulletFontName=REG,
        bulletFontSize=9,
    )


def table(rows: list[list[str]], widths: list[float], header: bool = True) -> Table:
    data = [[P(c, "cellb" if (header and r == 0) else "cell") for c in row] for r, row in enumerate(rows)]
    t = Table(data, colWidths=widths, repeatRows=1 if header else 0)
    style = [
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("LINEBELOW", (0, 0), (-1, -1), 0.5, RULE),
        ("TOPPADDING", (0, 0), (-1, -1), 4),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
        ("LEFTPADDING", (0, 0), (-1, -1), 4),
    ]
    if header:
        style += [("LINEBELOW", (0, 0), (-1, 0), 1, INK_2)]
    t.setStyle(TableStyle(style))
    return t


def callout(text: str) -> Table:
    t = Table([[P(text, "body")]], colWidths=[6.5 * inch])
    t.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, -1), TINT),
                ("LINEBEFORE", (0, 0), (0, -1), 3, ACCENT),
                ("LEFTPADDING", (0, 0), (-1, -1), 10),
                ("TOPPADDING", (0, 0), (-1, -1), 8),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
            ]
        )
    )
    return t


STATUS = {
    "done": ("Done", ACCENT, "#257de0"),
    "progress": ("In progress", colors.HexColor("#8fbaf0"), "#257de0"),
    "planned": ("Planned", PLANNED, "#888888"),
}


def step(number: int, title: str, status: str, what: str, details: list[str]) -> list:
    label, badge, label_color = STATUS[status]
    head = Table(
        [
            [
                P(f"<font color='#ffffff'><b>{number}</b></font>", "boxb"),
                P(title, "h2"),
                P(f"<font color='{label_color}'>{label}</font>", "small"),
            ]
        ],
        colWidths=[0.36 * inch, 5.29 * inch, 0.85 * inch],
    )
    head.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (0, 0), badge),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("LEFTPADDING", (1, 0), (1, 0), 8),
                ("TOPPADDING", (0, 0), (-1, -1), 2),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 2),
            ]
        )
    )
    return [KeepTogether([head, Spacer(1, 4), P(what), bullets(details)]), Spacer(1, 6)]


def checkpoint(title: str, items: list[str], status: str) -> list:
    """A stage's gray checkpoint: don't move on until every item is true."""
    body = [P(f"<b>{title}</b>", "cell"), bullets(items, "cell"), P(status, "small")]
    t = Table([[body]], colWidths=[6.5 * inch])
    t.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, -1), colors.HexColor("#f2f2f2")),
                ("LEFTPADDING", (0, 0), (-1, -1), 10),
                ("RIGHTPADDING", (0, 0), (-1, -1), 10),
                ("TOPPADDING", (0, 0), (-1, -1), 8),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 6),
            ]
        )
    )
    return [KeepTogether([t]), Spacer(1, 14)]


def pipeline_diagram() -> Table:
    # (name, description, built yet?)
    boxes = [
        ("Input", "Slope, soils;<br/>checked on load", True),
        ("Water, loads", "Pore pressure,<br/>surcharge", True),
        ("Slices", "Cut a circle<br/>into slices", True),
        ("Solve", "OMS, Bishop,<br/>Spencer FS", True),
        ("Search", "Find the<br/>lowest FS", True),
        ("Report", "Table, figures,<br/>command line", False),
    ]
    row = []
    for i, (name, desc, _) in enumerate(boxes):
        row.append([P(name, "boxb"), P(desc, "box")])
        if i < len(boxes) - 1:
            row.append(P("<font size='14' color='#666666'>→</font>", "boxb"))
    widths = [0.2 * inch if i % 2 else 0.92 * inch for i in range(len(row))]
    t = Table([row], colWidths=widths, rowHeights=[0.8 * inch])
    style = [
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("LEFTPADDING", (0, 0), (-1, -1), 2),
        ("RIGHTPADDING", (0, 0), (-1, -1), 2),
    ]
    for j, (_, _, built) in enumerate(boxes):
        i = 2 * j
        style += [
            ("BOX", (i, 0), (i, 0), 1.2 if built else 0.8, ACCENT if built else INK_2),
            ("BACKGROUND", (i, 0), (i, 0), TINT if built else colors.HexColor("#fafafa")),
        ]
    t.setStyle(TableStyle(style))
    return t


def slice_panel() -> Table:
    """The slice diagram with its explanation beside it."""
    text = [
        P(
            "Every method works from the same picture. The slice's weight W pulls it down the slip surface. The "
            "base pushes back with a normal force N′ (carried by the soil grains) and a water force u·l (pore "
            "pressure times base length), and resists sliding with a shear force S."
        ),
        P(
            "S is the base's strength divided by the factor of safety: S = (c′ l + N′ tan φ′) / F. The "
            "neighbouring slices push on its sides with forces Z<sub>L</sub> and Z<sub>R</sub>."
        ),
        P(
            "b: width; α: base angle; l = b / cos α: base length. Spencer's method puts both interslice forces at "
            "one angle θ; Bishop's simplified method takes them as horizontal (θ = 0).",
            "small",
        ),
    ]
    w = 2.9 * inch
    t = Table([[Image(str(FIG_SLICE), width=w, height=w * 4.8 / 5.0), text]], colWidths=[3.0 * inch, 3.5 * inch])
    t.setStyle(TableStyle([("VALIGN", (0, 0), (-1, -1), "MIDDLE"), ("LEFTPADDING", (0, 0), (-1, -1), 0)]))
    return t


def _footer(canvas, doc):
    canvas.saveState()
    canvas.setFont(REG, 8.5)
    canvas.setFillColor(INK_2)
    canvas.drawString(inch, 0.6 * inch, "Slope Stability Solver · project guide")
    canvas.drawRightString(letter[0] - inch, 0.6 * inch, f"Page {doc.page}")
    canvas.restoreState()


# --- the build log -----------------------------------------------------------
# The plan's 16 steps in 5 stages, each stage ending in a checkpoint, as on the
# project whiteboard. Step: (number, title, status, what, details), where status
# is "done", "progress" or "planned". Update as each step moves on.

STAGES = [
    {
        "title": "Stage 1 · Theory, benchmarks and repo (week 1)",
        "steps": [
            (
                1,
                "Refresh the theory",
                "progress",
                "Review the method of slices (ordinary, Bishop simplified, Janbu, Spencer) in Duncan, Wright and "
                "Brandon, <i>Soil Strength and Slope Stability</i>, ch. 6–7; write down each method's interslice "
                "assumption and which equilibrium it satisfies; derive Bishop's equation by hand once; and look up "
                "the target factors of safety in USACE EM 1110-2-1902.",
                [
                    f"{code('docs/theory.md')} holds the notation, the assumptions table, the equation for each "
                    "method, pore pressure and loads, the tests that follow from theory, and the search strategy. "
                    "Target factors of safety: 1.5 for long-term steady seepage, 1.3 at the end of construction.",
                    "<b>Finding:</b> Spencer's equations reduce exactly to the other methods when the interslice "
                    "angle θ is zero. Its moment equation then gives Bishop simplified, and its force equation "
                    "gives Janbu simplified (uncorrected). The algebra was checked by hand, and it gives step 10 a "
                    "ready-made test.",
                    "<b>Pitfalls noted for later:</b> in Bishop's method the term m<sub>α</sub> can become small "
                    "near the toe, where the base dips steeply, and the result is then unreliable (Whitman and "
                    "Bailey, 1967). The ordinary method can give negative normal forces when pore pressure is high.",
                    "<b>Still to do:</b> the hand derivation of Bishop's equation, which has a place reserved in "
                    "theory.md, and the reading itself. Sign conventions differ between sources, so each equation "
                    "is to be checked against the textbook before it is coded.",
                ],
            ),
            (
                2,
                "Pick the benchmark cases",
                "progress",
                "Choose 3–4 published problems with known factors of safety before writing the solver, because "
                "they decide what the solver must support.",
                [
                    "<b>Chosen:</b> five cases from two sources. Fredlund and Krahn (1977) analysed one homogeneous "
                    "2H:1V slope, 40 ft high, on a given circle, dry, with r<sub>u</sub> = 0.25 and with a "
                    "piezometric line, and tabulated the factor of safety by method (Bishop 2.080 dry). ACADS 1(a), "
                    "a homogeneous slope (referee FS 1.00), and ACADS 1(c), the same slope in three soils (1.39), "
                    "come from the survey of Giam and Donald (1989).",
                    "<b>Why these:</b> they are the problems most slope programs are verified against. Fredlund "
                    "and Krahn fix the circle, so they test the solvers (steps 7–10) before any search exists. "
                    "ACADS gives one value for the critical circle, so it tests the search (step 11).",
                    f"Recorded in {code('examples/')} (each slope in the input format) and "
                    f"{code('validation/benchmarks.yaml')} (pore pressure, slip surface, published values and "
                    "sources), which step 12 will read.",
                    "<b>Sources for the numbers:</b> the coordinates come from the labelled figures in the Slide2 "
                    "verification manual (Rocscience) and the published values from its tables, cross-checked "
                    "against the GeoStudio verification manual. The inner boundaries of ACADS 1(c) are not "
                    "labelled there; they were taken from the open-source SlipSurface2D example file and match "
                    "the vertices drawn in Slide's figure.",
                    "<b>Finding:</b> ACADS 1(b) is the tension-crack variant, not the layered slope, and 1(d) adds "
                    "an earthquake load, not water. Both need features outside version 1. The Slide manual "
                    "prints 1.65 as the reference for 1(c), apparently copied from 1(b); GeoStudio's 1.39 was used.",
                    "<b>Still to do:</b> neither manual prints the coordinates of Fredlund and Krahn's piezometric "
                    "line; they are to be digitized from the original paper. Until then the r<sub>u</sub> case "
                    "covers pore pressure.",
                    "Duncan, Wright and Brandon's worked examples show slice-by-slice tables, so they serve to "
                    "check the hand derivation (step 1) and hand calculation (step 7) rather than as benchmarks.",
                ],
            ),
            (
                3,
                "Set up the repo",
                "done",
                "Create the repository, the package layout, the tools that keep the code tidy, and automatic testing.",
                [
                    f"Repository: <link href='{REPO}' color='#257de0'>Piposaurio24/Stability-Slope-Solver</link>, "
                    f"linked to the local project folder as {code('origin')}.",
                    f"<b>Layout:</b> one package, {code('src/slope/')}, with a module per job: {code('soils')}, "
                    f"{code('geometry')}, {code('inputs')} (file format and checks), {code('slices')}, "
                    f"{code('methods/')} ({code('oms')}, {code('bishop')}, {code('spencer')}), {code('search')} "
                    f"and {code('plot')}. Modules for later steps are placeholders whose docstring says what goes "
                    "there and in which step, so the structure is visible from the start.",
                    "<b>Environment:</b> Python 3.15 in a virtual environment with numpy, scipy, shapely, pydantic, "
                    f"matplotlib, PyYAML and pytest, declared in {code('pyproject.toml')}. "
                    f"{code('pip install -e .[dev]')} installs the package so tests and scripts can import it, "
                    "and edits take effect without reinstalling.",
                    "<b>ruff</b> checks the code (style, unused imports, likely bugs, import order) and formats it "
                    "consistently.",
                    "<b>GitHub Actions</b> runs ruff and the tests on Python 3.11 and 3.13 on every push and pull "
                    "request, so a change that breaks something is caught at once.",
                    f"MIT license, {code('.gitignore')}, and a short {code('CONTRIBUTING.md')}: setup, the checks "
                    "to run before a pull request, and the conventions (US units, equations kept in theory.md, a "
                    "test with every feature).",
                    f"<b>Finding:</b> on this computer the {code('python')} command only opens the Microsoft Store; "
                    f"Python is reached through the {code('py')} launcher.",
                    "<b>Restructured once:</b> the first version was a package called slopestab with a single "
                    "module, built for an earlier 13-step plan. When the plan was revised to these 16 steps, the "
                    "code was moved into the layout above and the input checks were rewritten with pydantic.",
                ],
            ),
        ],
        "checkpoint": (
            "Checkpoint 1",
            [
                "docs/theory.md has your hand-derived equations and the assumptions table",
                "Benchmark table filled in for every case",
                "CI is green on a placeholder test",
            ],
            "Where it stands: CI is green. The assumptions table is written, and the benchmark table is filled "
            "in except for one piezometric line. The hand derivation is still to do.",
        ),
    },
    {
        "title": "Stage 2 · Model the slope (weeks 1–2)",
        "steps": [
            (
                4,
                "Input file and validation",
                "done",
                "Decide how a slope is written down in a file, then load and check it.",
                [
                    "<b>Format:</b> a YAML or JSON file with the ground surface as a line of [x, y] points, each "
                    "soil once by name (unit weight, c′, φ′), and the layers from top to bottom. Each layer names "
                    "its soil and gives the line of its lower boundary. The last layer has no lower boundary: it "
                    "continues down indefinitely.",
                    "<b>Why this format:</b> it follows how a cross-section is drawn from boring logs, one boundary "
                    "per contact between soils. Describing each layer as a closed polygon was the alternative, but "
                    "every shared edge would be typed twice, and a small mismatch would leave a gap or an overlap. "
                    "Naming soils separately means a soil that appears in two layers is entered once.",
                    "<b>Rules:</b> a point exactly on a boundary belongs to the soil below it. A layer may thin out "
                    "to zero thickness (pinch out), but no boundary may cross the one above it.",
                    "<b>Checks (pydantic):</b> the file is rejected if points are out of order, a boundary rises "
                    "above the one above it or does not span the slope, a layer names a soil that is not defined, "
                    "a strength is impossible (negative c′, φ′ of 90° or more, both zero), or a key is misspelled. "
                    'Numbers must be numbers: "300" or true is an error rather than being read as 300 or 1.',
                    f"Every problem is reported at once, one line each, naming where it is: for example "
                    f"{code('soils.clay.cohesion: Input should be greater than or equal to 0')}.",
                    f"Code: {code('src/slope/inputs.py')} (format and checks), {code('geometry.py')} (ground, "
                    f"layers, the soil at any point) and {code('soils.py')}. Examples in {code('examples/')}; 39 "
                    "automated tests.",
                    f"<b>Units:</b> a file in US units (ft, pcf, psf) or, with {code('units: SI')}, in m, kN/m³ "
                    "and kPa. An SI file is converted to US units as it loads, so the rest of the solver works in "
                    "one system; the factor of safety does not depend on units. The conversion factors come from "
                    "the exact definitions 1 ft = 0.3048 m and 1 lbf = 4.4482216152605 N.",
                    "<b>Benchmarks:</b> the step 2 cases are written in this format, and a test loads each one.",
                ],
            ),
            (
                5,
                "Water and loads",
                "done",
                "Give each slice base a pore pressure, and allow a load on the ground surface.",
                [
                    f"<b>Format:</b> an optional {code('water')} block holds either a {code('piezometric_line')} "
                    f"or an {code('ru')} value; leaving it out means a dry slope. An optional {code('loads')} list "
                    f"gives each surcharge as a pressure and the range of x it covers, for example "
                    f"{code('surcharge: 400')} over {code('x: [70, 90]')}.",
                    "<b>Piezometric line:</b> u = γ<sub>w</sub> · h<sub>w</sub>, with h<sub>w</sub> the height of "
                    "the line above the point. Above the line u = 0: suction is ignored, which is conservative.",
                    "<b>r<sub>u</sub>:</b> u = r<sub>u</sub> · σ<sub>v</sub>, with σ<sub>v</sub> the weight of soil "
                    "above the point, added up layer by layer. Surcharges are left out, matching the usual "
                    "definition r<sub>u</sub> = u / γh.",
                    "<b>γ<sub>w</sub> follows the file's units:</b> 62.4 pcf in a US file and 9.81 kN/m³ (62.45 "
                    "pcf) in an SI file, as the SI benchmarks use. A file may give its own value.",
                    "<b>Ponded water is rejected.</b> A piezometric line that rises above the ground means water "
                    "standing on the slope, which would also push on the slope face. Version 1 does not model that "
                    "force, so the file fails with a message rather than giving a wrong factor of safety.",
                    "<b>Surcharge:</b> uniform and vertical. The force on a slice is the pressure times the part of "
                    "the slice's width that is loaded, so a load edge inside a slice is handled exactly.",
                    f"<b>For step 6:</b> the model now answers {code('pore_pressure(x, y)')}, "
                    f"{code('vertical_stress(x, y)')} and {code('surcharge_force(a, b)')}, and "
                    f"{code('breakpoints()')} lists every x where the ground, a layer boundary, the water line or "
                    "a load changes, so slice edges can be placed there.",
                    f"Code: {code('src/slope/water.py')}, {code('loads.py')}, and additions to "
                    f"{code('geometry.py')} and {code('inputs.py')}. New example "
                    f"{code('examples/water_and_surcharge.yaml')}; 65 automated tests in all.",
                    f"<b>Benchmarks:</b> each case's water condition in {code('validation/benchmarks.yaml')} is "
                    "now written in this format, and a test checks it loads. The Fredlund and Krahn water-table "
                    "case still waits for its line to be digitized from the paper.",
                    "Stated limits: no seepage analysis and no earthquake loads in version 1.",
                ],
            ),
            (
                6,
                "Slice generator",
                "done",
                "Given a circle (centre and radius), find where it meets the ground and cut the sliding mass into "
                "slices.",
                [
                    "<b>Where the circle meets the ground</b> is solved exactly, as a quadratic on each straight "
                    "piece of the ground. The plan said shapely, which would draw the circle as a polygon of short "
                    "chords and give intersections that are close but not exact; the exact version is a few lines "
                    "of numpy, so shapely was dropped from the dependencies.",
                    "<b>Slice edges:</b> 30 slices by default, of similar width. Edges are forced first at every "
                    "bend in the ground, layer boundary or piezometric line, at the ends of each load, and where "
                    "the circle crosses a layer boundary or the piezometric line. Each slice base then lies in one "
                    "soil.",
                    "<b>Exact weight:</b> inside a slice every boundary is straight, so each layer above the base "
                    "is a trapezoid and the base layer is integrated along the arc in closed form. The weights add "
                    "up to the area of the sliding mass times γ for any number of slices: a test that computes the "
                    "area as a polygon agrees to one part in a million, the accuracy of the polygon itself.",
                    "<b>Base angle α:</b> taken from the circle's tangent at the middle of the slice, not the "
                    "chord between its corners, so the weight's lever arm about the centre is exactly R sin α, as "
                    "the method equations assume. The sign is set from which way the mass turns about the centre, "
                    "so the slope may face either way. Fredlund and Krahn's slope has its crest on the left; the "
                    "other examples have it on the right.",
                    "Per slice: width b, α, base length l = b / cos α, weight W, surcharge Q, pore pressure u at "
                    "the middle of the base, and the base soil's c′ and φ′.",
                    f"<b>Model base:</b> a new optional {code('base')} entry in the input file gives the "
                    "elevation no circle may go below. The benchmark files now have Slide's values (y = 0 ft for "
                    "Fredlund and Krahn, y = 20 m for ACADS).",
                    "<b>Rejected circles</b>, each with a message: misses the ground, leaves the model at its left "
                    "or right edge, cuts the ground more than twice, goes below the base, or meets ground higher "
                    "than its centre. The search (step 11) will skip these. Of 12,000 random circles on four "
                    "slopes, every one either sliced with the right weight or was rejected with one of these "
                    "messages.",
                    f"<b>Checking it by eye:</b> {code('slope.plot.plot_cross_section')} draws the layers, water, "
                    "loads, base and slices. It is a first version of the step 13 figure, written now for "
                    "Checkpoint 2.",
                    f"Code: {code('src/slope/slices.py')}; 93 automated tests in all.",
                ],
            ),
        ],
        "checkpoint": (
            "Checkpoint 2",
            [
                "Slices for each benchmark plot correctly over the layers",
                "Sum of slice weights equals soil area × γ within 0.1%",
                "Bad inputs fail with a readable message",
            ],
            "Where it stands: all three are met. The figure under step 6 shows ACADS 1(c); the tests slice "
            "every benchmark circle and check the weights.",
        ),
    },
    {
        "title": "Stage 3 · Build the solvers (weeks 2–3)",
        "steps": [
            (
                7,
                "Ordinary method first",
                "progress",
                "The ordinary method of slices: a closed-form factor of safety with no iteration.",
                [
                    "The baseline result, and the starting guess for Bishop.",
                    "<b>Built:</b> ordinary_method(slices) in slope/methods/oms.py. It returns F, the normal force "
                    "on each base, the two sums, warnings, and a slice-by-slice table laid out like a hand "
                    "calculation.",
                    "<b>Two forms under pore pressure.</b> N′ = W cos α − u l (the textbook form, the default) or "
                    "N′ = (W − u b) cos α. They agree when dry. On Fredlund and Krahn's circle with r<sub>u</sub> = "
                    "0.25 they give 1.605 and 1.684, against Fredlund and Krahn's 1.607 and Slide's 1.687: the 5% "
                    "gap between the two published values, explained. Negative N′ is kept and reported, not hidden.",
                    "<b>Checked:</b> Fredlund and Krahn dry, 1.927 against 1.928. With φ = 0 it matches the exact "
                    "circle answer to 10<super>-5</super>; a cohesionless slope on a very flat circle gives the "
                    "infinite-slope value tan φ′ / tan β; mirroring the slope changes nothing.",
                    "<b>Still to do:</b> the hand calculation on the dry homogeneous slope in "
                    "examples/homogeneous_dry.yaml, done separately from the code so that a shared mistake cannot "
                    "hide: the circle through the toe with centre (24, 48) ft, five slices with edges at x = 20, 30, "
                    "40, 50, 60 and 63.19 ft. The solver gives 1.693 for those slices; the test is waiting for the "
                    "hand value.",
                ],
            ),
            (
                8,
                "Bishop simplified",
                "done",
                "Bishop's simplified method for one circle.",
                [
                    "F appears on both sides of the equation, so it is found by iteration starting from the ordinary "
                    "method's F: tolerance 10<super>-4</super>, at most 100 iterations, and the number used is "
                    "reported.",
                    "<b>Built:</b> bishop_simplified(slices) in slope/methods/bishop.py. It returns F, the "
                    "iterations used, m<sub>α</sub> and the normal force on each base, warnings, and the same "
                    "slice-by-slice table as the ordinary method.",
                    "<b>Warnings:</b> m<sub>α</sub> below 0.2 on any slice; m<sub>α</sub> at or below zero, where "
                    "F has no physical meaning even if the iteration settles on a value; no convergence in 100 "
                    "iterations; and an iteration that breaks down (F reported as not a number).",
                    "<b>Checked:</b> Fredlund and Krahn 2.076 dry and 1.759 with r<sub>u</sub> = 0.25, against "
                    "2.080 and 1.766. On Slide's critical circles for ACADS 1(a) and 1(c) it gives 0.986 and 1.404, "
                    "against Slide's 0.987 and 1.405. Each converges in 4 to 6 iterations, and Bishop is above the "
                    "ordinary method every time.",
                    "Also tested: with φ = 0 it equals the ordinary method exactly; F does not depend on the "
                    "starting guess; every slice is in vertical equilibrium at the answer; the infinite-slope "
                    "value for a cohesionless slope; mirroring the slope changes nothing.",
                ],
            ),
            (
                9,
                "Spencer",
                "done",
                "The factor of safety and interslice angle θ that satisfy both force and moment equilibrium.",
                [
                    "Find θ where the force and moment factors of safety match (scipy's root finders).",
                    "Recover the interslice forces.",
                    "Check that the line of thrust stays inside the slices, and flag it if it doesn't.",
                    "<b>Built:</b> spencer(slices) in slope/methods/spencer.py. For each θ, the force and moment "
                    "factors of safety are fixed-point iterations like Bishop's, with brentq as a fallback; brentq "
                    "then finds the θ where they agree. About 6 ms a circle, fast enough for the search.",
                    "<b>Returns</b> F, θ, the net interslice force on each slice, the force Z at each edge, the line "
                    "of thrust and its height as a fraction of the edge. Tension between slices and a line of thrust "
                    "outside a slice are flagged where |Z| is at least 5% of its largest value (near the ends the "
                    "position is ill-defined).",
                    "<b>Checked:</b> Fredlund and Krahn 2.072 dry and 1.757 with r<sub>u</sub> = 0.25, against 2.073 "
                    "and 1.761. On Slide's ACADS circles 0.986 and 1.373, against Slide's 0.986 and 1.375. The "
                    "moment equation at θ = 0 is Bishop and the force equation is Janbu's uncorrected F<sub>0</sub>, "
                    "both to 10<super>-9</super>; every slice is in force equilibrium at the answer; the line of "
                    "thrust sits near a third of the height mid-mass. ACADS 1(c) is 2.2% below Bishop, as in Slide.",
                    "On 2,600 random circles it either solved, with both equations met to 10<super>-10</super>, or "
                    "said why not; the two with no θ were degenerate (F in the thousands, or a thin sliver).",
                ],
            ),
            (
                10,
                "Solver tests",
                "done",
                "Tests that pin down the three methods.",
                [
                    "A φ = 0 slope matches Taylor's chart within 2%.",
                    "Bishop ≥ ordinary method in typical cases; Spencer within about 2% of Bishop on circles.",
                    "With φ = 0, the factor of safety scales linearly with c.",
                    "The hand-calculation case from step 7, and Spencer at θ = 0 against Bishop (step 1's finding).",
                    "<b>Taylor's chart:</b> his values for φ = 0 toe circles (0.191 at 60° down to 0.145 at 15°) were "
                    "checked by an independent exact-arc calculation, since the sources found show the chart only as "
                    "a picture. The solver's best toe circle matches at 60°, 45°, 30° and 15° to 0.1%, and a free "
                    "search on a 60° slope finds the toe circle, 0.191.",
                    "<b>Steep slopes:</b> above about 60° Taylor's toe circle runs on under the ground in front of the "
                    "toe. The solver keeps that soil in the mass, so its lowest F is 2.5% higher than Taylor's at 75° "
                    "and 11% on a vertical cut. Noted as an open item for step 11 and a known limitation.",
                    "<b>Typical circles:</b> on 120 random circles over the six slopes, Bishop is never below the "
                    "ordinary method and Spencer is within 2.8% of Bishop; the tests allow 3%. With φ = 0 all three "
                    "agree; F depends only on c / (γH), φ and the shape. These tests found one bug: Spencer's root "
                    "finder stopped with scipy's error on a circle with no solution, instead of saying so.",
                    "The hand-calculation test (step 7) is in place and runs once its value is filled in.",
                ],
            ),
        ],
        "checkpoint": (
            "Checkpoint 3",
            [
                "All three methods run on every benchmark circle you give them",
                "All tests pass in CI",
                "Taylor's chart case within 2%",
            ],
            "Where it stands: all three are met. All three methods run on every benchmark circle (Fredlund and "
            "Krahn, and Slide's ACADS circles), all tests pass in CI, and Taylor's chart is matched within 0.2% "
            "up to 60° (step 10).",
        ),
    },
    {
        "title": "Stage 4 · Search, validate and chart (weeks 3–4)",
        "steps": [
            (
                11,
                "Critical surface search",
                "done",
                "Find the circle with the lowest factor of safety.",
                [
                    "A grid of centres × radii, keeping the lowest factor of safety; then refine the best few with "
                    "scipy.optimize (Nelder–Mead).",
                    "Limits on the entry and exit points and a minimum slip depth, so sandy slopes don't return "
                    "trivial shallow circles.",
                    "Print the run time per case.",
                    "<b>Built:</b> critical_circle(model, method) in slope/search.py. By default 12 × 12 centres "
                    "above the slope face, 12 radii each, chosen by where the circle bottoms out; then Nelder–Mead "
                    "from the three best, well-separated grid circles. Spencer uses Bishop for the grid and the "
                    "first refinement, then refines with Spencer: its critical circle lies next to Bishop's at a "
                    "fraction of the cost. A warning if the best grid centre is on the grid's edge.",
                    "<b>Limits:</b> a minimum depth of the mass (default 5% of the slope height), and x ranges for "
                    "the entry and exit points. On a sand slope with no limit the search finds the infinite-slope "
                    "value on a circle under 1 ft deep, which the default prevents.",
                    "<b>Results:</b> ACADS 1(a) 0.986 (Bishop) and 0.985 (Spencer), against Slide's 0.987 and 0.986 "
                    "and the referee's 1.00; ACADS 1(c) 1.403 and 1.372, against 1.405, 1.375 and 1.39. It also "
                    "finds Taylor's 0.191 on a 60° slope.",
                    "<b>Run time:</b> about 2,300 circles, 3–4 s for Bishop and 4–8 s for Spencer per case, shown "
                    "by summary(). Slicing was made twice as fast for this.",
                    "<b>Steep slopes</b> stay a known limitation (decided in step 11): the solver keeps the soil in "
                    "front of the toe in the mass, as Slide does.",
                ],
            ),
            (
                12,
                "Validate against benchmarks",
                "done",
                "Run every benchmark case with each method and compare with the published values.",
                [
                    "A table of the published factor of safety, this solver's, and the percentage difference; the "
                    "target is ±3%.",
                    "Explain each outlier: slice count, search limits or method assumptions.",
                    "Plot the factor of safety against the number of slices to show it has converged.",
                    f"<b>Built:</b> slope/benchmarks.py reads validation/benchmarks.yaml and solves each case with "
                    f"each method, on its given circle or by the search. {code('python validation/run_validation.py')} "
                    "writes validation/results.md (the table, the critical circles and the slice-count study) and "
                    "the convergence figure, in about 15 s. A test fails if any result leaves ±3% without a written "
                    "reason in benchmarks.yaml.",
                    "<b>Results:</b> of 12 results that can run, 10 are within ±3%. Bishop and Spencer are within "
                    "1.5% of every published value (Fredlund &amp; Krahn on their circle, ACADS on the critical "
                    "circle) and within 0.4% of Slide. The Fredlund &amp; Krahn water-table case stays open until its "
                    "piezometric line is digitized (step 2).",
                    "<b>Outliers:</b> the ordinary method on the ACADS searches, 5.8% (1(a)) and 11.7% (1(c)) below "
                    "the referee's single value. Not the slice count (30 slices are within 0.1% of 200) and not the "
                    "search (Bishop on the ordinary method's own circle is higher still): it is the method. Ignoring "
                    "interslice forces runs low on deep circles in frictional soil; on Bishop's critical circle the "
                    "ordinary method gives 4% less on 1(a) and 11% less on 1(c), whose 75° arc runs partly through "
                    "c′ = 0 sand. On Fredlund &amp; Krahn's circle, where an ordinary-method value is published, it "
                    "matches to 0.1%. Written up in validation/README.md.",
                ],
            ),
            (
                13,
                "Figures",
                "done",
                "The figures for the README, the write-up and the post.",
                [
                    "Cross-section with the layers, water line, critical circle and slices.",
                    "A contour map of the factor of safety over the grid of centres, and the convergence plot from "
                    "step 12.",
                    "One consistent style, US units on the axes, saved as PNG and SVG.",
                    f"<b>Built:</b> slope/plot.py draws three kinds of figure in one style: plot_cross_section, "
                    f"plot_fs_contours and plot_convergence; save_figure writes PNG (200 dpi) and SVG. "
                    f"{code('python docs/make_figures.py')} draws the four project figures into docs/figures/ in "
                    "about 30 s.",
                    "<b>Figures:</b> the hero, ACADS 1(c) with Spencer's critical circle in 30 slices and the three "
                    "soils labelled with γ, c′ and φ′; the F map over the trial centres of that slope; the example "
                    "slope with its water table, surcharge and critical circle; and the convergence plot.",
                    "<b>Style:</b> white ground, ink text, muted axes; soils in warm neutrals, the slip surface and "
                    "sliding mass blue, water a dashed lighter blue. Each method keeps one colour in every figure, "
                    "from a palette checked for colour blindness. The F map uses a single hue, darkest where F is "
                    "lowest, from a 24 × 24 grid so the contours are smooth; centres with no admissible circle are "
                    "left blank.",
                    "<b>What the map shows:</b> on ACADS 1(c) the low F lie in a narrow valley rising above the lower "
                    "half of the slope face, and its lowest point is well inside the grid, so the default grid is "
                    "wide enough.",
                ],
            ),
        ],
        "checkpoint": (
            "Checkpoint 4",
            [
                "Validation table complete",
                "Every case within ±3% or explained in writing",
                "Hero figure good enough for the top of the README",
            ],
            "Met, with one line open. The validation table is complete (step 12): every result that can run is "
            "within ±3% or explained, and the Fredlund &amp; Krahn water-table case waits on its piezometric "
            "line (step 2). The hero figure is docs/figures/cross_section_acads_1c (step 13).",
        ),
    },
    {
        "title": "Stage 5 · Package and publish (weeks 4–5)",
        "steps": [
            (
                14,
                "Package it",
                "done",
                "Make the solver usable from the command line and installable anywhere.",
                [
                    f"<b>Built:</b> {code('slope run case.yaml')} searches for each method's critical circle, or "
                    f"solves a given one with {code('--circle')}, prints a factor-of-safety table and saves the "
                    "cross-section and the F map as PNG and SVG. Lengths are in the input file's units; options "
                    "choose the methods, the search grid and the number of slices, and --json prints the results "
                    f"for scripts. {code('python -m slope')} is the same command (slope/cli.py).",
                    "<b>Examples:</b> the benchmark inputs moved from validation/cases/ to examples/, so one file "
                    "serves both the validation and the command line, with an rᵤ = 0.25 copy of the Fredlund and "
                    "Krahn slope. examples/README.md gives the command for each and the published value it should "
                    "reproduce; running them gives the step 12 numbers.",
                    "<b>Install:</b> the wheel installs alone into a fresh Python (3.15 here) and runs an example "
                    "outside the repository; CI now does the same on Linux and Windows on every push.",
                    "<b>Released:</b> version 1.0.0, tagged v1.0.0 on main on December 18, 2026.",
                ],
            ),
            (
                15,
                "README",
                "done",
                "Make the repository's front page explain the project to someone who lands on it cold.",
                [
                    "A one-line pitch and the hero figure; the validation table near the top.",
                    "A quick start in three commands; features and limits; references; a demo notebook.",
                    "<b>Built:</b> the README now opens with the pitch, the hero figure, a paragraph on what the "
                    "method of slices is for, and a quick start (clone, pip install, slope run) with its output; "
                    "then the validation table, what the solver does, its limits, the command line, the input "
                    "format, the Python API, how it works, development, status and references. The 16-step "
                    "checklist moved into a collapsed section near the end.",
                    "<b>Demo notebook:</b> examples/demo.ipynb, saved with its outputs so GitHub shows the figures: "
                    "the ACADS 1(c) slope, Slide's circle by the three methods, the critical circle search and its "
                    "F map, how F falls as rᵤ rises on the Fredlund and Krahn slope (on their published values at "
                    "0 and 0.25), and the validation table. A test runs its code cells on every push, so it cannot "
                    "fall out of step with the code.",
                ],
            ),
            (
                16,
                "Write-up and sharing",
                "progress",
                "Tell people about it.",
                [
                    "One page: the problem, the methods, the validation, and what Bishop and Spencer taught.",
                    "A LinkedIn post with the hero figure, and a resume line with a number in it, such as "
                    '"validated on 4 benchmarks within 2%".',
                    "A list of version 2 ideas: non-circular surfaces, a seismic coefficient.",
                    "<b>Written:</b> docs/writeup.md, linked from the top of the README: the problem, what was built, "
                    "the validation table, five lessons (moment equilibrium carries most of the answer on a circle; "
                    "the same method can differ by 5% with how pore pressure is taken off; a converged Bishop "
                    "iteration can still be meaningless where m<sub>α</sub> ≤ 0; a search in sand runs to useless "
                    "shallow circles without a minimum depth; check the references too), and seven version 2 "
                    "ideas, each with a benchmark where one exists.",
                    "<b>Left:</b> the LinkedIn post and the resume line, drafted for editing; the post waits for "
                    "the v1.0 release.",
                ],
            ),
        ],
        "checkpoint": (
            "Checkpoint 5",
            [
                "A stranger can install and run an example from the README alone",
                "v1.0 release is public",
                "Write-up and post are live",
            ],
            "Mostly met. The README quick start works from a fresh clone in a clean Python (step 15); version "
            "1.0.0 is tagged on the public repository (step 14); the write-up is in docs/writeup.md. The LinkedIn "
            "post is still to go up.",
        ),
    },
]


# --- content -----------------------------------------------------------------


def story() -> list:
    all_steps = [st for stage in STAGES for st in stage["steps"]]
    done = sum(1 for st in all_steps if st[2] == "done")
    in_progress = sum(1 for st in all_steps if st[2] == "progress")
    today = date.today()
    s: list = []

    # Cover
    s += [
        Spacer(1, 0.4 * inch),
        P("Slope Stability Solver", "title"),
        P("A guide to what the project does, why, and how it was built", "subtitle"),
        P(
            f"Status: stages 1–4 of 5 · {done} of {len(all_steps)} steps done, {in_progress} in progress · "
            f"{today:%B} {today.day}, {today.year}",
            "subtitle",
        ),
        P(f"Code: <link href='{REPO}' color='#257de0'>{REPO}</link>", "subtitle"),
        Spacer(1, 0.25 * inch),
        Image(str(FIG_SLOPE), width=6.4 * inch, height=6.4 * inch * 4.3 / 7.4),
        P(
            "The project's first example slope, read from examples/homogeneous_dry.yaml, with one trial slip circle "
            "cut into slices by the program (step 6). Its factor of safety is 1.685 by the ordinary method (step 7), "
            "1.736 by Bishop's simplified method (step 8) and 1.733 by Spencer's method (step 9).",
            "small",
        ),
        PageBreak(),
    ]

    # 1. Objective
    s += [
        P("1. What this project is for", "h1"),
        P(
            "Every embankment, levee, road cut and dam has to be checked for one question: could a block of soil "
            "slide out of it? Geotechnical engineers answer with a <b>factor of safety</b>: how much stronger the "
            "soil is than it needs to be to hold the slope up. A factor of 1.0 means the slope is on the verge of "
            "failing; the US Army Corps of Engineers asks for 1.5 for long-term stability and 1.3 at the end of "
            "construction."
        ),
        P(
            "The standard way to compute it is <b>limit equilibrium with the method of slices</b>. Draw a trial "
            "slip surface through the slope, cut the soil above it into vertical slices, and balance the forces on "
            "each slice. Repeat for many surfaces: the one with the lowest factor of safety is the <b>critical slip "
            "surface</b>, and its factor is the slope's. Commercial programs (Slide2, SLOPE/W) do this every day in "
            "practice."
        ),
        P("This project builds that program from scratch in Python:"),
        bullets(
            [
                "It reads a slope's shape, soil layers, groundwater and surface loads from a file.",
                "It computes the factor of safety of a circular slip surface by three methods: the <b>ordinary "
                "method</b>, the simplest; <b>Bishop's simplified method</b>, the most widely used; and "
                "<b>Spencer's method</b>, which satisfies every equilibrium condition.",
                "It searches automatically for the critical circle.",
                "It is <b>validated against published benchmark problems</b>, with the comparison in a table.",
                f"It runs from the command line: {code('slope run case.yaml')}.",
            ]
        ),
        P("Who it is for", "h2"),
        P(
            "It is a portfolio project aimed at geotechnical engineering roles. The program itself is a means to an "
            "end. What it shows is engineering judgment: knowing what each method assumes, testing the code against "
            "hand calculations and published results, and stating clearly where it should not be trusted. That is "
            "why validation is what reviewers care about most, and why the benchmark problems are chosen first, "
            "before any solver code."
        ),
        P("What finished looks like", "h2"),
        callout(
            "Every benchmark case is within ±3% of its published factor of safety, or the difference is explained; "
            "version 1.0 is released with the README, figures and command line; and a write-up is linked from the "
            "resume and LinkedIn. The plan allows about 3–5 weeks at 15 hours a week, in five stages, each ending "
            "in a checkpoint that must be true before moving on."
        ),
        PageBreak(),
    ]

    # 2. Key terms
    s += [
        P("2. Terms used in this guide", "h1"),
        table(
            [
                ["Term", "Meaning"],
                [
                    "Factor of safety (F, FS)",
                    "The available shear strength of the soil divided by the shear strength needed for equilibrium. "
                    "The solver finds the one value of F that, applied to every slice, brings the whole sliding "
                    "mass to the point of failure.",
                ],
                [
                    "Limit equilibrium",
                    "Analysing a slope as if it were just about to fail and asking what strength would be needed. "
                    "It uses only statics, not how the soil deforms.",
                ],
                [
                    "Slip surface",
                    "The surface along which a block of soil would slide. Here it is always a circle, described "
                    "by its centre and radius.",
                ],
                [
                    "Critical slip surface",
                    "The trial surface with the lowest factor of safety. Its factor is reported as the slope's.",
                ],
                [
                    "Method of slices",
                    "Dividing the soil above the slip surface into vertical slices so that each one rests on a "
                    "short, nearly straight piece of the surface, in a single soil.",
                ],
                ["Toe, crest", "The bottom and top edges of the slope face."],
                [
                    "Unit weight (γ)",
                    "Weight of soil per unit volume, in pounds per cubic foot (pcf). Typically 110–135 pcf.",
                ],
                [
                    "Shear strength: c′, φ′",
                    "Soil strength is described by the Mohr–Coulomb rule: strength = c′ + σ′ tan φ′. The effective "
                    "cohesion c′ (psf) is strength that does not depend on confinement; the effective friction "
                    "angle φ′ (degrees) is how much strength grows with the effective normal stress σ′.",
                ],
                [
                    "Effective stress (σ′)",
                    "The part of the stress carried by the soil grains: total stress minus pore pressure. Soil "
                    "strength depends on effective stress, which is why groundwater matters so much.",
                ],
                [
                    "Pore pressure (u)",
                    "The pressure of the water in the soil's pores, in pounds per square foot (psf). It reduces the "
                    "effective stress and so the strength.",
                ],
                [
                    "Piezometric line",
                    "A line on the cross-section giving the water pressure below it: at a depth "
                    "h<sub>w</sub> below the line, u = γ<sub>w</sub> h<sub>w</sub>. For a simple water table it is "
                    "the water table.",
                ],
                [
                    "r<sub>u</sub> (pore pressure ratio)",
                    "A shortcut for groundwater: pore pressure as a fixed "
                    "fraction of the weight of soil above the point.",
                ],
                ["Surcharge", "A load on the ground surface, such as a stockpile or traffic, in psf."],
                [
                    "Interslice forces",
                    "The forces neighbouring slices exert on each other. There are more unknowns than equations, so "
                    "every method makes an assumption about them; that assumption is what distinguishes the methods.",
                ],
                [
                    "Ordinary method (OMS)",
                    "The ordinary method of slices, or Fellenius method: ignores interslice "
                    "forces. Simple and usually conservative.",
                ],
                [
                    "Bishop simplified",
                    "Assumes interslice forces are horizontal. Satisfies vertical force equilibrium of each slice "
                    "and moment equilibrium of the whole mass, but not horizontal force equilibrium.",
                ],
                [
                    "Spencer",
                    "Assumes all interslice forces are parallel, at one unknown angle θ. Satisfies force and moment "
                    "equilibrium completely, so it solves for both F and θ.",
                ],
                [
                    "Line of thrust",
                    "The line joining the points where the interslice forces act. If it leaves the "
                    "slices, the solution is not physically acceptable.",
                ],
                [
                    "Taylor's chart",
                    "A classic chart (Taylor, 1937) giving the factor of safety of simple slopes in "
                    "one soil. A standard check for a solver.",
                ],
                ["Benchmark", "A published slope problem with a known factor of safety, used to check the solver."],
                [
                    "Validation",
                    "Checking the program's answers against independent ones: a hand calculation and "
                    "published benchmarks.",
                ],
                ["YAML, JSON", "Plain-text file formats for structured data. The slope is described in either."],
                [
                    "Unit test",
                    "A short program that checks one piece of the code gives a known answer. pytest runs "
                    "them all with one command.",
                ],
                [
                    "Lint, ruff",
                    "Automatic checks for style problems and likely bugs in the code; ruff does this and "
                    "also formats the code.",
                ],
                [
                    "CI (GitHub Actions)",
                    "Continuous integration: GitHub runs the checks and tests automatically every time code is pushed.",
                ],
            ],
            [1.75 * inch, 4.75 * inch],
        ),
        Spacer(1, 12),
    ]

    # 3. How it works
    s += [
        KeepTogether(
            [
                P("3. How the project works", "h1"),
                P(
                    "The solver is a short pipeline: each stage builds on the one before. The shaded boxes are built; "
                    "the rest are planned."
                ),
                Spacer(1, 4),
                pipeline_diagram(),
            ]
        ),
        Spacer(1, 10),
        KeepTogether(
            table(
                [
                    ["Stage", "What happens", "Code", "Status"],
                    [
                        "Input",
                        "Read the slope, its soils and layers from a YAML or JSON file and check them. Answer which "
                        "soil lies at any point.",
                        "slope/inputs.py<br/>slope/geometry.py<br/>slope/soils.py",
                        "Built (step 4)",
                    ],
                    [
                        "Water, loads",
                        "Give any point a pore pressure, from a piezometric line or r<sub>u</sub>, and any strip "
                        "of ground its surcharge.",
                        "slope/water.py<br/>slope/loads.py",
                        "Built (step 5)",
                    ],
                    [
                        "Slices",
                        "Intersect a trial circle with the ground and cut the sliding mass into slices with their "
                        "width, base angle, weight, pore force and soil.",
                        "slope/slices.py",
                        "Built (step 6)",
                    ],
                    [
                        "Solve",
                        "Factor of safety of one circle by the ordinary method, Bishop simplified and Spencer.",
                        "slope/methods/",
                        "Built (steps 7–9); tests in step 10",
                    ],
                    [
                        "Search",
                        "Try many circles and refine the one with the lowest factor of safety.",
                        "slope/search.py",
                        "Built (step 11)",
                    ],
                    [
                        "Report",
                        "The validation against published values, the figures, and the command line that runs it all.",
                        "slope/benchmarks.py<br/>slope/plot.py<br/>slope/cli.py",
                        "Built (steps 12–14)",
                    ],
                ],
                [0.85 * inch, 3.15 * inch, 1.45 * inch, 1.05 * inch],
            )
        ),
        Spacer(1, 8),
        P("What happens on one slice", "h2"),
        slice_panel(),
        P("The equations", "h2"),
        P("Bishop simplified, summed over all slices:"),
        P(
            "F = Σ [ c′ b + (W − u b) tan φ′ ] / m<sub>α</sub>  ÷  Σ W sin α,"
            "     where  m<sub>α</sub> = cos α + sin α tan φ′ / F",
            "eq",
        ),
        P(
            "F appears on both sides, so it is found by iteration. The ordinary method drops the interslice forces "
            "and gives F directly. Spencer's method writes the net interslice force Q on each slice in terms of F "
            "and θ, then requires that the forces balance (Σ Q = 0) and that the moments about the circle's centre "
            "balance (Σ Q cos(α − θ) = 0). Two equations, two unknowns: F and θ. The full derivations and sign "
            f"conventions are in {code('docs/theory.md')}."
        ),
        Spacer(1, 6),
        KeepTogether(
            [
                P("The input file", "h2"),
                P(
                    "A slope is written as its ground surface, its soils and its layers, top to bottom, in US "
                    f"units ({code('units: SI')} for metric):"
                ),
                Paragraph(
                    "name: Homogeneous dry slope<br/>"
                    "units: US<br/>"
                    "surface: [[0, 0], [20, 0], [60, 20], [100, 20]]&nbsp;&nbsp;# [x, y] in ft, left to right<br/>"
                    "soils:<br/>"
                    "&nbsp;&nbsp;Silty clay:<br/>"
                    "&nbsp;&nbsp;&nbsp;&nbsp;unit_weight: 120&nbsp;&nbsp;&nbsp;# pcf<br/>"
                    "&nbsp;&nbsp;&nbsp;&nbsp;cohesion: 200&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;# c', psf<br/>"
                    "&nbsp;&nbsp;&nbsp;&nbsp;friction_angle: 20&nbsp;# phi', degrees<br/>"
                    "layers:<br/>"
                    "&nbsp;&nbsp;- soil: Silty clay",
                    S["code"],
                ),
                P(
                    f"Every layer except the last also has a {code('bottom')}: the line of its lower boundary. "
                    "examples/two_layer.json shows one. Groundwater and surface loads are optional blocks:"
                ),
                Paragraph(
                    "water:&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;"
                    "&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;# leave out for a dry slope<br/>"
                    "&nbsp;&nbsp;piezometric_line: [[0, 0], [20, 0], [60, 12], [100, 14]]&nbsp;&nbsp;# or: ru: 0.25"
                    "<br/>"
                    "loads:<br/>"
                    "&nbsp;&nbsp;- surcharge: 400&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;# psf<br/>"
                    "&nbsp;&nbsp;&nbsp;&nbsp;x: [70, 90]&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;"
                    "&nbsp;&nbsp;# where it acts",
                    S["code"],
                ),
                P(
                    f"An optional {code('base: 0')} gives the elevation of the bottom of the model, such as rock; "
                    "no slip circle may go below it. A mistake stops the load with one line per problem, naming "
                    "where it is in the file."
                ),
            ]
        ),
        Spacer(1, 14),
    ]

    # 4. Steps
    s += [
        P("4. How it was built, step by step", "h1"),
        P(
            f"The project follows a {len(all_steps)}-step plan in five stages, worked in order. Each stage ends "
            "with a gray checkpoint: a list of things that must be true before the next stage starts. Each step "
            "below says what it involved, the decisions made and what turned up along the way; planned steps say "
            "what they will involve. This guide is updated as each step is finished."
        ),
    ]
    for stage in STAGES:
        for i, (number, title, status, what, details) in enumerate(stage["steps"]):
            block = step(number, title, status, what, details)
            if i == 0:  # keep the stage heading on the same page as its first step
                block[0] = KeepTogether([P(stage["title"], "stage"), block[0]])
            s += block
            if number == 12 and FIG_CONVERGENCE.exists():
                s += [
                    Image(str(FIG_CONVERGENCE), width=6.4 * inch, height=6.4 * inch * _aspect(FIG_CONVERGENCE)),
                    P(
                        "Factor of safety against the number of slices, on Fredlund &amp; Krahn's circle and on "
                        "ACADS 1(c)'s critical circle. Every method settles by about 12 slices; the default 30 are "
                        "within 0.1% of 200. Dotted: the published values.",
                        "small",
                    ),
                    Spacer(1, 10),
                ]
            if number == 13 and FIG_HERO.exists() and FIG_CONTOURS.exists():
                s += [
                    Image(str(FIG_HERO), width=6.4 * inch, height=6.4 * inch * _aspect(FIG_HERO)),
                    P(
                        "The hero figure: ACADS 1(c) and its critical circle by Spencer's method, found by the "
                        "search (step 11). Lengths in ft and stresses in psf, converted from the SI file.",
                        "small",
                    ),
                    Spacer(1, 8),
                    Image(str(FIG_CONTOURS), width=4.6 * inch, height=4.6 * inch * _aspect(FIG_CONTOURS)),
                    P(
                        "The lowest factor of safety at each trial centre on ACADS 1(c) (Bishop), with the critical "
                        "circle. The minimum lies well inside the grid.",
                        "small",
                    ),
                    Spacer(1, 10),
                ]
            if number == 6:
                s += [
                    Image(str(FIG_ACADS), width=6.4 * inch, height=6.4 * inch * _aspect(FIG_ACADS)),
                    P(
                        "ACADS 1(c) with Slide's critical circle, cut into 30 slices. Edges fall where the circle "
                        "crosses each layer boundary, so every slice base lies in one soil. Drawn by "
                        "slope.plot.plot_cross_section; the model is in feet inside the program.",
                        "small",
                    ),
                    Spacer(1, 10),
                ]
        s += checkpoint(*stage["checkpoint"])

    # 5. Running it
    s += [
        KeepTogether(
            [
                P("5. Running it yourself", "h1"),
                P("You need Python 3.11 or newer and Git."),
                Paragraph(
                    "git clone https://github.com/Piposaurio24/Stability-Slope-Solver.git<br/>"
                    "cd Stability-Slope-Solver<br/>"
                    "python -m venv .venv&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;# Windows, if python is not found: "
                    "py -m venv .venv<br/>"
                    ".venv\\Scripts\\activate&nbsp;&nbsp;&nbsp;&nbsp;# macOS/Linux: source .venv/bin/activate<br/>"
                    'pip install -e ".[dev]"<br/><br/>'
                    "slope run examples/acads_1c.yaml&nbsp;# F by each method, and the figures<br/>"
                    "pytest&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;"
                    "&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;# run the tests<br/>"
                    "ruff check .&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;"
                    "&nbsp;# check the code<br/>"
                    "python validation/run_validation.py&nbsp;# rerun the validation<br/>"
                    "python docs/build_guide.py&nbsp;# rebuild this guide",
                    S["code"],
                ),
            ]
        ),
        KeepTogether(
            [
                P(
                    "slope run does it all from the command line. The same steps in Python: load a slope, find the "
                    "factor of safety of a trial circle by the three methods, and search for the critical circle:"
                ),
                Paragraph(
                    "from slope import Circle, load_model, slice_circle<br/>"
                    "from slope import bishop_simplified, critical_circle, ordinary_method, spencer<br/>"
                    "from slope.plot import plot_cross_section<br/>"
                    "<br/>"
                    'm = load_model("examples/fredlund_krahn_1977.yaml")<br/>'
                    "s = slice_circle(m, Circle(xc=120, yc=90, radius=80))<br/>"
                    "s.n" + "&nbsp;" * 23 + "# 30 slices<br/>"
                    "s.weight.sum()" + "&nbsp;" * 12 + "# 257,479 lb/ft<br/>"
                    "r = ordinary_method(s)<br/>"
                    "r.fs" + "&nbsp;" * 22 + "# 1.927 (Fredlund and Krahn: 1.928)<br/>"
                    "print(r.table())" + "&nbsp;" * 10 + "# the calculation slice by slice<br/>"
                    "b = bishop_simplified(s)<br/>"
                    "b.fs, b.iterations" + "&nbsp;" * 8 + "# 2.076 in 4 iterations (F&amp;K: 2.080)<br/>"
                    "sp = spencer(s)<br/>"
                    "sp.fs, sp.theta_degrees&nbsp;&nbsp;&nbsp;# 2.072 at 14.6° (F&amp;K: 2.073)<br/>"
                    "plot_cross_section(m, s)&nbsp;&nbsp;# the slope and its slices<br/>"
                    "<br/>"
                    'a = load_model("examples/acads_1a.yaml")<br/>'
                    'c = critical_circle(a, "bishop")<br/>'
                    "print(c.summary())&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;# F = 0.986 (referee 1.00)<br/>"
                    "<br/>"
                    'w = load_model("examples/water_and_surcharge.yaml")<br/>'
                    "w.pore_pressure(60, 5)&nbsp;&nbsp;&nbsp;&nbsp;# 436.8 psf: 7 ft below the line",
                    S["code"],
                ),
            ]
        ),
        KeepTogether(
            [
                P("Project layout", "h2"),
                table(
                    [
                        ["Path", "Contents"],
                        [
                            "src/slope/",
                            "The package: soils, geometry, water, loads, inputs (file format and checks), slices, "
                            "methods/ (oms, bishop, spencer), search, benchmarks (the validation runner), plot "
                            "(the figures), cli (slope run).",
                        ],
                        [
                            "examples/",
                            "Example slopes, the benchmark inputs among them; README.md gives the command for each",
                        ],
                        [
                            "validation/",
                            "Benchmark cases, their published factors of safety, and the validation results "
                            "(run_validation.py writes results.md)",
                        ],
                        ["tests/", "Automated tests (pytest)"],
                        [
                            "docs/",
                            "theory.md (the equations), this guide and build_guide.py, which builds it; "
                            "make_figures.py and the figures in figures/",
                        ],
                        [
                            ".github/workflows/",
                            "CI: ruff and pytest on every push and pull request, and a clean install of the wheel "
                            "that runs an example on Linux and Windows",
                        ],
                        ["pyproject.toml", "Package definition, dependencies and ruff settings"],
                        [
                            "LICENSE, CONTRIBUTING.md",
                            "MIT license; how to set up and what to check before a pull request",
                        ],
                    ],
                    [1.75 * inch, 4.75 * inch],
                ),
            ]
        ),
        Spacer(1, 18),
    ]

    # 6. Limits
    s += [
        P("6. Known limitations", "h1"),
        P("These are deliberate limits of version 1; the README repeats them."),
        bullets(
            [
                "<b>Two dimensions.</b> A slope is analysed as one cross-section, as if it were infinitely long. "
                "Real slides are three-dimensional, and 2D analysis is usually somewhat conservative.",
                "<b>Circular slip surfaces only.</b> Slides along a weak thin layer follow non-circular surfaces, "
                "which this solver will not find; its factor of safety can then be too high.",
                "<b>Very steep slopes.</b> The sliding mass is everything between the circle's two crossings of "
                "the ground. Above about 60° the critical circle would run on under the ground in front of the toe, "
                "so the solver's lowest factor of safety is higher than Taylor's: 2.5% at 75°, 11% on a vertical "
                "cut. Unconservative; an exit point at the toe would fix it. Kept as a version 1 limit in step 11.",
                "<b>Limit equilibrium.</b> It finds the factor of safety, not how far the slope moves. One factor "
                "of safety applies to every slice.",
                "<b>Drained strength by default.</b> Soils are described by c′ and φ′. A short-term undrained "
                "analysis can still be run by entering the undrained strength as c with φ = 0 and no pore "
                "pressure.",
                "<b>Water is given, not computed.</b> Pore pressure comes from a piezometric line or "
                "r<sub>u</sub>; there is no seepage analysis. Suction above the water line is ignored, and "
                "water ponded against the slope is not modelled (a file with one is rejected).",
                "<b>Not included:</b> earthquake loads, reinforcement and anchors, and tension cracks. Non-circular "
                "surfaces and a seismic coefficient are listed as version 2 ideas.",
                "<b>US units</b> (ft, pcf, psf, degrees) inside the solver; input files may also be in SI.",
                "<b>Not a design tool.</b> It is a portfolio project. Designs need checked commercial software and "
                "an engineer's judgment.",
            ]
        ),
        Spacer(1, 6),
        KeepTogether(
            [
                P("7. References", "h1"),
                bullets(
                    [
                        "Duncan, J. M., Wright, S. G. and Brandon, T. L. (2014). "
                        "<i>Soil Strength and Slope Stability</i>, "
                        "2nd ed. Wiley. The main reference for this project.",
                        "US Army Corps of Engineers (2003). <i>Slope Stability</i>. Engineer Manual EM 1110-2-1902.",
                        "Bishop, A. W. (1955). The use of the slip circle in the stability analysis of slopes. "
                        "<i>Géotechnique</i>, 5(1), 7–17.",
                        "Fredlund, D. G. and Krahn, J. (1977). Comparison of slope stability methods of analysis. "
                        "<i>Canadian Geotechnical Journal</i>, 14(3), 429–439.",
                        "Giam, P. S. K. and Donald, I. B. (1989). <i>Example problems for testing soil slope "
                        "stability programs</i>. Civil Engineering Research Report 8/1989, Monash University.",
                        "Rocscience. <i>Slide2 Slope Stability Verification Manual</i>; Seequent. <i>GeoStudio "
                        "Slope Stability Verification Manual</i>. Source of the benchmark geometry and values.",
                        "Spencer, E. (1967). A method of analysis of the stability of embankments assuming parallel "
                        "inter-slice forces. <i>Géotechnique</i>, 17(1), 11–26.",
                        "Taylor, D. W. (1937). Stability of earth slopes. <i>Journal of the Boston Society of Civil "
                        "Engineers</i>, 24(3), 197–246.",
                        "Whitman, R. V. and Bailey, W. A. (1967). Use of computers for slope stability analysis. "
                        "<i>Journal of the Soil Mechanics and Foundations Division</i>, ASCE, 93(SM4), 475–498.",
                    ]
                ),
            ]
        ),
    ]
    return s


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    draw_slope_figure()
    draw_slice_figure()
    draw_acads_figure()
    doc = SimpleDocTemplate(
        str(OUT),
        pagesize=letter,
        leftMargin=inch,
        rightMargin=inch,
        topMargin=0.9 * inch,
        bottomMargin=0.9 * inch,
        title="Slope Stability Solver: project guide",
        author="Slope Stability Solver project",
        subject="How the project works and how it was built",
    )
    doc.build(story(), onFirstPage=_footer, onLaterPages=_footer)
    print(f"Wrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
