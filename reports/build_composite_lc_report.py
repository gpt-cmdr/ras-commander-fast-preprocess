"""Build the HEC-RAS 7.0.1 Composite LC mask defect report (PDF) from the retained evidence.

Usage (from the repository root):
    uv run --no-project --with reportlab --with pymupdf python reports/build_composite_lc_report.py

Numbers are read from evidence/d4-native-worker-dependence-701.json and
evidence/d4-clean-mask-vs-native-clc-701.json. Pages are also rendered to PNG next to the PDF
(reports/_render/) for a layout check.
"""

import json
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import LETTER
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import inch
from reportlab.platypus import (KeepTogether, ListFlowable, ListItem, Paragraph, SimpleDocTemplate,
                                Spacer, Table, TableStyle)

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "reports" / "hecras-701-composite-lc-mask-defect.pdf"
WORKERS = json.loads((REPO / "evidence" / "d4-native-worker-dependence-701.json").read_text())
CLEAN = json.loads((REPO / "evidence" / "d4-clean-mask-vs-native-clc-701.json").read_text())

INK = colors.HexColor("#1f2933")
MUTED = colors.HexColor("#52606d")
RULE = colors.HexColor("#9aa5b1")
HEAD = colors.HexColor("#e4e7eb")
BAND = colors.HexColor("#f5f7fa")

ss = getSampleStyleSheet()
body = ParagraphStyle("body", parent=ss["Normal"], fontName="Helvetica", fontSize=9.6, leading=13.2,
                      textColor=INK, spaceAfter=5, alignment=TA_LEFT)
small = ParagraphStyle("small", parent=body, fontSize=8.2, leading=10.8, textColor=MUTED)
cell = ParagraphStyle("cell", parent=body, fontSize=8.3, leading=10.4, spaceAfter=0)
cellb = ParagraphStyle("cellb", parent=cell, fontName="Helvetica-Bold")
h1 = ParagraphStyle("h1", parent=body, fontName="Helvetica-Bold", fontSize=15.5, leading=19, spaceAfter=3)
sub = ParagraphStyle("sub", parent=body, fontSize=10.2, leading=13, textColor=MUTED, spaceAfter=2)
h2 = ParagraphStyle("h2", parent=body, fontName="Helvetica-Bold", fontSize=11, leading=14,
                    spaceBefore=8, spaceAfter=3)
caption = ParagraphStyle("caption", parent=small, fontName="Helvetica-Oblique", spaceBefore=2, spaceAfter=6)


def P(text, style=body):
    return Paragraph(text, style)


def bullets(items, style=body):
    return ListFlowable([ListItem(P(t, style), leftIndent=12, value="circle") for t in items],
                        bulletType="bullet", start="•", leftIndent=12, bulletFontSize=6, bulletOffsetY=-1)


def numbered(items):
    return ListFlowable([ListItem(P(t), leftIndent=14) for t in items], bulletType="1",
                        leftIndent=14, bulletFontSize=9.6)


def table(rows, widths, header_rows=1, align_right_from=None):
    data = [[P(c, cellb if r < header_rows else cell) if isinstance(c, str) else c for c in row]
            for r, row in enumerate(rows)]
    t = Table(data, colWidths=widths, repeatRows=header_rows, hAlign="LEFT")
    style = [
        ("BACKGROUND", (0, 0), (-1, header_rows - 1), HEAD),
        ("LINEABOVE", (0, 0), (-1, 0), 0.8, RULE),
        ("LINEBELOW", (0, header_rows - 1), (-1, header_rows - 1), 0.6, RULE),
        ("LINEBELOW", (0, -1), (-1, -1), 0.8, RULE),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("TOPPADDING", (0, 0), (-1, -1), 2.5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5),
        ("LEFTPADDING", (0, 0), (-1, -1), 4),
        ("RIGHTPADDING", (0, 0), (-1, -1), 4),
    ]
    for r in range(header_rows, len(rows)):
        if (r - header_rows) % 2 == 1:
            style.append(("BACKGROUND", (0, r), (-1, r), BAND))
    t.setStyle(TableStyle(style))
    return t


def fmt(x, digits=4):
    return f"{x:.{digits}g}"


def footer(canvas, doc):
    canvas.saveState()
    canvas.setFont("Helvetica", 7.5)
    canvas.setFillColor(MUTED)
    canvas.drawString(0.85 * inch, 0.55 * inch,
                      "HEC-RAS 7.0.1 Composite LC cell-average defect report — 23 November 2026")
    canvas.drawRightString(LETTER[0] - 0.85 * inch, 0.55 * inch, f"Page {doc.page}")
    canvas.restoreState()


def build():
    runs = WORKERS["runs"]
    meta = WORKERS["meta"]
    n_real, n_total = meta["real_cells"], meta["total_cells"]
    c10k = WORKERS["result"]["cell_10000"]
    clean = CLEAN["comparisons"]["native_limit_1_4"]
    mann = clean["Cells Center Manning's n"]

    def differing_cells(run):
        return max(v["differing"] for v in run["vs_reference"].values())

    story = []
    story += [
        P("Composite LC cell averages in the HEC-RAS 7.0.1 2D geometry preprocessor depend on "
          "cell processing order and worker count", h1),
        P("Defect report for the HEC-RAS development team, Hydrologic Engineering Center", sub),
        P("23 November 2026 &nbsp;&middot;&nbsp; Prepared by: RAS Commander project contributors "
          "(independent; not affiliated with HEC or USACE)", small),
        Spacer(1, 6),
    ]

    summary = (
        "When <b>Composite LC</b> is enabled for a 2D flow area, the per-cell composite averages "
        "computed with the 2D property tables appear to include sub-grid pixels left over from "
        "previously processed cells. On HEC's Bald Eagle Creek example, about one real cell in "
        f"eight ({mann['differing']:,} of {n_real:,}) received a "
        "<i>Cells Center Manning's n</i> that differs from an average over the cell's own pixels. "
        "The same inputs, computed natively with only the managed worker limit changed (1, 2 or 4 "
        "versus 8), produced different values for a cell. A per-cell reset of the pixel mask is "
        "suggested as a correction.")
    box = Table([[P("<b>Summary.</b> " + summary, body)]], colWidths=[6.8 * inch])
    box.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, -1), BAND), ("BOX", (0, 0), (-1, -1), 0.6, RULE),
                             ("LEFTPADDING", (0, 0), (-1, -1), 8), ("RIGHTPADDING", (0, 0), (-1, -1), 8),
                             ("TOPPADDING", (0, 0), (-1, -1), 6), ("BOTTOMPADDING", (0, 0), (-1, -1), 4)]))
    story += [box, Spacer(1, 4)]

    story += [P("1. Affected version and scope", h2),
              P("HEC-RAS 7.0.1 on Windows 11 (64-bit, eight logical processors). The behavior was observed "
                "in the 2D property-table computation that RAS Mapper performs for a geometry. Other HEC-RAS "
                "versions were not tested.")]

    story += [P("2. Feature, settings and affected outputs", h2),
              bullets([
                  "A 2D flow area with a land cover (Manning's n) association and the <b>Composite LC</b> "
                  "option enabled (geometry keyword <font face='Courier'>2D Composite LC=-1</font>; column "
                  "<font face='Courier'>Composite LC</font> of <font face='Courier'>Geometry/2D Flow Areas/Attributes</font> "
                  "in the geometry HDF).",
                  "In the test case, SCS infiltration (land cover combined with hydrologic soil groups) and "
                  "percent impervious (from the land cover layer) were also associated. Multiple Face Mann n "
                  "was off.",
                  "Affected outputs, for real (non-virtual) cells: <i>Cells Center Manning's n</i>; per-cell "
                  "classification parameters such as <i>Infiltration/Curve Number</i>, <i>Abstraction Ratio</i>, "
                  "<i>Minimum Infiltration Rate</i> (and the Green-Ampt parameters when that method is used) and "
                  "<i>Percent Impervious</i>; and the dominant <i>Cell Center Classifications</i>. Virtual cells, "
                  "which are point-sampled, and face datasets were not affected.",
              ])]

    story += [P("3. Observed behavior", h2),
              P("<b>3.1 Worker-count dependence (HEC-RAS only).</b> The property tables of the same prepared "
                "geometry were recomputed natively six times, each time on a fresh copy, with the .NET managed "
                "thread-pool worker limit set to 1, 8, 2, 4, 8 and 1. All other inputs and installed files were "
                "unchanged. Outputs at limits 1, 2 and 4 were bitwise identical to each other and to two earlier "
                "repeat runs. Both runs at limit 8 were identical to each other but differed from the lower "
                "limits in one real cell (index 10000) in five composite datasets (Table 1). Repeated runs at a "
                "fixed limit were bitwise repeatable.")]

    rows = [["Worker limit", "Runs", "Real cells differing from limit 1", "Datasets differing"]]
    by_limit = {}
    for r in runs:
        by_limit.setdefault(r["limit"], []).append(r)
    for limit in sorted(by_limit):
        rs = by_limit[limit]
        diff = max(differing_cells(r) for r in rs)
        names = sorted({k.replace(" (real cells)", "").split("/")[-1]
                        for r in rs for k, v in r["vs_reference"].items() if v["differing"]})
        rows.append([str(limit), str(len(rs)), f"{diff} of {n_real:,}", ", ".join(names) if names else "none"])
    story += [KeepTogether([table(rows, [0.9 * inch, 0.5 * inch, 1.9 * inch, 3.5 * inch]),
                            P("Table 1. Native recomputation of the same geometry at different worker limits "
                              "(Bald Eagle Creek example, 2D area <i>BaldEagleCr</i>, 18,066 real cells).", caption)])]

    rows = [["Dataset (cell 10000)", "Limits 1, 2, 4", "Limit 8", "Own-pixel (clean-mask) value"],
            ["Cells Center Manning's n", fmt(c10k["limits_1_2_4"]["Cells Center Manning's n"], 7),
             fmt(c10k["limit_8"]["Cells Center Manning's n"], 7), fmt(c10k["limit_8"]["Cells Center Manning's n"], 7)],
            ["Curve Number", fmt(c10k["limits_1_2_4"]["Curve Number"], 7), fmt(c10k["limit_8"]["Curve Number"], 7),
             fmt(c10k["limit_8"]["Curve Number"], 7)],
            ["Percent Impervious (%)", fmt(c10k["limits_1_2_4"]["Percent Impervious"], 7),
             fmt(c10k["limit_8"]["Percent Impervious"], 7), fmt(c10k["limit_8"]["Percent Impervious"], 7)]]
    story += [KeepTogether([table(rows, [2.0 * inch, 1.4 * inch, 1.4 * inch, 2.0 * inch]),
                            P("Table 2. The cell that changed with the worker limit. The limit-8 values equal, "
                              "bitwise, an average over the cell's own pixels.", caption)])]

    story += [P("<b>3.2 Departure from an average over each cell's own pixels.</b> The composite averages were "
                "recomputed independently with an empty pixel mask for every cell. The same computation, when "
                "the mask is reset only at the start of each block of 4,000 consecutive cells, reproduced the "
                "native outputs bitwise for every real cell, which supports its use as a reference. With a "
                "per-cell reset, the values in Table 3 differed from native (limits 1, 2 and 4). No cell at a "
                "block start (0, 4000, 8000, 12000, 16000) differed, and differing cells occurred in all five "
                "blocks. The first differing cell is index 1, the second cell processed.")]

    def crow(label, key, unit=""):
        v = clean[key]
        pct = f"{v['differing']:,} ({v['differing_pct']:.1f}%)"
        if "max_abs_diff" in v:
            a, b = v["max_abs_values_clean_vs_native"]
            mx = f"{v['max_abs_diff']:.3g}{unit}"
            ex = f"{a:.4g} vs {b:.4g} (cell {v['max_abs_at_cell']})"
        else:
            mx, ex = "n/a (class ID)", v["examples_clean_vs_native"][0].replace(":", "; class") \
                if v.get("examples_clean_vs_native") else ""
            ex = "e.g. cell " + v["examples_clean_vs_native"][0].replace(": ", ": ").replace(" vs ", " vs ")
        return [label, pct, mx, ex]

    rows = [["Dataset (real cells only)", "Cells differing", "Max. abs. difference", "Largest case: own-pixel vs native"],
            crow("Cells Center Manning's n", "Cells Center Manning's n"),
            crow("Infiltration / Curve Number", "Infiltration/Curve Number"),
            crow("Infiltration / Abstraction Ratio", "Infiltration/Abstraction Ratio"),
            crow("Percent Impervious (%)", "Percent Impervious/Percent Impervious", " pts"),
            crow("Infiltration / Cell Center Classifications", "Infiltration/Cell Center Classifications"),
            crow("Percent Impervious / Cell Center Classifications", "Percent Impervious/Cell Center Classifications")]
    story += [KeepTogether([table(rows, [2.15 * inch, 1.15 * inch, 1.2 * inch, 2.3 * inch]),
                            P(f"Table 3. Native HEC-RAS 7.0.1 values compared with an average over each cell's own "
                              f"pixels; {n_real:,} real cells of {n_total:,} total. The largest relative difference "
                              f"in Manning's n was {100 * mann['max_rel_diff_vs_native']:.0f}% "
                              "of the native value.", caption)])]

    story += [P("4. Probable cause (inferred)", h2),
              P("The following description is inferred from native replays and has not been confirmed by "
                "HEC. For each real cell, a sub-grid of at most "
                "10,000 pixels is fitted to the cell's bounding box, the cell polygon is rasterized into a "
                "Boolean pixel mask, and each layer's values are averaged over the masked pixels. The mask "
                "appears to be a per-thread array of 10,000 entries that is reused from cell to cell. Pixels "
                "inside the current cell are set, but entries set by earlier cells are not cleared. Because each "
                "cell has its own sub-grid, a retained entry refers to a different location for the current "
                "cell, so the average can include pixels outside the cell."),
              P("Cells appear to be processed in contiguous blocks of 4,000 (a parallel loop), each block "
                "serially on one thread, with a fresh mask at the start of each block. This is consistent with "
                "the bitwise reproduction in 3.2 and with the absence of differences at block starts. At a worker "
                "limit of 8, cell 10000 appears to have started a new work partition with an empty mask, which "
                "would explain Table 2. The exact partitioning rule for each worker count was not determined; "
                "it is believed to depend on the worker count and possibly on scheduling.")]

    story += [P("5. Reproduction with HEC's example project", h2),
              P("The steps below are expected to reproduce the observations through the HEC-RAS interface. "
                "They were not themselves performed through the GUI: the native computations in Section 3 were "
                "run through a scripted call to the same RAS Mapper property-table computation."),
              numbered([
                  "The <i>BaldEagleCrkMulti2D</i> example supplied with HEC-RAS is opened in HEC-RAS 7.0.1 "
                  "(<i>BaldEagleDamBrk.prj</i>, \"Bald Eagle Creek Example Dam Break Study\"). Geometry "
                  "<i>Single 2D Area - Internal Dam Structure</i> (g09), 2D flow area <i>BaldEagleCr</i> and "
                  "plan 03 are used.",
                  "In RAS Mapper, the land cover association of the geometry is confirmed. The copy used here also "
                  "had the SCS infiltration layer and the percent impervious association from the land cover layer; "
                  "these are added if absent. The land cover association alone is expected to be sufficient to show "
                  "the effect on <i>Cells Center Manning's n</i>.",
                  "The Composite LC option of the 2D flow area (stored as <font face='Courier'>2D Composite LC=-1</font>) "
                  "is enabled, the geometry is saved, and the geometry preprocessor is run so that the setting is "
                  "written to the geometry HDF.",
                  "The project folder is copied twice. Before HEC-RAS (or RAS Mapper) is started for each copy, the "
                  "environment variables <font face='Courier'>COMPlus_ThreadPool_ForceMinWorkerThreads</font> and "
                  "<font face='Courier'>COMPlus_ThreadPool_ForceMaxWorkerThreads</font> are set to "
                  "<font face='Courier'>1</font> for the first copy and <font face='Courier'>8</font> for the second "
                  "(hexadecimal values). The 2D property tables for g09 are then computed in each copy.",
                  "<font face='Courier'>Geometry/2D Flow Areas/BaldEagleCr/Cells Center Manning's n</font>, "
                  "<font face='Courier'>.../Infiltration/*</font> and <font face='Courier'>.../Percent Impervious/*</font> "
                  "are compared between the copies. On the host used here, cell 10000 differed (Table 2). The "
                  "partition, and therefore which cells differ, may vary with the processor count of the host.",
                  "Independently of the worker count, the land cover Manning's n of cell 1 can be averaged over only "
                  "the pixels whose centers fall inside the cell on its own sub-grid. The stored value is expected to "
                  "differ (0.08637 own-pixel vs 0.08559 stored here).",
              ])]

    story += [P("6. Suggested correction", h2),
              P("It is suggested that the mask be reset for every cell: for example, by clearing the entries "
                "set for a cell after its averages are computed, by clearing the first <i>rows</i> &times; "
                "<i>columns</i> entries before rasterizing, or by allocating a cleared mask per cell. Any of these "
                "would make each cell's averages depend only on that cell's own pixels, independent of cell "
                "order, block size, worker count and scheduling. A regression check could compare outputs "
                "computed at worker limits 1 and 8, and compare a few cells with a direct average over their "
                "own pixels.")]

    story += [P("7. Potential effect on results", h2),
              P("The affected quantities are solver inputs: cell-center roughness and the infiltration and "
                "impervious parameters used for rainfall-runoff. In the example, per-cell Manning's n differed "
                "from the own-pixel value by up to 0.017 (24%), Curve Number by up to 10 and percent impervious "
                "by up to 20 percentage points, on roughly 6–12% of real cells depending on the dataset. "
                "Results computed with Composite LC on may therefore vary with mesh numbering and, as observed "
                "here, with the worker count of the host, so the same model could give slightly different "
                "results on different machines. The effect on water surface elevation, velocity and runoff "
                "volume has not been quantified. Models with many more cells than the example would have more "
                "blocks and may be affected differently.")]

    story += [P("Method notes", h2),
              bullets([
                  "The worker limit was applied through the two .NET environment variables named in step 4. They "
                  "limit managed thread-pool workers only, not the invoking thread or other operating-system "
                  "threads.",
                  "The own-pixel reference is a reimplementation of the composite pass, qualified as described "
                  "in 3.2.",
                  "All native computations were performed on disposable copies through a scripted interface to "
                  "the installed HEC-RAS 7.0.1 libraries; original project files were not modified. Machine-"
                  "readable evidence (per-run hashes, per-dataset counts and cell indices) is available on request.",
              ], small)]

    doc = SimpleDocTemplate(str(OUT), pagesize=LETTER, leftMargin=0.85 * inch, rightMargin=0.85 * inch,
                            topMargin=0.75 * inch, bottomMargin=0.8 * inch,
                            title="HEC-RAS 7.0.1 Composite LC cell-average defect",
                            author="RAS Commander project contributors",
                            subject="Defect report: Composite LC pixel mask not cleared between cells")
    doc.build(story, onFirstPage=footer, onLaterPages=footer)
    return OUT


def render(pdf):
    import pymupdf
    out = pdf.parent / "_render"
    out.mkdir(exist_ok=True)
    with pymupdf.open(pdf) as d:
        for i, page in enumerate(d, start=1):
            page.get_pixmap(dpi=110).save(out / f"page-{i}.png")
        return d.page_count


if __name__ == "__main__":
    pdf = build()
    print(pdf, "pages:", render(pdf))
