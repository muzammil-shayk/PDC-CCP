"""Build the Phase 1 PDFs from the markdown sources in docs/src/.

Usage (from the repository root, in a Python environment with reportlab and matplotlib):
    python docs/figures.py        # draws the figures into docs/build/
    python docs/build_pdfs.py     # writes 01_..., 02_..., 04_..., Contribution_Log.pdf

Supports a small markdown subset: # / ## / ### headings, paragraphs, "- " bullets,
10^-5 style superscripts,
"1. " numbered items, pipe tables, ``` code blocks, ![caption](file) images,
**bold**, *italic* and `code`. Anything else is printed as plain text.
"""
import os
import re
import sys
from xml.sax.saxutils import escape

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (CondPageBreak, Image, KeepTogether, ListFlowable, ListItem, Paragraph,
                                SimpleDocTemplate, Spacer, Table, TableStyle, XPreformatted)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, "docs", "src")
BUILD = os.path.join(ROOT, "docs", "build")
DOCS = ["01_Problem_Analysis", "02_Decomposition_Design", "04_Baseline_Performance",
        "Contribution_Log"]

FONT_DIR = "/System/Library/Fonts/Supplemental"   # macOS; change on other systems
pdfmetrics.registerFont(TTFont("Body", f"{FONT_DIR}/Arial.ttf"))
pdfmetrics.registerFont(TTFont("Body-Bold", f"{FONT_DIR}/Arial Bold.ttf"))
pdfmetrics.registerFont(TTFont("Body-Italic", f"{FONT_DIR}/Arial Italic.ttf"))
pdfmetrics.registerFont(TTFont("Body-BoldItalic", f"{FONT_DIR}/Arial Bold Italic.ttf"))
pdfmetrics.registerFontFamily("Body", normal="Body", bold="Body-Bold",
                              italic="Body-Italic", boldItalic="Body-BoldItalic")
pdfmetrics.registerFont(TTFont("Mono", "/System/Library/Fonts/Menlo.ttc", subfontIndex=0))

BLUE = colors.HexColor("#1F3A5F")
S = {
    "title": ParagraphStyle("title", fontName="Body-Bold", fontSize=18, leading=22,
                            textColor=BLUE, spaceAfter=4),
    "h1": ParagraphStyle("h1", fontName="Body-Bold", fontSize=14, leading=18,
                         textColor=BLUE, spaceBefore=10, spaceAfter=4),
    "h2": ParagraphStyle("h2", fontName="Body-Bold", fontSize=11.5, leading=15,
                         textColor=BLUE, spaceBefore=8, spaceAfter=3),
    "body": ParagraphStyle("body", fontName="Body", fontSize=10, leading=13.5, spaceAfter=5),
    "cell": ParagraphStyle("cell", fontName="Body", fontSize=8.8, leading=11),
    "cellh": ParagraphStyle("cellh", fontName="Body-Bold", fontSize=8.8, leading=11,
                            textColor=colors.white),
    "code": ParagraphStyle("code", fontName="Mono", fontSize=8.2, leading=10.5,
                           backColor=colors.HexColor("#F3F4F6"), borderPadding=4,
                           spaceBefore=4, spaceAfter=8),
    "caption": ParagraphStyle("caption", fontName="Body-Italic", fontSize=9, leading=11,
                              alignment=TA_CENTER, spaceAfter=8),
}


def inline(text):
    """Escape text, then turn **bold**, *italic* and `code` into reportlab markup."""
    parts = re.split(r"(`[^`]+`)", text)
    out = []
    for p in parts:
        if p.startswith("`") and p.endswith("`") and len(p) > 1:
            out.append(f'<font name="Mono">{escape(p[1:-1])}</font>')
        else:
            p = escape(p)
            p = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", p)
            p = re.sub(r"(?<![\w*])\*(?!\s)(.+?)(?<!\s)\*(?![\w*])", r"<i>\1</i>", p)
            p = re.sub(r"\^(-?\d+)", r"<super>\1</super>", p)   # 10^-5 -> superscript
            out.append(p)
    return "".join(out)


def make_table(rows):
    header, body = rows[0], rows[2:]          # rows[1] is the |---| line
    data = [[Paragraph(inline(c), S["cellh"]) for c in header]]
    data += [[Paragraph(inline(c), S["cell"]) for c in r] for r in body]
    width = A4[0] - 40 * mm
    cells = [[r[k] if k < len(r) else "" for r in [header] + body] for k in range(len(header))]
    # Columns whose longest entry is short get their natural width (no wrapping);
    # the rest share the remaining width by their text length.
    longest = [max(len(c) for c in col) for col in cells]
    fixed = {k: n * 6.0 + 14 for k, n in enumerate(longest) if n <= 16}
    rest = width - sum(fixed.values())
    weights = {k: min(n, 45) for k, n in enumerate(longest) if k not in fixed}
    widths = [fixed[k] if k in fixed else rest * weights[k] / sum(weights.values())
              for k in range(len(header))]
    if not weights:                       # all columns short: stretch to the full width
        widths = [w * width / sum(widths) for w in widths]
    t = Table(data, colWidths=widths, repeatRows=1)
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), BLUE),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#EEF2F7")]),
        ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#B8C2CC")),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("TOPPADDING", (0, 0), (-1, -1), 3), ("BOTTOMPADDING", (0, 0), (-1, -1), 3),
    ]))
    return t


def split_row(line):
    return [c.strip() for c in line.strip().strip("|").split("|")]


def parse(md):
    story, lines, i = [], md.splitlines(), 0
    while i < len(lines):
        line = lines[i]
        if line.startswith("```"):
            j = i + 1
            while not lines[j].startswith("```"):
                j += 1
            story.append(XPreformatted(escape("\n".join(lines[i + 1:j])), S["code"]))
            i = j + 1
        elif line.startswith("# "):
            story.append(Paragraph(inline(line[2:]), S["title"]))
            i += 1
        elif line.startswith("## "):
            story.append(CondPageBreak(90))   # no heading alone at a page bottom
            story.append(Paragraph(inline(line[3:]), S["h1"]))
            i += 1
        elif line.startswith("### "):
            story.append(CondPageBreak(70))
            story.append(Paragraph(inline(line[4:]), S["h2"]))
            i += 1
        elif line.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].startswith("|"):
                rows.append(split_row(lines[i]))
                i += 1
            story.append(make_table(rows))
            story.append(Spacer(1, 6))
        elif line.startswith("!["):
            m = re.match(r"!\[(.*)\]\((.+?)(?:\s+(\d+))?\)", line)
            path = os.path.join(BUILD, m.group(2))
            img = Image(path)
            w = (A4[0] - 40 * mm) * (int(m.group(3)) / 100 if m.group(3) else 1)
            img.drawHeight = img.drawHeight * w / img.drawWidth
            img.drawWidth = w
            story.append(KeepTogether([img, Paragraph(inline(m.group(1)), S["caption"])]))
            i += 1
        elif re.match(r"^(- |\d+\. )", line):
            numbered = bool(re.match(r"^\d+\. ", line))
            items = []
            while i < len(lines) and re.match(r"^(- |\d+\. |  \S)", lines[i]):
                if lines[i].startswith("  "):
                    items[-1] += " " + lines[i].strip()
                else:
                    items.append(re.sub(r"^(- |\d+\. )", "", lines[i]))
                i += 1
            story.append(ListFlowable(
                [ListItem(Paragraph(inline(t), S["body"]), leftIndent=14) for t in items],
                bulletType="1" if numbered else "bullet", start="1" if numbered else None,
                bulletFormat="%s." if numbered else None,
                bulletFontName="Body", bulletFontSize=9, leftIndent=14))
        elif line.strip() == "":
            i += 1
        else:
            para = [line]
            i += 1
            while i < len(lines) and lines[i].strip() and not re.match(
                    r"^(#|\||```|!\[|- |\d+\. )", lines[i]):
                para.append(lines[i])
                i += 1
            story.append(Paragraph(inline(" ".join(para)), S["body"]))
    return story


def footer(canvas, doc):
    canvas.saveState()
    canvas.setFont("Body", 8.5)
    canvas.setFillColor(colors.grey)
    canvas.drawString(20 * mm, 10 * mm, f"SmogCast Phase 1 - {doc.title}")
    canvas.drawRightString(A4[0] - 20 * mm, 10 * mm, f"Page {doc.page}")
    canvas.restoreState()


def missing_glyphs(md):
    """Characters the fonts cannot draw (they would print as empty boxes)."""
    body = pdfmetrics.getFont("Body").face.charToGlyph
    mono = pdfmetrics.getFont("Mono").face.charToGlyph
    return sorted({ch for ch in md if ord(ch) > 126 and ord(ch) not in body
                   and ord(ch) not in mono})


def build(name):
    with open(os.path.join(SRC, name + ".md"), encoding="utf-8") as f:
        md = f.read()
    bad = missing_glyphs(md)
    if bad:
        sys.exit(f"{name}.md: the fonts cannot draw {bad}; write them differently")
    out = os.path.join(ROOT, name + ".pdf")
    doc = SimpleDocTemplate(out, pagesize=A4, leftMargin=20 * mm, rightMargin=20 * mm,
                            topMargin=18 * mm, bottomMargin=18 * mm,
                            title=name.replace("_", " "), author="SmogCast group")
    doc.build(parse(md), onFirstPage=footer, onLaterPages=footer)
    print("wrote", os.path.relpath(out, ROOT))


if __name__ == "__main__":
    for n in (sys.argv[1:] or DOCS):
        build(n)
