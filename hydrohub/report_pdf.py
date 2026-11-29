"""Compact, non-overflowing PDF report (reportlab).

Layout: problem / given / find / assumptions, then a 3-column table
General formula | Numerical substitution | Result, then verification checks.
Long cells wrap inside their column (Paragraph cells) so nothing overflows.
"""
from __future__ import annotations
import io
from xml.sax.saxutils import escape

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import mm
from reportlab.platypus import SimpleDocTemplate, Paragraph, Table, TableStyle, Spacer

LABELS = {
    "en": ("Detailed solution", "Given", "Find", "Assumptions", "Step", "General formula", "Substitution",
           "Result", "Verification", "Warnings"),
    "tr": ("Ayrıntılı çözüm", "Verilenler", "İstenenler", "Varsayımlar", "Adım", "Genel formül", "Sayısal yerine koyma",
           "Sonuç", "Doğrulama", "Uyarılar"),
}


def report_pdf_bytes(rep: dict, lang="en") -> bytes:
    L = LABELS.get(lang, LABELS["en"])
    buf = io.BytesIO()
    doc = SimpleDocTemplate(buf, pagesize=A4, leftMargin=12 * mm, rightMargin=12 * mm, topMargin=12 * mm,
                            bottomMargin=12 * mm, title=rep.get("problem") or L[0])
    ss = getSampleStyleSheet()
    small = ParagraphStyle("s", parent=ss["Normal"], fontSize=7.5, leading=9)
    head = ParagraphStyle("h", parent=ss["Heading2"], fontSize=11, spaceAfter=4)
    P = lambda t, st=small: Paragraph(escape(str(t)), st)
    story = [Paragraph(escape(rep.get("problem") or L[0]), head)]
    if rep.get("given"):
        story.append(P(f"{L[1]}: " + ", ".join(f"{k} = {v}" for k, v in rep["given"].items())))
    if rep.get("find"):
        story.append(P(f"{L[2]}: " + ", ".join(rep["find"])))
    if rep.get("assumptions"):
        story.append(P(f"{L[3]}: " + "; ".join(rep["assumptions"])))
    story.append(Spacer(1, 4))
    rows = [[P(L[4]), P(L[5]), P(L[6]), P(L[7])]]
    for s in rep.get("steps", []):
        rows.append([P(s.get("title", "")), P(s.get("formula", "")), P(s.get("substitution", "")),
                     P(s.get("result", "") + (f" ({s['note']})" if s.get("note") else ""))])
    w = doc.width
    t = Table(rows, colWidths=[0.17 * w, 0.30 * w, 0.30 * w, 0.23 * w], repeatRows=1)
    t.setStyle(TableStyle([("GRID", (0, 0), (-1, -1), 0.3, colors.grey),
                           ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e8eef5")),
                           ("VALIGN", (0, 0), (-1, -1), "TOP")]))
    story.append(t)
    if rep.get("checks"):
        story.append(Spacer(1, 4))
        story.append(P(f"{L[8]}: " + "; ".join(f"[{'PASS' if c['passed'] else 'FAIL'}] {c['name']} {c['detail']}"
                                                 for c in rep["checks"])))
    if rep.get("warnings"):
        story.append(P(f"{L[9]}: " + "; ".join(rep["warnings"])))
    doc.build(story)
    return buf.getvalue()
