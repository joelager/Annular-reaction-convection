"""Render every page of a PDF to PNG with PyMuPDF.

Usage:
    python tools/render_pdf_pages.py "Literature/Lundberg 1963.pdf" /tmp/lund [dpi]

Why this exists: the OCR text layer of the Lundberg (1963) PDF garbles most table
digits (for example '0~01826').  The reference values in ``data/lundberg_tables.py``
were therefore read from these page images, not from the text layer.

Useful pages in ``Literature/Lundberg 1963.pdf`` (1-based PDF page index):
    5   Table 2   eigenvalues, first kind
    7   Table 4   eigenvalues, third/fourth kind
    8   Table 5   eigenvalues, third/fourth kind
    12  Table 11  first kind, inner-wall temperature step (r* = 0.02 ... part)
    13  Table 11  continued (r* = 0.05 ... 1.0)
    27  Table 18  fourth kind, outer wall heated
Requires PyMuPDF (``import pymupdf``) in the fenicsx-011 environment.
"""
import pathlib
import sys

import pymupdf


def main(pdf, outdir, dpi=150):
    out = pathlib.Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    doc = pymupdf.open(pdf)
    for i, page in enumerate(doc, start=1):
        page.get_pixmap(dpi=dpi).save(out / f"p{i:02d}.png")
    print(f"wrote {doc.page_count} pages to {out}")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 150)
