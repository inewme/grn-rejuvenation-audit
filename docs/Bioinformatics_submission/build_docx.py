# build_docx.py: rebuild a submission docx from md via pandoc, then embed the
#   five figures after their legend paragraphs (python-docx), page-width scaled.
# Usage: python build_docx.py <md> <out.docx>
# Expects figures in ./figures with the standard five names.

import os
import subprocess
import sys
import tempfile

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Inches
from docx.text.paragraph import Paragraph

BASE = os.path.dirname(os.path.abspath(__file__))

FIGS = [
    ("Figure 1.", "fig1_svz_pareto_frontiers.png"),
    ("Figure 2.", "fig2_roux_validation.png"),
    ("Figure 3.", "fig3_identity_evidence.png"),
    ("Figure 4.", "fig4_sokm_validation.png"),
    ("Figure 5.", "fig5_pdx_validation.png"),
]


def insert_picture_after(par, img_path, width_in=6.3):
    from docx.oxml.ns import qn
    new_p = par._p.makeelement(qn("w:p"), {})
    par._p.addnext(new_p)
    np = Paragraph(new_p, par._parent)
    np.alignment = WD_ALIGN_PARAGRAPH.CENTER
    np.add_run().add_picture(img_path, width=Inches(width_in))


def main(md_path, out_path):
    md_path, out_path = os.path.abspath(md_path), os.path.abspath(out_path)
    tmp = tempfile.mktemp(suffix=".docx")
    try:
        subprocess.run(["pandoc", md_path, "-o", tmp, "--from", "gfm"], check=True)
        doc = Document(tmp)

        inserted = 0
        for prefix, png in FIGS:
            img = os.path.join(BASE, "figures", png)
            assert os.path.exists(img), f"missing figure: {img}"
            anchor = next((p for p in doc.paragraphs if p.text.strip().startswith(prefix)), None)
            assert anchor is not None, f"legend paragraph not found: {prefix}"
            insert_picture_after(anchor, img)
            inserted += 1

        doc.save(out_path)
        print(f"OK: {out_path}  (figures embedded: {inserted})")
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
