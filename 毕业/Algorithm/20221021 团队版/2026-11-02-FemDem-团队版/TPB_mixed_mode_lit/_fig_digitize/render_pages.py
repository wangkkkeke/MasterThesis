# -*- coding: utf-8 -*-
import fitz
import os

pdf = r'D:\WK\毕业\Algorithm\三点弯曲\Investigation on mixed-mode fracture behavior of sand stone using a SENDB specimen.pdf'
out = r'D:\WK\毕业\thesis_audit_report_2026-10-27\TPB_mixed_mode_lit\_fig_digitize'
os.makedirs(out, exist_ok=True)
doc = fitz.open(pdf)
print('pages', doc.page_count)
for i in range(doc.page_count):
    page = doc[i]
    text = page.get_text()
    compact = text.replace(' ', '')
    hits = [k for k in ['图4', '图5', '图8', 'Fig.4', 'Fig.5', 'Fig.8', 'a/W=0.4', 'YI'] if k in compact or k in text]
    print(f'page {i+1}: hits={hits}')
    zoom = 3.5
    mat = fitz.Matrix(zoom, zoom)
    pix = page.get_pixmap(matrix=mat, alpha=False)
    path = os.path.join(out, f'page_{i+1:02d}_z35.png')
    pix.save(path)
    print(' saved', os.path.basename(path), pix.width, pix.height)
