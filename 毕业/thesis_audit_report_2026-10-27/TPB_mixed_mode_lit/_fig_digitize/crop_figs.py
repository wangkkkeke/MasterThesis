# -*- coding: utf-8 -*-
"""Crop candidate figure regions from rendered pages for digitization."""
from PIL import Image
import os

out = r'D:\WK\毕业\thesis_audit_report_2026-10-27\TPB_mixed_mode_lit\_fig_digitize'

# page_04 has Fig.4(a)(b); page_05 has Fig.4(c), Fig.5, Fig.6; page_06 has Fig.8
# Coordinates are fractions of width/height; tune after inspection.

crops = {
    'page_04_z35.png': {
        'fig4a_aw04_Yi': (0.02, 0.08, 0.52, 0.42),   # left column upper - guess
        'fig4b_aw05_Yi': (0.02, 0.42, 0.52, 0.72),
    },
    'page_05_z35.png': {
        'fig4c_aw06_Yi': (0.02, 0.05, 0.48, 0.38),
        'fig5a_aw04_Yii': (0.02, 0.38, 0.48, 0.68),
        'fig5b_aw05_Yii': (0.02, 0.68, 0.48, 0.95),
        'fig6a_aw04_T': (0.48, 0.05, 0.98, 0.38),
    },
    'page_06_z35.png': {
        'fig8a_Yi_dW05': (0.02, 0.28, 0.55, 0.58),
        'fig8b_Yii_dW05': (0.02, 0.58, 0.55, 0.88),
        'fig8c_T_dW05': (0.50, 0.55, 0.98, 0.88),
        'fig8_legend_area': (0.55, 0.28, 0.98, 0.55),
    },
}

for page, regions in crops.items():
    path = os.path.join(out, page)
    im = Image.open(path)
    w, h = im.size
    print(page, w, h)
    for name, (x0, y0, x1, y1) in regions.items():
        box = (int(x0*w), int(y0*h), int(x1*w), int(y1*h))
        crop = im.crop(box)
        op = os.path.join(out, f'crop_{name}.png')
        crop.save(op)
        print(' ', name, box, crop.size)
