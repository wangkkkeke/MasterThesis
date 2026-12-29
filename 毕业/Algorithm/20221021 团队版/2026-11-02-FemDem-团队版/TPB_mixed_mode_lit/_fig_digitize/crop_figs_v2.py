# -*- coding: utf-8 -*-
"""Refine crops using multiple candidate boxes; save grids for inspection."""
from PIL import Image, ImageDraw, ImageFont
import os

out = r'D:\WK\毕业\thesis_audit_report_2026-10-27\TPB_mixed_mode_lit\_fig_digitize'

# Based on page_05 successful overview: figures occupy left ~48% and right ~48%
# Page 2888 (page_05): Fig4c top-left; Fig5a mid-left; Fig5b/c lower; Fig6 right
# Page 2887 (page_04): Fig4a top-right or mid? Need try several
# Page 2889 (page_06): Fig8 left column mid-page

candidates = {
    'p04': {
        'src': 'page_04_z35.png',
        'boxes': {
            # try right column figures
            'r_top': (0.48, 0.05, 0.98, 0.38),
            'r_mid': (0.48, 0.35, 0.98, 0.68),
            'r_bot': (0.48, 0.65, 0.98, 0.95),
            'l_bot': (0.02, 0.55, 0.50, 0.92),
            'l_mid': (0.02, 0.30, 0.50, 0.60),
        }
    },
    'p05': {
        'src': 'page_05_z35.png',
        'boxes': {
            'L1': (0.02, 0.02, 0.50, 0.36),
            'L2': (0.02, 0.36, 0.50, 0.66),
            'L3': (0.02, 0.66, 0.50, 0.96),
            'R1': (0.50, 0.02, 0.98, 0.36),
            'R2': (0.50, 0.36, 0.98, 0.66),
            'R3': (0.50, 0.66, 0.98, 0.96),
        }
    },
    'p06': {
        'src': 'page_06_z35.png',
        'boxes': {
            'L1': (0.02, 0.18, 0.52, 0.48),
            'L2': (0.02, 0.45, 0.52, 0.72),
            'L3': (0.02, 0.68, 0.52, 0.95),
            'R1': (0.48, 0.18, 0.98, 0.48),
            'R2': (0.48, 0.45, 0.98, 0.72),
            'R3': (0.48, 0.68, 0.98, 0.95),
            # Fig8 might be larger left block
            'Lbig_top': (0.02, 0.20, 0.58, 0.55),
            'Lbig_bot': (0.02, 0.50, 0.58, 0.88),
        }
    },
}

for tag, conf in candidates.items():
    im = Image.open(os.path.join(out, conf['src']))
    w, h = im.size
    for name, (x0, y0, x1, y1) in conf['boxes'].items():
        box = (int(x0*w), int(y0*h), int(x1*w), int(y1*h))
        crop = im.crop(box)
        path = os.path.join(out, f'v2_{tag}_{name}.png')
        crop.save(path)
        print(path, crop.size)
