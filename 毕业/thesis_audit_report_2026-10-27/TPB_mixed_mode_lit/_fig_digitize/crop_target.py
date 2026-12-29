# -*- coding: utf-8 -*-
from PIL import Image
import os
out = r'D:\WK\毕业\thesis_audit_report_2026-10-27\TPB_mixed_mode_lit\_fig_digitize'

# Precise crops for digitization targets
targets = [
    # Fig.4(a) YI a/W=0.4 from page 04 right bottom - refine to only panel (a)
    ('page_04_z35.png', 'TARGET_fig4a_Yi_aw04.png', (0.48, 0.62, 0.98, 0.82)),
    # Also larger include both a and b for context
    ('page_04_z35.png', 'TARGET_fig4ab_Yi.png', (0.48, 0.62, 0.98, 0.95)),
    # Fig.5(a) YII a/W=0.4 from page 05 left mid
    ('page_05_z35.png', 'TARGET_fig5a_Yii_aw04.png', (0.02, 0.36, 0.50, 0.58)),
    ('page_05_z35.png', 'TARGET_fig5abc_Yii.png', (0.02, 0.36, 0.50, 0.96)),
    # Fig.8 panels on page 06 - try right column stack
    ('page_06_z35.png', 'TARGET_fig8a_guess.png', (0.48, 0.05, 0.98, 0.40)),
    ('page_06_z35.png', 'TARGET_fig8b_guess.png', (0.48, 0.28, 0.98, 0.58)),
    ('page_06_z35.png', 'TARGET_fig8ab_left.png', (0.02, 0.35, 0.55, 0.85)),
    # Fig.3 for beta=0 mid-80% check
    ('page_04_z35.png', 'TARGET_fig3_front.png', (0.48, 0.18, 0.98, 0.45)),
]

for src, name, (x0,y0,x1,y1) in targets:
    im = Image.open(os.path.join(out, src))
    w,h = im.size
    box = (int(x0*w), int(y0*h), int(x1*w), int(y1*h))
    crop = im.crop(box)
    crop.save(os.path.join(out, name))
    print(name, box, crop.size)
