"""Redraw display-only endpoint forests from the frozen endpoint export.

Filters and Wilson limits reproduce the supplied R figure functions. Duplicate
study labels use concise endpoint IDs for readable, traceable display. No
synthesis model is fitted here.
"""
from __future__ import annotations

from collections import Counter
import math
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from openpyxl import load_workbook

root = Path(__file__).resolve().parent
input_path = root / 'input' / 'Supplementary_file_2_Revised.xlsx'
workbook = load_workbook(input_path, read_only=True, data_only=True)
rows = workbook['Analysis_Endpoints'].values
header = next(rows)
data = [dict(zip(header, row)) for row in rows]
workbook.close()
out = root / 'figures' / 'redrawn_forests'
out.mkdir(parents=True, exist_ok=True)

def load_font(size, bold=False):
    choices = ('arialbd.ttf', 'DejaVuSans-Bold.ttf') if bold else ('arial.ttf', 'DejaVuSans.ttf')
    for name in choices:
        try:
            return ImageFont.truetype(name, size)
        except OSError:
            pass
    return ImageFont.load_default(size=size)

font_title = load_font(42, bold=True)
font_panel = load_font(31, bold=True)
font_row = load_font(27)
font_small = load_font(24)

def limits(events, total):
    z = 1.959963984540054
    p = events / total
    den = 1 + z*z/total
    centre = (p + z*z/(2*total))/den
    half = z*math.sqrt((p*(1-p)+z*z/(4*total))/total)/den
    return max(0, centre-half), min(1, centre+half)

def prepare(records):
    counts = Counter(f"{r['Canonical_Study_ID']} ({r['R']}/{r['N']})" for r in records)
    prepared = []
    for r in records:
        base = f"{r['Canonical_Study_ID']} ({r['R']}/{r['N']})"
        label = base + (f" — {r['Endpoint_ID']}" if counts[base] > 1 else '')
        n, events = int(r['N']), int(r['R'])
        assert n > 0 and 0 <= events <= n, r['Endpoint_ID']
        p = events/n
        low, high = limits(events, n)
        prepared.append((p, label, low, high, r['Endpoint_ID']))
    assert len({r[1] for r in prepared}) == len(prepared)
    return sorted(prepared, key=lambda x: (x[0], x[1]))

def plot(records, title, subtitle, filename):
    width, height = 2100, 2800
    image = Image.new('RGB', (width, height), 'white')
    draw = ImageDraw.Draw(image)
    label_left, plot_left, plot_right = 70, 1160, 2020
    top, bottom = 245, 2530
    row_height = (bottom-top)/len(records)
    label_height = draw.textbbox((0, 0), 'Ag', font=font_row)[3]
    assert row_height >= label_height + 10, (filename, len(records), row_height)
    draw.text((label_left, 55), title, fill='#203864', font=font_title)
    draw.text((label_left, 119), subtitle, fill='#444444', font=font_panel)
    draw.text((label_left, 190), 'Study record (resistant/tested)', fill='#555555', font=font_small)
    for tick in (0, .25, .5, .75, 1):
        x = plot_left + tick*(plot_right-plot_left)
        draw.line((x, top-10, x, bottom+12), fill='#e1e6ec', width=3)
        draw.text((x-24, bottom+28), f'{tick:.0%}', fill='#444444', font=font_small)
    for i, (p, label, low, high, _) in enumerate(records):
        y = top + (i+.5)*row_height
        assert draw.textbbox((0,0), label, font=font_row)[2] < plot_left-label_left-20, label
        draw.text((label_left, y-16), label, fill='#222222', font=font_row)
        lo_x = plot_left + low*(plot_right-plot_left)
        hi_x = plot_left + high*(plot_right-plot_left)
        p_x = plot_left + p*(plot_right-plot_left)
        draw.line((lo_x, y, hi_x, y), fill='#777777', width=5)
        draw.line((lo_x, y-9, lo_x, y+9), fill='#777777', width=4)
        draw.line((hi_x, y-9, hi_x, y+9), fill='#777777', width=4)
        draw.ellipse((p_x-8, y-8, p_x+8, y+8), fill='#0072B2', outline='white', width=2)
    draw.text((plot_left+95, bottom+87), 'Observed resistance proportion (95% Wilson CI)', fill='#333333', font=font_small)
    draw.text((label_left, height-115), f'n = {len(records)} drug-stratum-specific endpoints; sorted by observed proportion. No pooled estimate shown.',
              fill='#555555', font=font_small)
    image.save(out / filename, dpi=(300,300), optimize=True)
    print(filename, len(records))

amikacin = prepare([r for r in data if r['Drug']=='AMK' and r['Analysis_Level']=='overall'])
assert len(amikacin) == 130
for index in range(4):
    panel = chr(ord('A')+index)
    start, end = index*33, min((index+1)*33, len(amikacin))
    plot(amikacin[start:end], 'Amikacin resistance in MABC',
         f'Supplementary Figure S1{panel} · endpoints {start+1}–{end} of 130', f'Figure_S1{panel}.png')

for panel, subspecies, expected in [('A','abscessus',48),('B','massiliense',39),('C','bolletii',17)]:
    subset = prepare([r for r in data if r['Drug']=='CLR' and r['CLR_Reading_Group']=='Extended_D14' and r['Analysis_Level']==subspecies])
    assert len(subset) == expected
    plot(subset, f'Clarithromycin day-14 resistance: subsp. {subspecies}',
         f'Supplementary Figure S3{panel} · {expected} endpoints', f'Figure_S3{panel}.png')

# Display-only early-reading forests use the frozen endpoint export; no pooled model is refitted.
early_groups = {'Early_D3', 'Early_D4_D5'}
overall_early = prepare([r for r in data if r['Drug']=='CLR' and r['Analysis_Level']=='overall'
                         and r['CLR_Reading_Group'] in early_groups])
assert len(overall_early) == 78
for i, panel in enumerate('BCD'):
    subset = overall_early[i*26:(i+1)*26]
    plot(subset, 'Clarithromycin early-reading resistance in MABC',
         f'Supplementary Figure S2{panel} · days 3–5, endpoints {i*26+1}–{i*26+len(subset)} of 78',
         f'Figure_S2{panel}.png')
for panel, subspecies, start, end in [('D','abscessus',0,20),('E','abscessus',20,41),
                                      ('F','massiliense',0,34),('G','bolletii',0,14)]:
    records = prepare([r for r in data if r['Drug']=='CLR' and r['Analysis_Level']==subspecies
                       and r['CLR_Reading_Group'] in early_groups])
    subset = records[start:end]
    plot(subset, f'Clarithromycin early-reading resistance: subsp. {subspecies}',
         f'Supplementary Figure S3{panel} · days 3–5; endpoint display only', f'Figure_S3{panel}.png')
