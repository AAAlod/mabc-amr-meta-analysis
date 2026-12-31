"""PRISMA display from the reconciled final study-flow counts."""
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

import csv,os
out=Path('figures')
counts={r['Stage']:format(int(r['Count']),',').replace(',',' ') for r in csv.DictReader(open('flow_counts.csv'))}
out.mkdir(exist_ok=True)
W,H = 2400,2250
im=Image.new('RGB',(2*W,2*H),'white')
d=ImageDraw.Draw(im)
font=ImageFont.truetype('DejaVuSans.ttf' if os.getenv('DEJAVU') else 'arial.ttf',78)
small=ImageFont.truetype('DejaVuSans.ttf' if os.getenv('DEJAVU') else 'arial.ttf',62)

def box(x0,y0,x1,y1,lines,size=font):
    x0,y0,x1,y1=[2*x for x in (x0,y0,x1,y1)]
    d.rounded_rectangle((x0,y0,x1,y1),radius=100,outline='black',width=10)
    text='\n'.join(lines)
    bounds=d.multiline_textbbox((0,0),text,font=size,spacing=16,align='center')
    tw,th=bounds[2]-bounds[0],bounds[3]-bounds[1]
    d.multiline_text(((x0+x1-tw)/2,(y0+y1-th)/2-16),text,font=size,fill='black',spacing=16,align='center')

def arrow(x0,y0,x1,y1):
    d.line(tuple(2*x for x in (x0,y0,x1,y1)),fill='black',width=10)
    if x0==x1:
        pts=[(x1-14,y1-18),(x1+14,y1-18),(x1,y1+8)]
    else:
        pts=[(x1-18,y1-14),(x1-18,y1+14),(x1+8,y1)]
    d.polygon([(2*x,2*y) for x,y in pts],fill='black')

box(65,45,1085,255,['Records identified from databases',f'n = {counts["identified"]}'])
box(1370,45,2335,255,['Duplicate records removed',f'n = {counts["duplicates"]}'])
box(65,390,1085,570,['Records screened',f'n = {counts["screened"]}'])
box(1370,390,2335,570,['Records excluded',f'n = {counts["screen_excluded"]}'])
box(65,715,1085,895,['Reports sought for retrieval',f'n = {counts["sought"]}'])
box(1370,715,2335,895,['Reports not retrieved',f'n = {counts["unavailable"]}'])
box(65,1040,1085,1220,['Reports assessed for eligibility',f'n = {counts["assessed"]}'])
box(1270,1015,2335,1660,[
    f'Reports excluded (n = {counts["excluded"]})',
    f'No MABC-specific R/N data (n = {counts["no_specific"]})',
    f'Mixed/non-MABC data (n = {counts["mixed"]})',
    f'No eligible clinical AST (n = {counts["no_AST"]})',
    f'Fewer than 10 isolates or selection (n = {counts["small"]})',
    f'Non-human isolates (n = {counts["nonhuman"]})',
    f'Incomplete/overlapping report (n = {counts["incomplete"]})',
    f'No eligible verified endpoint (n = {counts["unverified"]})',
    f'Duplicate/non-primary report (n = {counts["duplicate_report"]})',
    f'Non-original/review/case report (n = {counts["nonoriginal"]})',
],small)
box(65,1950,1085,2160,[f'Studies included (n = {counts["studies"]})',f'Reports of included studies (n = {counts["included"]})'])
for coords in [(1085,150,1370,150),(575,255,575,390),(1085,480,1370,480),
               (575,570,575,715),(1085,805,1370,805),(575,895,575,1040),
               (1085,1130,1270,1130),(575,1220,575,1950)]:arrow(*coords)
im.save(out/'Figure_1.tiff',dpi=(600,600),compression='tiff_lzw')
im.resize((1600,1500),Image.Resampling.LANCZOS).save('plot1.png')
