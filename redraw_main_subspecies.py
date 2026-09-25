"""Compact display of the fitted day-14 subspecies pooled estimates."""
import csv
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

root=Path(__file__).resolve().parent
out=root/'Figures_Final'
out.mkdir(exist_ok=True)
im=Image.new('RGB',(2400,1500),'white')
d=ImageDraw.Draw(im)
def load_font(size, bold=False):
 for name in (('arialbd.ttf', 'DejaVuSans-Bold.ttf') if bold else
              ('arial.ttf', 'DejaVuSans.ttf')):
  try:
   return ImageFont.truetype(name, size)
  except OSError:
   pass
 return ImageFont.load_default(size=size)

title=load_font(58, bold=True)
font=load_font(43)
small=load_font(36)
d.text((80,60),'Clarithromycin resistance at day 14 by MABC subspecies',font=title,fill='black')
d.text((80,140),'Pooled resistance proportion (point), 95% confidence interval (black), 95% prediction interval (gray)',font=small,fill='black')
x0,x1=860,2100
with (root/'output'/'targeted_extension_20260920'/'CLR_Subspecies_GLMM.csv').open(encoding='utf-8-sig',newline='') as fh:
 source={r['Analysis_level']:r for r in csv.DictReader(fh)}
rows=[]
for subspecies in ('abscessus','massiliense','bolletii'):
 r=source[subspecies]
 rows.append((f'subsp. {subspecies}',int(r['k_endpoints']),int(r['N_tested']),
              float(r['Pooled_estimate']),float(r['CI_lower']),float(r['CI_upper']),
              float(r['PI_lower']),float(r['PI_upper'])))
top,bottom=325,1210
for v in (0,.25,.5,.75,1):
 x=int(x0+v*(x1-x0))
 d.line((x,top-50,x,bottom+35),fill='#d9d9d9',width=3)
 d.text((x-30,bottom+56),f'{v:.0%}',font=small,fill='black')
for i,(label,k,n,p,lo,hi,pl,ph) in enumerate(rows):
 y=top+120+250*i
 d.text((80,y-42),label,font=font,fill='black')
 d.text((80,y+20),f'k = {k}; N = {n:,}'.replace(',',' '),font=small,fill='#444444')
 X=lambda z:int(x0+z*(x1-x0))
 d.line((X(pl),y,X(ph),y),fill='#999999',width=12)
 d.line((X(lo),y,X(hi),y),fill='black',width=12)
 for v,color in [(pl,'#999999'),(ph,'#999999'),(lo,'black'),(hi,'black')]:
  d.line((X(v),y-19,X(v),y+19),fill=color,width=5)
 d.ellipse((X(p)-16,y-16,X(p)+16,y+16),fill='black')
 d.text((2140,y-20),f'{p*100:.1f}%',font=font,fill='black')
d.text((860,1350),'Pooled resistance proportion',font=font,fill='black')
for ext in ('png','tiff','pdf'):
 p=out/f'Figure_5.{ext}'
 if ext=='png':im.save(p,dpi=(300,300),optimize=True)
 elif ext=='tiff':im.save(p,dpi=(300,300),compression='tiff_lzw')
 else:im.save(p,resolution=300)
print('Saved Figure 5')
