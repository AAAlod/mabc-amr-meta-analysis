from PIL import Image,ImageFont,ImageDraw
import os,sys,collections,zipfile,hashlib,re
from pathlib import Path
import xml.etree.ElementTree as et
book=Path(sys.argv[1])
assert hashlib.sha256(book.read_bytes()).hexdigest()==Path("input.sha256").read_text().strip()
z=zipfile.ZipFile(book)
names=[x.get('name')for x in et.fromstring(z.read('xl/workbook.xml')).findall('.//{*}sheet')]
ss=[''.join(x.itertext())for x in et.fromstring(z.read('xl/sharedStrings.xml'))]if 'xl/sharedStrings.xml' in z.namelist()else []
q=[]
for r in et.fromstring(z.read('xl/worksheets/sheet%d.xml'%(1+names.index('Risk_of_Bias')))).findall('.//{*}row'):
 row={}
 for c in r.findall('{*}c'):
  v=c.findtext('{*}v')or ''
  if c.get('t')=='s':v=ss[int(v)]
  if c.get('t')=='inlineStr':v=''.join(c.itertext())
  if v:row[re.sub(r'\d','',c.get('r'))]=v
 if row:q.append(row)
h,*rows=q
data=[{h[k]:v for k,v in row.items()}for row in rows]
assert len(data)==185
colors={'Yes':'#007572','Unclear':'#eeb549','No':'#b34728','N/A':'#cad5e0'}
navy='#193954'
def label(x,y,t,fs=40,anc='mm',col=navy):
 font=ImageFont.truetype('DejaVuSans.ttf' if os.getenv('DEJAVU') else 'arial.ttf',fs)
 g.text((x,y),str(t),font=font,fill=col,anchor=anc)
for k in [19,20]:
 W,H=(3200,2000) if k==19 else (3600,4800)
 im=Image.new('RGB',(W,H),'white');g=ImageDraw.Draw(im)
 for i,(v,c)in enumerate(colors.items()):
  x=W//2-1110+600*i
  g.rectangle((x,44,x+75,108),fill=c)
  label(x+105,76,v,62,'lm')
 if k==19:
  for i in range(9):
   key='Q'+str(i+1);cts=collections.Counter(r[key]for r in data)
   x=205;y=196+i*182
   label(110,y+60,key,58)
   for v,c in colors.items():
    n=cts[v];end=x+2820*n/len(data)
    if n:
     g.rectangle((x,y,end-1,y+120),fill=c)
     label((x+end)/2,y+60,n,50 if n>4 else 38,'mm','white' if v in ('Yes','No')else navy) if n>=3 else None
    x=end
   assert abs(x-3025)<0.001
  for n in range(0,101,20):label(205+n*28.2,1880,str(n)+'%',57)
 else:
  for i in range(4):
   x=i*895+37
   label(x+49,218,'Row',42)
   for j in range(9):label(x+155+j*78,218,'Q'+str(j+1),41)
   for t in range(47):
    row=47*i+t;y=t*94+285
    if row>=len(data):continue
    label(x+47,y+42,row+1,47)
    for j in range(9):
     l=x+118+j*78
     g.rectangle((l,y,l+73,y+85),fill=colors[data[row]['Q'+str(j+1)]])
 im.save('plot%d.png'%k,dpi=(450,450))
 im.thumbnail((700,920));im.save('preview%d.png'%k) if os.getenv('CHECK_PLOTS') else None
