import os
from pathlib import Path
import csv,json,collections,re,shutil
rev=Path('figures');rev.mkdir(exist_ok=True)
def rd(f):return list(csv.DictReader(open(f+'.csv',encoding='utf-8-sig')))
E={x['key']:x for x in rd('estimates')}
D={r['Endpoint_ID']:r for r in rd('R2_input')}
ids=collections.defaultdict(list)
for r in rd('model_ids'):
 if r['fitted']=='1':ids[r['key']].append(r['id'])
main='AMK D14 FOX IPM LZD CIP MXF DOX MIN SXT'.split()
sub='abscessus massiliense bolletii'.split()
clr=['Early','Strict','D14']+sub
cat=['FOX','IPM','LZD'];outcomes={'S':'Susceptible','I':'Intermediate','R':'Resistant','NS':'Non-susceptible'}
sir=[k+'_'+j for k in cat for j in outcomes]
names=dict(zip(main,['Amikacin','Clarithromycin (extended)','Cefoxitin','Imipenem','Linezolid','Ciprofloxacin','Moxifloxacin','Doxycycline','Minocycline','Trimethoprim–sulfamethoxazole']))
def pct(x):return '%.1f'%(float(x)*100)
def ci(x,p='CI'):return pct(x[p+'_lower'])+'–'+pct(x[p+'_upper'])
def simple(k):
 x=E[k];return [x['k_endpoints'],x['n_independent_studies'],format(int(x['N_tested']),',').replace(',',' '),pct(x['Pooled_estimate']),ci(x),ci(x,'PI')]
def rows(k):return [D[i]for i in ids[k]]
def nuniq(a,c):return len({x[c]for x in a})
def fmt(x):return '%.3f'%float(x)

from PIL import Image,ImageFont,ImageDraw
import math
navy='#193954';teal='#007572';gray='#536a7d';orange='#a64719'
def draw(n,w=1940,h=1340):
 global a,g,W,H,scale
 W=w;H=h
 scale=2 if n in (2,3,4,5) else 1
 a=Image.new('RGB',(w*scale,h*scale),'white');g=ImageDraw.Draw(a)
def txt(x,y,s,size=34,b=False,color=navy,anchor='lm',it=False):
 font=ImageFont.truetype(('DejaVuSans-Bold.ttf' if b else 'DejaVuSans-Oblique.ttf' if it else 'DejaVuSans.ttf') if os.getenv('DEJAVU') else 'arial'+('bd' if b else 'i' if it else '')+'.ttf',int(size*scale))
 g.text((x*scale,y*scale),str(s),fill=color,font=font,anchor=anchor)
def line(x,y,X,Y,c=gray,w=3):g.line(tuple(v*scale for v in (x,y,X,Y)),fill=c,width=w*scale)
def dot(x,y,c=teal,r=11):g.ellipse(tuple(v*scale for v in (x-r,y-r,x+r,y+r)),fill=c)
def save(n):
 (a.resize((W,H),Image.Resampling.LANCZOS) if scale>1 else a).save('plot'+str(n)+'.png',dpi=(300,300))
 if n in (2,3,4,5):a.save(rev/f'Figure_{n}.tiff',compression='tiff_lzw',dpi=(600,600))
def axis(L,R,top,bottom):
 for i in range(0,101,20):
  x=L+(R-L)*i/100
  line(x,top,x,bottom,'#d9e1e7',2);txt(x,bottom+42,str(i)+'%',31,anchor='mm')
def forest(n,keys,labels,title,ratio,pi=False,custom=None):
 draw(n,h=int(1940*ratio));sz=min(40,int((H-240)/len(keys)*.46))
 txt(25,52,title,44,True);L=540;R=1320
 if pi:
  axis(L,R,180,H-160)
  txt((L+R)/2,H-48,'Pooled resistance (%)',32,True,navy,'mm')
  line(1340,H-55,1420,H-55,teal,12);txt(1440,H-55,'95% CI',31,False,navy)
  line(1630,H-55,1710,H-55,'#647c90',4);txt(1730,H-55,'95% PI',31,False,navy)
 else:
  axis(L,R,180,H-160)
  txt((L+R)/2,H-48,'Pooled proportion (%)' if n in (3,21) else 'Pooled resistance (%)',32,True,navy,'mm')
 txt(25,135,'Group',32,True,gray);txt(445,135,'k',32,True,gray,'mm')
 txt(1380,135,'Estimate (95% CI)'+('  |  95% PI' if pi else ''),32,True,gray)
 line(20,170,1910,170)
 for j,(k,lab)in enumerate(zip(keys,labels)):
  y=182+(j+.5)*(H-(345))/len(keys)
  x=E[k]if not custom else custom[j]
  f=lambda q:L+(R-L)*float(x[q])
  color=orange if k=='bolletii' else teal
  if n==2:txt(24,y,lab,33)
  elif n==5:
   txt(24,y,'subsp.',36)
   txt(144,y,lab,36,False,color if k=='bolletii' else navy,it=True)
  else:txt(24,y,lab,min(sz,395/max(1,len(lab)) *1.86),False,color if k=='bolletii'else navy,it=k in sub)
  txt(445,y,x['k_endpoints'],sz,anchor='mm')
  if pi:line(f('PI_lower'),y,f('PI_upper'),y,'#647c90',4)
  line(f('CI_lower'),y,f('CI_upper'),y,color,12)
  if n in (3,21) and j and j%4==0:line(20,y-(H-345)/len(keys)/2,1910,y-(H-345)/len(keys)/2,gray,2)
  vx=f('Pooled_estimate')
  if n in (3,21) and j%4 in (1,3):g.rectangle(tuple(z*scale for z in (vx-13,y-13,vx+13,y+13)),fill=navy if j%4==1 else 'white',outline=navy,width=4*scale)
  else:
   dot(vx,y,color,14)
   if n in (3,21) and j%4==2:dot(vx,y,'white',8)
  txt(1380,y,pct(x['Pooled_estimate'])+' ('+ci(x)+')'+('  |  '+ci(x,'PI')if pi else ''),min(33,sz),False,color if k=='bolletii'else navy)
 save(n)
forest(2,main,['Amikacin','Clarithromycin, extended','Cefoxitin','Imipenem','Linezolid','Ciprofloxacin','Moxifloxacin','Doxycycline','Minocycline','TMP–SMX'],'Pooled resistance by antimicrobial agent',11.5/16.5,True)
labs=[k+'   '+v for k in cat for v in outcomes.values()]
forest(3,sir,labs,'Susceptibility categories by antimicrobial agent',9.6/16.5)
forest(5,sub,['abscessus','massiliense','bolletii*'],'Clarithromycin by day 14     * Imprecise estimate ('+str(E['bolletii']['N_tested'])+' isolates)',9.2/14.7,True)
for n in (4,16):
 draw(n,h=1780);txt(30,60,'Clarithromycin resistance in '+str(len(rd('paired_candidates')))+' matched cohort records',49,True)
 summary=rd('paired_summary')[0]
 txt(30,121,'Study-level median change: +%.1f percentage points (95%% bootstrap interval %.1f–%.1f)'%tuple(float(summary[k]) for k in ('median_pp','lower','upper')),34,False,navy)
 txt(30,174,'Report / early ID',30,True,gray);txt(413,174,'N',30,True,gray,'rm')
 txt(540,174,'Circle: days 3–5',31,True,navy);txt(1120,174,'Square: by day 14',31,True,teal)
 axis(480,1840,212,1650)
 txt(1160,1750,'Clarithromycin resistance (%)',32,True,navy,'mm')
 for j,r in enumerate(sorted(rd('paired_candidates'),key=lambda r:float(r['delta_pp']))):
  y=230+j*1390/max(1,len(rd("paired_candidates"))-1);X,Y=[480+1360*int(r[t])/int(r['N'])for t in ('R_early','R_late')]
#
  e=D[r["Endpoint_ID_early"]];txt(32,y,e["Ref_display"]+" / "+e["Endpoint_ID"],25);txt(413,y,r["N"],25,anchor="rm")
  line(X,y,Y,y,'#94afbc',5);dot(X,y,navy,10);g.rectangle(tuple(z*scale for z in (Y-9,y-9,Y+9,y+9)),fill=teal)
 save(n)
for n,pre in [(17,['BMD','CLSI','CLSI2018','Low','Peer']),(18,['oneRF','serialNo'])]:
 ks=[j+'_'+k for k in ('AMK','FOX','IPM','LZD','D14')for j in pre if j+'_'+k in E]
 forest(n,ks,[k.split('_')[1].replace('D14','CLR ext.')+'   '+dict(BMD='BMD',CLSI='CLSI/NCCLS',CLSI2018='CLSI 2018+',Low='Low risk',Peer='Journal',oneRF='One per cluster',serialNo='Serial excluded')[k.split('_')[0]]for k in ks],'Sensitivity analyses',1.08 if n==17 else .73)
forest(21,sir,labs,'Joint category estimates by drug',.58,custom=[dict(k_endpoints=r['k'],Pooled_estimate=r['mean'],CI_lower=r['lower'],CI_upper=r['upper'])for r in rd('multinomial')])

def heading(lab,desc):
 text=lab+'   '+desc
 if 'subsp. ' not in text:
  txt(25,53,text,42,True)
  return
 prefix,tail=text.split('subsp. ');prefix+='subsp. '
 name,_,rest=tail.partition(' ')
 f=ImageFont.truetype('DejaVuSans-Bold.ttf' if os.getenv('DEJAVU') else 'arialbd.ttf',42)
 fi=ImageFont.truetype('DejaVuSans-Oblique.ttf' if os.getenv('DEJAVU') else 'ariali.ttf',42)
 txt(25,53,prefix,42,True)
 p=25+f.getlength(prefix)
 txt(p,53,name,42,it=True)
 if rest:txt(p+fi.getlength(name+' '),53,rest,42,True)
fig={}
def plotset(start,tag,desc,data,count,offset=0):
 data=sorted(data,key=lambda r:(r['Canonical_Study_ID'],r['Endpoint_ID']))
 for j in range(count):
  n=start+j;lo=round(j*len(data)/count);hi=round((j+1)*len(data)/count)
  z=data[lo:hi];lab=tag+chr(65+j+offset);fig[n]=f'Supplementary Figure {lab}. {desc}, results {lo+1}–{hi} of {len(data)}. Points show observed proportions with 95% Wilson intervals.'
  draw(n,h=2400 if n==5 else 2580)
  heading(lab,desc);txt(25,135,'Study and result ID',32,True,gray);txt(740,135,'R/N',32,True,gray);txt(1550,135,'Observed % (95% CI)',32,True,gray)
  line(20,171,1910,171);axis(995,1500,190,H-105)
  for i,r in enumerate(z):
   y=185+(i+.5)*(H-300)/len(z)
   q=int(r['R']);m=int(r['N']);u=q/m;t=1.96**2
   v=(u+t/(2*m))/(1+t/m);w=1.96*math.sqrt(u*(1-u)/m+t/(4*m*m))/(1+t/m)
   label=r['Canonical_Study_ID'].split('_');title=('Ananta 2018' if label==['MABC-S193'] else (r['Study_label'].split(' (')[0]+' '+r['Year'] if len(label)>1 and label[0]=='Azranyi' else ' '.join(label[:2])))+'   '+r['Endpoint_ID']
   txt(25,y,title,min(31,1240/len(title)));txt(740,y,str(q)+'/'+str(m),30)
   line(995+505*(v-w),y,995+505*(v+w),y,gray,5);dot(995+505*u,y,teal,10)
   txt(1550,y,pct(u)+' ('+pct(max(0,v-w))+'–'+pct(min(1,v+w))+')',31)
  save('s'+str(n))
plotset(1,'S1','Amikacin',rows('AMK'),4)
plotset(5,'S2','Clarithromycin by day 14',rows('D14'),1)
def other(start,tag,desc,data,count,offset):
 plotset(start,tag,desc,data,count,offset)
 
other(6,'S2','Clarithromycin at days 3–5',rows('Early'),3,1)
for j,k in enumerate(sub):
 other(9+j,'S3','Extended, subsp. '+k,rows(k),1,j)
 v=[r for r in D.values()if r['Analysis_Level']==k and r['Drug']=='CLR' and r['CLR_Reading_Group'].startswith('Early')]
 other([12,14,15][j],'S3','Days 3–5, subsp. '+k+' (descriptive)',v,[2,1,1][j],[3,5,6][j])
Path('captions.json').write_text(json.dumps(fig),'utf8')