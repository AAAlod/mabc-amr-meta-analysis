"""Run after reproduce.R using the Python standard library."""
from pathlib import Path
import csv,random,statistics as st,collections,re
def rd(f):
 with open(f+'.csv',encoding='utf-8-sig') as h:return list(csv.DictReader(h))
def wr(f,rs):
 with open(f+'.csv','w',encoding='utf-8',newline='')as h:
  w=csv.DictWriter(h,list(rs[0]));w.writeheader();w.writerows(rs)
D={r['Endpoint_ID']:r for r in rd('R2_input')}
R=collections.defaultdict(set)
for r in rd('model_ids'):
 if r['fitted']=='1':R[r['key']].add(r['id'])
def describe(title,x):
 g=collections.defaultdict(list)
 for r in x:g[r['Canonical_Study_ID']].append(r)
 ds=[100*sum(int(v['R_late'])-int(v['R_early'])for v in a)/sum(int(v['N'])for v in a)for a in g.values()]
 rng=random.Random(719)
 inds=[rng.choices(range(len(ds)),k=len(ds)) for _ in range(10000)]
 with open('sampling_'+title+'.csv','w',newline='') as f: csv.writer(f).writerows(inds)
 boot=sorted(st.median(ds[i] for i in rr) for rr in inds)
 return dict(subset=title,rows=len(x),studies=len(g),N=sum(int(v['N'])for v in x),median_pp=round(st.median(ds),2),lower=round(boot[249],2),upper=round(boot[9749],2))
p=rd('paired_check')
for x in p:
 a,b=D[x['Endpoint_ID_early']],D[x['Endpoint_ID_late']]
 assert a['Cohort_ID']==b['Cohort_ID'] and a['N']==b['N']==x['N']
 assert a['R']==x['R_early'] and b['R']==x['R_late']
wr('paired_summary',[describe('All',p),describe('Restricted',[x for x in p if int(x['Exclude_in_conditional_check'])==0])])
def group(x):
 p=x['AST_platform'].lower()
 return 'Sensititre or RAPMYCO' if re.search('sensititre|rapmyco',p) else 'Unknown' if p.strip()in ('','not reported','unclear','nr') else 'Other descriptions'
def region(x):
 c=x['Country']
 if c in ['China','Japan','India','Taiwan','South Korea','Singapore','Malaysia','Vietnam','Thailand','Israel','Turkey']:return 'Asia incl. Turkey'
 if c in ['United States','Canada','Brazil']:return 'Americas'
 if c=='Australia':return 'Oceania'
 if c in ['Czech Republic and Slovakia','France','Germany','Italy','Poland','Portugal','Spain','United Kingdom']:return 'Europe'
 raise ValueError(c)
def stats(b):
 return dict(k=len(b),studies=len({D[i]['Canonical_Study_ID']for i in b}),N=sum(int(D[i]['N'])for i in b),medianN=st.median(int(D[i]['N'])for i in b)if b else '')
rep=[]
for k in ['FOX','IPM','LZD']:
 b=R[k];u=R[k+'_R']
 assert all(R[k+'_'+q]==u for q in ['S','I','NS'])
 assert all(sum(int(D[i][q]) for q in 'SIR')==int(D[i]['N']) for i in u)
 for kind,f in [('Overall',lambda x:'All'),('Country',lambda x:x['Country']),('Region',region),('Publication year',lambda x:'≤2012' if int(x['Year'])<2013 else '2013–2019' if int(x['Year'])<=2019 else '≥2020'),('Platform',group),('Size',lambda x:'<50' if int(x['N'])<50 else '50–199' if int(x['N'])<200 else '≥200')]:
  for label in sorted({f(D[i])for i in b}):
   a={i for i in b if f(D[i])==label}
   for title,z in [('All',a),('Complete',a&u),('Other',a-u)]:
    rep.append(dict(drug=k,by=kind,category=label,subset=title,**stats(z),Nshare=round(stats(z)['N']/stats(a)['N'],5)))
wr('coverage',rep)
print('Study-level paired summaries and category coverage written.')