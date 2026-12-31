"""Extract the fixed, value-only Supplementary file 2. The checksum is checked by run.py."""
import csv,re,zipfile,xml.etree.ElementTree as ET
def extract(path,out):
 tables=dict(study_flow='Study_flow',mapping='Study_Mapping',sir_data='SIR_Data',jbi_data='Risk_of_Bias',Alternative_counts='Alternative_counts',R2_input='Analysis_Endpoints',candidate_results='Candidate_results',eligibility='Eligibility',pairs_check='Pairs',dates='Study_Methods',audit='Model_membership',reference='Sensitivity_Analyses',paired_check='Matched_readings',expected_multinomial='Joint_model',expected_regression='Time_MetaRegression',expected_composition_equal_N='Composition_equal_N',expected_transform='Transformations',expected_coverage='Evidence_Coverage',expected_id='Identification')
 def text(e):return ''.join(t.text or '' for t in e.findall('.//{*}t'))
 with zipfile.ZipFile(path) as z:
  names=[x.get('name') for x in ET.fromstring(z.read('xl/workbook.xml')).findall('.//{*}sheet')]
  ss=[text(x) for x in ET.fromstring(z.read('xl/sharedStrings.xml'))] if 'xl/sharedStrings.xml' in z.namelist() else []
  for name,sheet in tables.items():
   with (out/(name+'.csv')).open('w',encoding='utf8',newline='') as h:
    wr=csv.writer(h)
    for k,row in enumerate(ET.fromstring(z.read('xl/worksheets/sheet%d.xml'%(1+names.index(sheet)))).findall('.//{*}row')):
     values={}
     for cell in row.findall('{*}c'):
      i=0
      for ch in re.sub('[0-9]','',cell.get('r')):i=26*i+ord(ch)-64
      v=cell.findtext('{*}v') or ''
      if cell.get('t')=='s':v=ss[int(v)]
      if cell.get('t')=='inlineStr':v=text(cell)
      values[i]=v
     if k==0:m=max(values)
     if any(values.values()):wr.writerow([values.get(i,'') for i in range(1,m+1)])



 # A publication key, never a displayed citation or missing legacy field, defines membership.
 def read(n):
  with (out/(n+'.csv')).open(encoding='utf8',newline='')as f:return list(csv.DictReader(f))
 index={}
 for z in read('mapping'):
  for study in z['Canonical_Study_ID'].split('; '):
   index.setdefault(study,{})[z['Publication_ID']]=str(int(z['Scenario_ID'].removeprefix('P')))
 for n in ('candidate_results','R2_input'):
  rows=read(n)
  for row in rows:
   m=index[row['Canonical_Study_ID']]
   ids=row['Source_publications'].split()
   if not ids or set(ids)!=set(m):raise ValueError(row['Endpoint_ID'])
   row['Report_link']=' '.join(sorted((m[j]for j in ids),key=int))
  with (out/(n+'.csv')).open('w',encoding='utf8',newline='')as f:
   w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
