"""Verify the mapping from the public spreadsheet to CHEMBL4823491.
Python 3.10+ standard library only. Obtain sources by passing --descargar explicitly.
Checks use compound identifiers and two compound records. Values do not enter the join.
"""
from pathlib import Path
from statistics import median
import csv,hashlib,io,json,math,re,sys,argparse,time,urllib.request,zipfile,xml.etree.ElementTree as ET
ROOT=Path(__file__).parent.resolve()
XLS='R71_jm0c02011_si_002.xlsx'
FIG='https://ndownloader.figshare.com/files/26542068'
DIGEST='14a3d297c4a3b5bdf18f8c500183cad02eedba14f6df05758f2bd10c935cea0e'
BASE='https://www.ebi.ac.uk/chembl/api/data/'
PREFIX='R71_Watanabe_'
NUMBERS=tuple('CHEMBL'+str(t)for t in range(4823487,4823492))
ASSAY=NUMBERS[-1]
DOC='CHEMBL4823245'
def verify(t,msg):
 if not t:raise ValueError(msg)
def load(p,download=False):
 def data(name,url,size=1_000_000,sha=None):
  file=p/name
  if not file.exists() and download:
   p.mkdir(parents=True,exist_ok=True)
   for i in range(3):
    try:
     with urllib.request.urlopen(url,timeout=60)as r:raw=r.read(size+1)
     break
    except OSError:
     if i==2:raise
     time.sleep(2.)
   verify(len(raw)<=size and (not sha or hashlib.sha256(raw).hexdigest()==sha),'Source length or version')
   if not sha:json.loads(raw)
   with file.open('xb')as f:f.write(raw)
  raw=file.read_bytes()
  verify(len(raw)<=size and (not sha or hashlib.sha256(raw).hexdigest()==sha),'Unexpected source')
  return raw
 def get(name,q):
  return json.loads(data(PREFIX+name+'.json',BASE+q))
 xlsx=data(XLS,FIG,200000,DIGEST)
 assay=get('ensayo','assay/'+ASSAY+'.json')
 other=get('todos','assay.json?document_chembl_id='+DOC+'&limit=100')
 desc={v['assay_chembl_id']:v['description']for v in other['assays']}
 verify(len(desc)==5 and desc[ASSAY]==assay['description']and assay['document_chembl_id']==DOC,'Assay identity')
 verify('knock out'in desc[ASSAY] and 'Unbound'in desc[ASSAY],'The public description has changed, re-evaluate')
 a={}
 for code in NUMBERS:
  tab=get(code,'activity.json?assay_chembl_id='+code+'&limit=1000')
  rows=tab['activities']
  verify(len(rows)==tab['page_meta']['total_count']==28,'Unexpected activity count')
  verify(all(v['assay_chembl_id']==code and v['document_chembl_id']==DOC and v['standard_relation']=='=' for v in rows),'Activity endpoint')
  a[code]=rows
 records={}
 for name,n in [('aparente',3610750),('dasatinib',3610753)]:
  q=get(name,'compound_record/'+str(n)+'.json')
  verify(q['document_chembl_id']==DOC and q['record_id']==n,'Unexpected compound record')
  records[n]=q
 return xlsx,desc,a,records
def workbook(xlsx):
 def xml(z,part):
  verify(z.getinfo(part).file_size<12_000_000,'Unexpected size')
  return ET.fromstring(z.read(part))
 ns='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
 with zipfile.ZipFile(io.BytesIO(xlsx))as z:
  sheet=xml(z,'xl/workbook.xml').find(ns+'sheets')[6]
  verify(sheet.attrib['name']=='Data for correction of Kp,brain','Worksheet')
  rid=sheet.attrib['{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id']
  rel={v.attrib['Id']:v.attrib['Target']for v in xml(z,'xl/_rels/workbook.xml.rels')}
  verify(rel[rid]=='worksheets/sheet7.xml','Worksheet number')
  strings=[''.join(t.text or '' for t in s.iter(ns+'t'))for s in xml(z,'xl/sharedStrings.xml')]
  raw=xml(z,'xl/worksheets/sheet7.xml')
  table={}
  for row in raw.find(ns+'sheetData'):
   n=int(row.attrib['r']);v={}
   for cell in row:
    address=cell.attrib['r'];col=re.match(r'[A-Z]+',address)[0]
    value=cell.find(ns+'v')
    if value is None:continue
    u=value.text
    if cell.attrib.get('t')=='s':u=strings[int(u)]
    elif cell.attrib.get('t','n')=='n':u=float(u)
    v[col]=u
   table[n]=v
 cols=dict(D='Compound_name_nosalt',H='fup_rat',I='fubrain_rat',L='P-gp NER_rat',O='WT_Kpbrain',Q='WT_Kp,uu,brain',S='P-gp KO_Kpbrain',U='P-gp KO_Kp,uu,brain',W='ChEMBL_ID')
 verify(all(table[2].get(k)==name for k,name in cols.items()),'Column labels')
 values={table[n]['W']:dict(table[n],row=n)for n in range(3,53)}
 verify(len(values)==50 and None not in values,'Source identifiers')
 return values
def matched(row,x,records):
 mid=row['molecule_chembl_id'];pid=row['parent_molecule_chembl_id']
 if mid in x:return x[mid],'identical_id'
 n=row['record_id']
 verify(n in records and records[n]['molecule_chembl_id']==mid,'Unexpected mismatch')
 name=records[n]['compound_name']
 if n==3610753:
  verify(pid in x and x[pid]['D']==name=='Dasatinib','Parent mismatch')
  return x[pid],'parent_only'
 verify(n==3610750 and name=='Bepotastine'and pid not in x,'Unresolved identifier')
 q=[a for a in x.values()if a['D']==name]
 verify(len(q)==1,'Ambiguous compound record')
 return q[0],'name_only'
def check(values,records,acts):
 # These are relationships within the spreadsheet. Neither unbound estimate
 # is independent of total concentration ratio and shares the same correction.
 for total,free,expected in [('O','Q',46),('S','U',47)]:
  ratios=[v[total]*v['I']/v['H']/v[free] for v in values.values()if all(isinstance(v.get(k),float)for k in [total,free,'I','H'])]
  verify(len(ratios)==expected and max(abs(r-1.)for r in ratios)<2.e-6,'Inconsistent internal calculation')
  print(total,free,len(ratios),'max relative error',max(abs(r-1.)for r in ratios))
 out=[]
 for code,col in zip(NUMBERS,['L','H','I','S','Q'],strict=True):
  seen=set();rows=[]
  for a in acts[code]:
   v,typ=matched(a,values,records)
   verify(v['W']not in seen,'Duplicate source entry');seen.add(v['W'])
   obs=float(a['standard_value'])
   z=dict(assay=code,activity=a['activity_id'],record_id=a['record_id'],molecule=a['molecule_chembl_id'],mapping=typ,worksheet_row=v['row'],nearest_column=col,
          absolute_error=abs(obs-v[col]),within_0005=abs(obs-v[col])<=.0005000001)
   if code==ASSAY:
    verify(a['standard_type']=='K(p,uu,brain)','Unexpected type')
    z.update(other_column='U',other_absolute_error=abs(obs-v['U']),WT_matches=abs(obs-v['Q'])<=.0005000001,
        KO_matches=abs(obs-v['U'])<=.0005000001,crosses_025=(v['Q']<.25)!=(v['U']<.25),KO_over_WT=v['U']/v['Q'])
   rows.append(z)
  verify(len(seen)==28 and sum(z['mapping']=='identical_id'for z in rows)==26,'Mapping')
  print(code,'column',col,'within 0.0005',sum(z['within_0005']for z in rows),'max error',max(z['absolute_error']for z in rows))
  if code==ASSAY:
   for item,subset in [('direct',[z for z in rows if z['mapping']=='identical_id']),('with_two_documentary_links',rows)]:
    result=[sum(z[k]for z in subset)for k in ['WT_matches','KO_matches','crosses_025']]
    print(item,len(subset),'WT KO crosses_025',result,'median KO/WT',median(z['KO_over_WT']for z in subset))
    verify(result==[len(subset),0,13],'Result changed')
  out.extend(rows)
 return out
def run(folder,download=False):
 xlsx,desc,a,records=load(folder,download)
 print('Public assay description',desc[ASSAY])
 return check(workbook(xlsx),records,a)
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--fuentes',type=Path,default=ROOT/'originales')
 p.add_argument('--descargar',action='store_true')
 p.add_argument('--tabla',type=Path)
 opt=p.parse_args()
 rows=run(opt.fuentes,opt.descargar)
 if opt.tabla:
  with opt.tabla.open('x',encoding='utf-8',newline='')as f:
   writer=csv.DictWriter(f,fieldnames=sorted({k for r in rows for k in r}),dialect='excel-tab',lineterminator='\n')
   writer.writeheader();writer.writerows(rows)
 print('OK')
