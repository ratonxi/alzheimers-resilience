from lector_pd import opendb,C
from base import *
from xml.etree import ElementTree as etree
import struct
def blob(raw,n):
 if raw is None:return [np.nan]*n
 assert len(raw)==9*n
 vals=[]
 for v,j in struct.iter_unpack('<dB',raw):
  assert j in [0,1],j
  vals.append(v if j else np.nan)
 return vals
def channels(xml):
 t=etree.fromstring(xml)
 a=[]
 for el in t.iter('QuanRatio'):
  pair=[]
  for f in el:
   g=list(f.iter('SampleInfo'))
   assert len(g)==1
   r=int(re.search(r'\[(\d+)\]',g[0].attrib['SampleName'])[1])
   s=[q.attrib['Value'] for q in f.iter('StudyVariable')]
   pair.append((r,s[0],s[1]))
  a.append(pair)
 return a
def reader(which='Human'):
 with opendb(which=which,tag='proteinas') as db:
  xml=db.execute("select AnalysisDefinitionXML from AnalysisDefinition limit 1").fetchone()[0]
  pairs=channels(xml)
  if which=='Human':
   assert [(a[0],b[0]) for a,b in pairs]==[(128,129),(130,131),(128,130),(129,131)]
   sd=tab('PXD005824_PXD005824_community_annotated.sdrf',F)
   check=sd.groupby(['comment[label]','characteristics[disease]','factor value[region type]']).size()
   for pair in pairs:
    for r,sub,site in pair:
     assert check[f'TMT{r}',"Alzheimer's disease" if sub=='AD' else 'normal','senile plaque region' if site=='Plaque' else 'non-plaque region']==20
  print(which,pairs,flush=True)
  master=list(db.execute("select Value from EnumDataTypeValues where DisplayName='Master Protein'"))
  assert master==[(0,)]
  sql="""SELECT Accession, Description,PeptideGroupCount, UniquePeptidesCount,GroupUniquePeptidesCount,
    AbundancesNormalized,AbundanceRatios,Abundances,AbundancesGrouped,ProteinGroupCount
    FROM TargetProteins WHERE IsMasterProtein=0 AND ExcludedBy=-1 AND AbundancesNormalized IS NOT NULL"""
  if which=='Mouse':
   sql=sql.replace('AbundancesGrouped','NULL')
   assert [(a[0],b[0]) for a,b in pairs]==[(127,129),(128,130),(127,128),(129,130),(129,131),(130,131)]
  data=[]
  for ac,de,pe,un,gu,qu,rr,bq,gp,num in db.execute(sql):
   g=re.search(r'(?:^| )GN=([^ ]+)',de)
   rec=dict(ac=ac,gen=g[1] if g else None,pep=pe,unicos=un,ungrupo=gu,grupos=num)
   for prefix,bin0,n in [('r',rr,len(pairs)),('s',qu,6),('br',bq,6),('agr',gp,5)]:
    if which!='Human' and prefix=='agr':continue
    for i,val in enumerate(blob(bin0,n)):rec[prefix+str(i)]=val
   data.append(rec)
  v=pd.DataFrame(data)
  if which=='Human':
   assert len(v)==7352 and v.ac.nunique()==len(v)
   for k in range(4):assert np.allclose(v[f's{k+2}'],v[f'agr{k+1}'],equal_nan=True)
   for a,b in [('APP','P05067'),('APOE','P02649')]:
    p=v[v.ac.eq(b)].iloc[0]
    assert p.gen==a and p.r0>1 and p.r1>1
  checks=[]
  for i,(l,r) in enumerate(pairs):
   p=v[f'r{i}'];q=v[f's{l[0]-126}']/v[f's{r[0]-126}']
   ok=(p>0)&(q>0)&np.isfinite(q)
   e=abs(p[ok]/q[ok]-1)
   checks.append(dict(origen=which,izq=l[0],der=r[0],n=ok.sum(),acuerdos=(e<1.e-7).sum(),mayor=e.max(),mediana=e.median(),p99=e.quantile(.99)))
  print(len(v),v.gen.nunique(),v.gen.duplicated().sum(),v.dropna(subset=['s2','s3','s4','s5']).shape)
  print(report(pd.DataFrame(checks),None,6))
  save(checks,'xiong_validar_'+which)
  v.to_parquet(C/('xiong_'+which+'_cuant.parquet'),index=False)
  (C/('xiong_'+which+'_analisis.xml')).write_text(xml,encoding='utf-8')
  return v
if __name__=='__main__':reader(*(sys.argv[1:] or ['Human']))
