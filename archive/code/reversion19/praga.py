from base import *
from python_calamine import CalamineWorkbook
from zipfile import ZipFile
from scipy.special import comb
from scipy.stats import rankdata
from itertools import combinations
from functools import lru_cache
REFC={'PRE':['SYN1','SYN2','SYT1','STXBP1'],'VES':['SYP','VAMP2','SV2A','SNAP25'],'POST':['DLG4','DLG2','HOMER1','DLGAP1'],
'AMPA':['GRIA1','GRIA2','GRIA3'],'CONTACT':['NRXN1','NLGN1','NRXN2'],'NPTX':['NPTX1','NPTX2','NPTXR'],'TIS':['NCAM1','SYP','SV2A','DLG4']}
def base_book():
 p=next(F.glob('PMIC*.xlsx'));w=CalamineWorkbook.from_path(str(p))
 t=w.get_sheet_by_index(1).to_python()
 group={}
 for tag,k in t:
  if str(tag).startswith('Multiplex'):
   batch=tag.split(' ')[-1]
   continue
  if not str(tag) or not re.match(r'^(Ctrl|AD\+M|AD)\s\d+$',str(k)):continue
  group[k]=(batch,str(tag).replace('.0',''))
 assert len(group)==34,len(group)
 z=ZipFile(next(F.glob('PXD052*.ZIP')))
 orig={}
 for q in z.namelist():
  for a in z.read(q).decode('UTF8').splitlines():
   j,l=a.strip().split()
   orig[q[:2],j]=l
 m=w.get_sheet_by_index(2).to_python()
 v=pd.DataFrame(m[1:],columns=m[0]).set_index('Index')
 assert set(v.columns[3:])==set(group)
 t=v.iloc[:,3:].apply(pd.to_numeric,errors='coerce')
 d=pd.DataFrame(group,index=['plex','canal']).T.reindex(t.columns)
 d['label']=d.index.str.split(' ').str[0]
 d['raw']=[orig[row.plex,row.canal] for row in d.itertuples()]
 d['class']=d.raw.str.rsplit('-',n=1).str[-1].map({'AD':'AD','ADM':'AD+M','C':'Ctrl'})
 assert (d['class']==d.label).all() and d.raw.is_unique
 return d,v,t
def table(tag):
 p=next(C.glob('pride_052958*ratio_'+tag+'.tsv'))
 assert digest(p)==p.with_name(p.name+'.miembro.tsv').read_text(encoding='UTF8').splitlines()[1].split('\t')[2]
 return pd.read_csv(p,sep='\t',low_memory=False)
def check():
 d,v,t=base_book()
 rows=[]
 for q in ['GN','MD','None']:
  g=table('protein_'+q).set_index('Index')
  a=g.loc[t.index,d.raw].values;b=t.values
  e=abs(a-b)
  loge=abs(np.log2(a/b))
  rows.append(dict(metodo=q,n=len(t),puntos=np.isfinite(b).sum(),sin_dato_discorda=(np.isnan(a)!=np.isnan(b)).sum(),
   error=np.nanmedian(e),p99=np.nanpercentile(e,99),error_log=np.nanmedian(loge),maximo=np.nanmax(e),
   exacto=np.nansum(e<1.e-6),r=np.corrcoef(a[np.isfinite(a+b)],b[np.isfinite(a+b)])[0,1]))
 print(report(pd.DataFrame(rows),None,8))
 save(rows,'praga_metodos')
if __name__=='__main__':check()
