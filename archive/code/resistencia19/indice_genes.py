from estadistica import *
from programas import *
import json,base64,gzip,math
from collections import defaultdict
def js(x):
 return json.dumps(x,separators=(',',':'),ensure_ascii=False,allow_nan=False).replace('<',r'\u003c')
def num(v):
 try:
  if not np.isfinite(v):return None
 except: return None
 if int(v)==v:return int(v)
 return float('%.5g'%v)
def pack():
 data=pd.read_parquet(DATA/'barrido_unido.parquet')
 assert len(data)==412237 and data.ensembl.nunique()==28580
 g=read(R/'especificidad.tsv')
 c=['media','efecto_tau','p_tau','q_tau','orden_tau','efecto_calidad','p_calidad','q_calidad','orden_calidad','efecto_copatologia','p_copatologia','q_copatologia','orden_copatologia']
 aux={key:[num(v) for v in x] for key,*x in g[['Ensembl']+c].itertuples(index=False,name=None)}
 # Se incluyen los analitos publicados para cada símbolo. Conservar los tres contrastes todos juntos.
 pep=read(R/'peptidos.tsv')
 mat=pep.pivot(index=['gen','FullPeptideID','id_analito'],columns='tipo',values=['estimate','p','q_contraste']).sort_index()
 outpep=defaultdict(list)
 cc=[(metric,t) for t in ['Resilient_Dementia','cogn_global_lv','gpath'] for metric in ['estimate','p','q_contraste']]
 for (sym,name,h),row in mat[cc].iterrows():
  outpep[str(sym)].append([str(name),*[num(x) for x in row]])
 gg=read(I/'genes.tsv');assert gg.simbolo.is_unique and gg.Ensembl.is_unique
 labeled=gg[gg.Ensembl.isin(set(data.ensembl)|set(g.Ensembl))].sort_values('simbolo',key=lambda s:s.str.upper())
 match=read(R/'chicago_fuentes.tsv')
 meta=['p_bonf_gen','p_bonf_genoma','n_variantes','gwas_min','d6','q6','d37','q37','p6','p37']
 byid={key:[num(v) for v in cols] for key,*cols in data.drop_duplicates('ensembl')[['ensembl']+meta].itertuples(index=False,name=None)}
 kmap={k:i for i,k in enumerate(CLASSES)}
 comp=defaultdict(list)
 short=['n','r1','r2','p','q']
 ch=['ch_n','ch_pos','ch_med','ch_min_p','ch_min_q','p_tres','q_tres']
 for key,t,n,r1,r2,p,q,*extra in data[['ensembl','tipo']+short+ch].itertuples(index=False,name=None):
  one=[kmap[t],int(n),round(r1,4),round(r2,4),num(p),round(q,6)]
  if math.isfinite(extra[0]):one.extend([num(v) for v in extra])
  comp[key].append(one)
 groups=[];idx=[];buf=[];chunk=192
 m=0
 for row in labeled.itertuples():
  name=row.simbolo;key=row.Ensembl
  idx.append([name,key])
  buf.append([byid.get(key,[]),aux.get(key,[]),comp.get(key,[]),outpep.get(name,[])])
  m+=len(comp.get(key,[]))
  if len(buf)==chunk:
   groups.append(base64.b64encode(gzip.compress(js(buf).encode('utf8'),compresslevel=5,mtime=0)).decode('ascii'));buf=[]
 if buf:groups.append(base64.b64encode(gzip.compress(js(buf).encode('utf8'),compresslevel=5,mtime=0)).decode('ascii'))
 assert m==412237
 ix={a[0]:i for i,a in enumerate(idx)}
 for sym in ['SST','PVALB','GRIA1','GRIA2','NAMPT','SARM1','NRN1','WWC1','NMNAT2','NPTX2','MED24','LINC02444']:
  assert sym in ix
  i=ix[sym];z=json.loads(gzip.decompress(base64.b64decode(groups[i//chunk])))[i%chunk]
  assert len(z[2])==int((data.gen==sym).sum())
 obj={'index':idx,'n':chunk,'classes':CLASSES,'blocks':groups}
 dst=DATA/'indice_genes.json';dst.write_text(js(obj),encoding='utf8')
 print('indice',len(idx),'solo especificidad',len(idx)-len(byid),'bloques',len(groups),'bytes',dst.stat().st_size)
if __name__=='__main__':pack()
