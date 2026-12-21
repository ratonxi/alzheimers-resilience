from pares_arn import *
from arn_global import holm
from scipy import stats
SERIES={'GSE12685_series_matrix.txt.gz':'b64616dc287f0896a69b0bd1a7a26ae0156b56fc72a78eab144fe603d2b67d3e'}
SINGLE=['VGF','NRN1','EEF1A2','ATP8A1','NDUFS8','DBT','PAFAH1B3']
FIVE=['BCKDHB','BDH1','DBT','MRPL47','FASN']
ELEVEN=['MIGA1','NOCT','AFG1L','ATP5MK','FDX2','DMAC2L','MAIP1','TIMM29','MRPL58','MMUT','ATP5PF']
OTHER=['NAMPT','NMNAT2','SARM1','WWC1','TMEM30A','GRHPR','PLD3','MAP2','SYP','SNAP25','RBFOX3','VGF','SCG2','GRIA1','GRIA2','ARC','DLG4','NRN1','NPTX2','NPTXR','SYN1','SYN2','SYT1','STXBP1','SST']
def tsv(folder,s):
 return pd.read_csv(folder/(s+'.tsv'),sep='\t',low_memory=False)
def initial(folder,src,variant='estandar'):
 g=tsv(folder,'arn_sondas')
 p=checked(src,list(SERIES)[0],SERIES)
 with gzip.open(p,'rt') as f:
  lines=f.readlines()
 tit=[v[1:] for v in csv.reader(lines,delimiter='\t') if v and v[0]=='!Sample_title'][0]
 names=[v[1:] for v in csv.reader(lines,delimiter='\t') if v and v[0]=='!Sample_geo_accession'][0]
 y=np.array([v.startswith('Incipient AD') for v in tit]);assert y.sum()==6 and sum(v.startswith('Control') for v in tit)==8
 t=pd.read_csv(io.StringIO(''.join(v for v in lines if not v.startswith('!'))),sep='\t',index_col=0)
 assert t.columns.tolist()==names and t.index.is_unique and set(t.index)==set(g.sonda) and not t.isna().any().any()
 if variant=='cuantiles':
  x=t.to_numpy()
  h=np.sort(x,axis=0).mean(axis=1)
  t=pd.DataFrame(np.interp(stats.rankdata(x,axis=0)-1,np.arange(len(h)),h),index=t.index,columns=t.columns)
 elif variant=='rangos':t=t.rank(axis=1)
 elif variant=='centrada':t=t-t.median()
 elif variant=='solo_at':g=g.loc[~g.sonda.str.contains(r'_(?:x|a|s)_at$',regex=True)].copy()
 elif variant=='ambiguas':
  # Secondary analysis with the two probes annotated jointly with two miRNAs.
  amb=g.sonda.isin(['203189_s_at','203190_at'])
  assert amb.sum()==2 and g.loc[amb,'simbolo_GPL'].str.contains('NDUFS8').all()
  g.loc[amb,'gen']='NDUFS8'
 elif variant!='estandar':raise ValueError()
 use=g.set_index('sonda').gen.dropna()
 z=t.loc[use.index].groupby(use).median()
 assert z.index.is_unique
 return z,y
def mouse29(ori,raw=None):
 if raw is None:
  a,n,t,w,c,f,h=extract(ori,29);n=n.values;t=t.values
 else:a,n,t,w,c,f,h=raw
 ok=((n>=10).sum(1)>=9)&((n[:,::2]>=10).sum(1)>=3)&((n[:,1::2]>=10).sum(1)>=3)
 ids=a.gen.str.upper()
 ok=ok&~ids.duplicated(keep=False)&ids.str.fullmatch('[A-Z0-9._-]+',na=False)
 d=t[ok]
 def df(z):return pd.DataFrame(z,index=ids[ok].values)
 return {k:df(x) for k,x in {'dentro':ratio(lc(d,.5)),'hom':lc(d[:,::2],.5),'sin':lc(d[:,1::2],.5),'rangos':stats.rankdata(ratio(lc(d,.5)),axis=1),
  'mediana':ratio(median_norm(d,np.ones(len(d),dtype=bool))),'decima':ratio(lc(d,.1)),'uno':ratio(lc(d,1.))}.items()},c,f
def humanlists(folder):
 q=tsv(folder,'arn_filas')
 a=tsv(folder,'arn_sondas')
 mp=a.loc[a.ens.notna()&a.entra].drop_duplicates('ens').set_index('ens').gen
 ans={}
 for k in [6,11]:
  d=q[q.tabla.eq(k)].copy()
  d['key']=d.ensembl.str.split('.').str[0]
  assert not d.key.duplicated().any()
  d['nombre']=d.key.map(mp).fillna(d.gen)
  d=d.loc[d.nombre.notna()&~d.nombre.duplicated(keep=False)]
  ans['S'+str(k)]=d.set_index('nombre')
 j=ans['S6'].index.intersection(ans['S11'].index)
 u=ans['S6'].loc[j].copy();v=ans['S11'].loc[j].copy()
 ok=(u.delta*v.delta>0)&u.key.eq(v.key)
 u=u.loc[ok];v=v.loc[ok]
 for nm in ['hom','sin','delta']:u[nm]=(u[nm]+v[nm])/2
 ans['ambas']=u
 return ans
def included(t,folder):
 m=tsv(folder,'arn_mito').set_index('gen')
 ix=m.panel.dropna()
 assert len(ix)==63 and sum(ix=='V')==10
 comp=set(ix.index[ix!='V']);atp=set(ix.index[ix=='V'])
 b=set(m.index)-set(ELEVEN)
 raw={'I_IV_V':(comp,atp),'cinco':(set(FIVE[:-1]),set(FIVE[-1:])),'once':(set(ELEVEN),b)}
 for g in SINGLE:raw[g]=({g},set())
 for g in sorted(set(OTHER+ELEVEN+FIVE)):raw[g]=({g},set())
 raw['I_IV_fondo']=(comp,set(m.index)-comp-atp)
 raw['V_fondo']=(atp,set(m.index)-comp-atp)
 raw['identidad']=({'RBFOX3','MAP2','NEFH','NEFL'},set())
 raw['presinaptica']=({'SYP','SYN1','SYN2','SNAP25','STXBP1','SYT1'},set())
 raw['postsinaptica']=({'DLG4','CAMK2A','GRIA1','GRIA2','GRIN1','HOMER1'},set())
 raw['VGF_SCG2']=({'VGF'},{'SCG2'})
 raw['DBT_PAFAH1B3']=({'DBT'},{'PAFAH1B3'})
 return raw
def indexvalues(x,raw,sets,use_names=False):
 scores={};checks=[]
 for tag,(aa,bb) in raw.items():
  g=sorted(set(x.index)&aa);h=sorted(set(x.index)&bb)
  assert not set(g)&set(h)
  ok=len(g)>=min(len(aa),3) and len(h)>=min(len(bb),3)
  checks.append(dict(senal=tag,positivos=len(g),negativos=len(h),Npos=len(aa),Nneg=len(bb),entra=bool(ok),
     pos=' '.join(g) if len(aa)<100 else '',neg=' '.join(h) if len(bb)<100 else ''))
  if ok:scores[tag]=x.loc[g].mean(axis=0).values-(x.loc[h].mean(axis=0).values if h else 0)
 for tag,u in sets.items():
  v=u.loc[u.index.intersection(x.index)]
  for label,s in [('delta',v.delta),('hom',v.hom),('sin',v.sin)]:
   pos=s.index[s>0];neg=s.index[s<0]
   key=tag if label=='delta' else tag+'_'+label
   ok=min(len(pos),len(neg))>=3
   checks.append(dict(senal=key,positivos=len(pos),negativos=len(neg),Npos=sum(u[label]>0),Nneg=sum(u[label]<0),entra=ok,
     pos=' '.join(pos) if tag=='ambas' else '',neg=' '.join(neg) if tag=='ambas' else ''))
   if ok:
    scores[key]=(x.loc[pos].mean(axis=0)-x.loc[neg].mean(axis=0)).values
    scores[key+'_continuo']=((x.loc[pos].T.dot(s[pos]/s[pos].sum()))-(x.loc[neg].T.dot(s[neg]/s[neg].sum()))).values
 return pd.DataFrame(scores).T,pd.DataFrame(checks)
def many(x,y,how,tag,stratum=None):
 t=x.values
 c=mask0(t,y);p=perm(t,y,stratum=stratum)
 j=pd.concat([c,p],axis=1)
 j['senal']=x.index.to_numpy()
 j['origen']=tag;j['escala']=how
 j['estable']=(j.b*j.omitir_min>0)&(j.b*j.omitir_max>0)
 j['porcentaje']=np.expm1(j.b*np.log(2))*100 if how!='rangos' else np.nan
 return j
def go(src,folder,raw=None):
 gs=humanlists(folder)
 d,cm,f=mouse29(src,raw)
 rows=[];coverage=[]
 for tag in ['humano','raton']:
  hs=['estandar','cuantiles','rangos','centrada','solo_at','ambiguas'] if tag=='humano' else list(d)+['sexo']
  for nm in hs:
   if tag=='humano':x,g=initial(folder,src,nm)
   else:x,g=d[nm if nm!='sexo' else 'dentro'],cm
   raw0=included(x,folder)
   z,chk=indexvalues(x,raw0,gs)
   row=many(z,g,nm,tag,f if nm=='sexo' else None)
   coverage.append(chk.assign(escala=nm,origen=tag));rows.append(row)
   if nm=='estandar':
    allg=mask0(x.values,g)
    allg['gen']=x.index
    write(allg,folder/'arn_gse_genes.tsv')
 r=pd.concat(rows,ignore_index=True);cov=pd.concat(coverage,ignore_index=True)
 assert not r.duplicated(['origen','escala','senal']).any()
 main=r.escala.eq('estandar')&r.senal.isin(['I_IV_V','cinco','once']+SINGLE)
 both=r.escala.isin(['estandar','dentro'])&r.senal.isin(gs)
 for label,idx,n in [('holm10',main,10),('holm6',both,6)]:
  assert idx.sum()<=n
  r.loc[idx,label]=holm(list(r.loc[idx,'perm'])+[1]*(n-idx.sum()))[:idx.sum()]
 r['q_todas']=stats.false_discovery_control(r.perm)
 write(cov,folder/'arn_firma_cobertura.tsv');write(r,folder/'arn_firma.tsv')
 print(r.loc[main|both,'origen escala senal b se omitir_min omitir_max p perm holm10 holm6'.split()].round(4).to_string(index=False))
if __name__=='__main__':
 arg=argparse.ArgumentParser(description=__doc__);arg.add_argument('directorio',type=Path);arg.add_argument('--out',type=Path,default=Path('resultados'))
 opt=arg.parse_args();go(opt.directorio,opt.out)
