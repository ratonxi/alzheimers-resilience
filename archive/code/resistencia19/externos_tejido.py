"""Comparación predefinida de ARN en tres colecciones humanas. Sin cruces de identidad entre bancos."""
from pathlib import Path
import gzip,zipfile,csv,hashlib,os,sys
D=Path(__file__).resolve().parent
R=D/'res';B=Path(os.environ.get('DATOS16',D.parent/'datos16'))
T=B/'replica'
sys.path.insert(0,str(Path(os.environ.get('ESTUDIO_CACHE','data/resistencia_20261219'))/'vendor'))
import pandas as pd,numpy as np
from scipy import stats
def read(p):return pd.read_csv(p,sep='\t',low_memory=False)
def save(t,name):pd.DataFrame(t).to_csv(R/('tejido_'+name+'.tsv'),sep='\t',index=False,float_format='%.10g')
core=['SST','LAMP5','VGF','NPTX2','NRN1','GAD1','GAD2']
panel=read(R/'subsst_panel.tsv');allg=core+panel.gene.to_list()
assert len(set(allg))==167 and len(set(panel.Ensembl))==160
manifest=read(T/'manifest.tsv').set_index('nombre')
fuentes=[]
def digest(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(2**20),b''):h.update(b)
 return h.hexdigest()
def file(name):
 a=manifest.loc[name]
 p=T/a.ruta
 assert p.stat().st_size==a.bytes and digest(p)==a.SHA256.lower()
 fuentes.append(dict(archivo=name,bytes=p.stat().st_size,sha256=a.SHA256.lower(),url=a.url))
 return p
def meta(n):
 p=T/'tablas'/(n+'_muestras.tsv')
 fuentes.append(dict(archivo=p.name,bytes=p.stat().st_size,sha256=digest(p),url='tabla del proyecto datos16'))
 return read(p)
def london():
 a=meta('GSE118553').set_index('gsm')
 assert len(a)==401 and a.index.is_unique and a.donor.nunique()==112
 assert a.groupby('donor')[['gender','age','grupo']].nunique().max().max()==1
 probes={}
 with gzip.open(file('GPL10558.gz'),'rt',errors='replace') as f:
  for l in f:
   if not l.startswith('ILMN_'):continue
   k,_,g,*rest=l.split('\t',4)
   if g in allg:probes[k]=g
 vals={}
 with gzip.open(file('GSE118553.gz'),'rt',errors='replace') as f:
  for l in f:
   if l.startswith('!series_matrix_table_begin'):break
  cols=next(csv.reader([next(f)],delimiter='\t'))[1:]
  for l in f:
   if l.startswith('!series_matrix_table_end'):break
   k,s=l.split('\t',1);k=k.strip('"')
   if k in probes:
    assert k not in vals
    vals[k]=np.fromstring(s,sep='\t')
 raw=pd.DataFrame(vals,index=cols)
 assert raw.index.is_unique and set(raw.index)==set(a.index)
 assert np.isfinite(raw.values).all() and raw.to_numpy().max()<30
 cnt=pd.Series([probes[k] for k in raw]).value_counts()
 x=raw.rename(columns=probes).T.groupby(level=0).mean().T
 assert set(core)<=set(x.columns)
 a=a.join(x,validate='1:1')
 a['F']=a.gender.eq('FEMALE').astype(float)
 a['g']=a.grupo.eq('AsymAD').astype(float)
 q=a[a.grupo.isin(['AsymAD','AD'])]
 groups=q.groupby(['donor','region'])
 assert (q.n_donante_region==groups.g.transform('size')).all()
 agg=groups[['g','F','age','n_donante_region']+x.columns.to_list()].mean().reset_index().dropna(subset=['age'])
 assert len(agg)==len(groups)
 return agg,cnt
def nederland():
 a=meta('GSE261817').set_index('count_column')
 e=dict(zip(panel.Ensembl,panel.gene))
 tab=read(B/'integrado'/'genes.tsv');k=tab[tab.simbolo.isin(core)];assert len(k)==7
 e.update(dict(zip(k.Ensembl,k.simbolo)))
 assert len(e)==167
 x=pd.read_csv(file('GSE261817_countmatrix.txt.gz'),sep='\t',index_col=0)
 x.index=x.index.str.split('.').str[0]
 assert a.index.is_unique and x.columns.is_unique and len(a)==a.donor.nunique()==35
 assert set(x.columns)==set(a.index) and (x.values>=0).all() and np.isfinite(x.values).all()
 v=x.loc[x.index.isin(e)].rename(index=e)
 cnt=v.index.value_counts()
 v=v.groupby(level=0).sum()
 assert set(core)<=set(v.index)
 a['F']=a.sex.eq('F').astype(float)
 a['loteB']=a.batch.eq('B').astype(float)
 a['g']=a.grupo.eq('Resilient').astype(float)
 a['region']='SFG'
 common=x[x.min(axis=1)>0]
 ratios=np.log(common).sub(np.log(common).mean(axis=1),axis=0)
 factors=np.exp(ratios.median(axis=0))
 def convert(den):
  b=a.join(np.log2((v+.5).div(den,axis=1)).T,validate='1:1')
  return b[b.grupo.isin(['AD','Resilient'])].copy().reset_index(drop=True)
 return convert(x.sum(axis=0)/1e6),cnt,convert(factors)
def allen():
 a=meta('Allen_ACT').set_index('rnaseq_profile_id')
 assert len(a)==377 and a.index.is_unique and a.donor_id.nunique()==107
 assert not a.duplicated(['donor_id','structure_acronym']).any()
 with zipfile.ZipFile(file('gene_expression_matrix_2016-03-03.zip')) as f:
  genes=pd.read_csv(f.open('rows-genes.csv')).set_index('gene_id')
  m=pd.read_csv(f.open('columns-samples.csv')).set_index('rnaseq_profile_id')
  assert m.donor_id.reindex(a.index).equals(a.donor_id)
  v=genes.loc[genes.gene_symbol.isin(allg),'gene_symbol']
  parts=[]
  for chunk in pd.read_csv(f.open('fpkm_table_normalized.csv'),index_col=0,chunksize=2000):
   parts.append(chunk.loc[chunk.index.isin(v.index)])
  x=pd.concat(parts)
 x.columns=x.columns.astype(int)
 assert x.index.is_unique and v.index.is_unique and set(x.columns)==set(a.index)
 assert (x.values>=0).all() and np.isfinite(x.values).all() and set(x.index)==set(v.index)
 cnt=v.value_counts()
 x=x.rename(index=v.to_dict()).groupby(level=0).sum()
 assert set(core)<=set(x.index)
 a=a.join(np.log2(x+.5).T,validate='1:1')
 a['age']=a.age.replace({'90-94':'92','95-99':'97','100+':'100'}).astype(float)
 a['F']=a.sex.eq('F').astype(float)
 a['g']=a.act_demented.eq('No Dementia').astype(float)
 a['TBI']=a.ever_tbi_w_loc.eq('Y').astype(float)
 a['tau']=np.log(a.ihc_at8)
 a['amiloide']=np.log(a.ihc_a_beta)
 a['region']=a.structure_acronym
 return a[a.region.isin(['TCx','HIP','PCx'])].copy().reset_index(drop=True),cnt

def z(x):
 return (x-x.mean())/x.std(ddof=1)
def preparar(q,n):
 a=q.copy().reset_index(drop=True)
 marc=[g for g in allg if g in a and a[g].std()>1.e-10]
 assert set(core)<=set(marc)
 v=z(a[marc])
 a=pd.concat([a.drop(columns=marc),v],axis=1).copy()
 a['GAD']=z(v[['GAD1','GAD2']].mean(axis=1))
 a['SST_menos_LAMP5']=z(v.SST-v.LAMP5)
 a['panel']=z(v[[g for g in marc if g not in core]].mean(axis=1))
 ann=pd.DataFrame([dict(banco=n,region=a.region.iloc[0],gen=g,sensores=n0,varia=int(g in marc),panel=int(g not in core)) for g,n0 in [(g,int(counts[n].get(g,0))) for g in allg]])
 assert ann.query('panel==1').varia.sum()>=100
 return a,ann
def contrast(d,terms,gene,w=False,inf=False):
 a=d.dropna(subset=[gene,'g']+terms)
 X=np.column_stack([np.ones(len(a)),z(a[terms]).values,a.g.values]);y=a[gene].to_numpy(float)
 n,k=X.shape
 weights=a.weight.values if w else np.ones(n)
 weights=weights/weights.mean()
 sw=np.sqrt(weights)
 W=X*sw[:,None];b=y*sw
 assert np.isfinite(np.c_[W,b]).all() and np.linalg.matrix_rank(W)==k
 assert a.g.value_counts().min()>=5
 inv=np.linalg.pinv(W)
 beta=inv@b
 u=b-W@beta
 h=(inv.T*W).sum(axis=1)
 assert h.max()<1-1.e-7
 hc3=inv*(u/(1.-h))[None,:]
 vcov=hc3@hc3.T;se=np.sqrt(vcov[-1,-1]);margin=stats.t.ppf(.975,n-k)*se
 p=stats.t.sf(abs(beta[-1])/se,n-k)*2
 Z=W[:,:-1];x=W[:,-1];pinv=np.linalg.pinv(Z)
 r=lambda v:v-Z@(pinv@v)
 e=r(x);f=r(b)
 partial=e@f/np.sqrt((e@e)*(f@f))
 assert abs(e@f/(e@e)-beta[-1])<1.e-7
 out=dict(n=n,mejor=int(a.g.sum()),peor=int((1-a.g).sum()),n_efectivo=weights.sum()**2/(weights@weights),gl=n-k,r=partial,diferencia=beta[-1],error=se,li=beta[-1]-margin,ls=beta[-1]+margin,p=p,n_cov=len(terms))
 if inf:
  loo=beta[-1]-hc3[-1]
  assert np.allclose(loo,np.array([np.linalg.lstsq(np.delete(W,i,axis=0),np.delete(b,i),rcond=None)[0][-1] for i in range(n)]))
  out.update(dict(min_sin_una=loo.min(),max_sin_una=loo.max(),mismo_signo=int((loo*beta[-1]>0).sum())))
 return out
def holm(p):
 p=np.asarray(p);o=np.argsort(p)
 return np.minimum(1,np.maximum.accumulate(p[o]*np.arange(len(o),0,-1))[np.argsort(o)])
counts={}
def main():
 lo,counts['Londres']=london()
 nl,counts['Paises_Bajos'],nl_alt=nederland()
 act,counts['Allen_ACT']=allen()
 frames={'Londres':(lo,'Temporal_Cortex',['F','age']),'Paises_Bajos':(nl,'SFG',['F','loteB']),'Allen_ACT':(act,'TCx',['F','age','braak','cerad'])}
 out=[];cover=[];sens=[];demog=[]
 for name,(d,primary,base) in frames.items():
  for area,q in d.groupby('region'):
   a,ann=preparar(q,name);cover.append(ann)
   for gg,gq in q.groupby('g'):
    def med(k):return gq[k].median() if k in gq else np.nan
    demog.append(dict(banco=name,region=area,grupo=int(gg),n=len(gq),mujeres=int(gq.F.sum()),edad_mediana=med('age'),braak_mediana=med('braak'),cerad_mediana=med('cerad'),lote_B=gq.loteB.sum() if 'loteB' in gq else np.nan))
   for g in core[:5]+['SST_menos_LAMP5','panel','GAD']:
    for gad in ([0] if g=='GAD' else [0,1]):
     key=dict(banco=name,region=area,marcador=g,ajuste_GAD=gad)
     mainrow=area==primary and g=='SST' and gad==1
     terms=base+['GAD']*gad
     res=contrast(a,terms,g,inf=mainrow)
     out.append(dict(**key,principal=int(mainrow),**res))
     if not mainrow:continue
     def add(modo,b,ss=terms,weighted=False):
      sens.append(dict(**key,modo=modo,**contrast(b,ss,g,w=weighted)))
     add('referencia',a)
     ranks=a.copy()
     ranks['SST']=z(a.SST.rank());ranks['GAD']=z(z(a[['GAD1','GAD2']].rank()).mean(axis=1))
     add('rangos',ranks)
     if name=='Londres':
      add('sin_repetidas',a[a.n_donante_region==1])
     if name=='Paises_Bajos':
      add('mediana_de_razones',preparar(nl_alt,name)[0])
     if name=='Allen_ACT':
      add('ponderado',a,weighted=True)
      add('lesiones_locales',a,terms+['tau','amiloide'])
      add('RIN',a,terms+['rin'])
      add('traumatismo',a,terms+['TBI'])
      add('ajuste_amplio',a,terms+['tau','amiloide','rin','TBI'])
      high=a[(a.braak>=4)&(a.cerad>=2)]
      if high.g.value_counts().min()>=5:add('lesion_alta',high)
 t=pd.DataFrame(out);idx=t.principal.eq(1)
 assert len(t)==120 and idx.sum()==3
 t['q_120']=stats.false_discovery_control(t.p.values)
 t.loc[idx,'p_holm_3']=holm(t.loc[idx,'p'].values)
 save(t,'externo');save(sens,'externo_control');save(pd.concat(cover),'externo_genes')
 save(demog,'externo_grupos');save(fuentes,'externo_fuentes')
 print(t[idx][['banco','n','mejor','peor','r','diferencia','li','ls','p','p_holm_3','q_120','min_sin_una','max_sin_una']].round(5).to_string(index=False),flush=True)
 print('Controles',len(sens),'contrastes',len(t),'con q < 0,05',int((t.q_120<.05).sum()),flush=True)
if __name__=='__main__':main()
