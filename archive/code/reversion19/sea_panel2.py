from sea_nr import *
import itertools
from functools import lru_cache
import sys
TRANSFER={'TRAPPC3/PAFAH1B3':1,'ATAD1/TXNRD1':1,'PLCL2/UBA1':1,'DBT/RPS6KA2':1,'VGF/SCG2':1,'PAFAH1B3':-1}
EXTRAS=['GRM3/CLCN3','PAFAH1B3/PAFAH1B2','DBT/PAFAH1B3','PDHA1','BCKDHB','FLT1','MAPK8IP3','VAC14','PLAA','ICAM1','GFRA2','NF1','SMPD3','NRN1','GRIA1','GRIA2','NPTXR','NPTX2','SST','WWC1','SARM1','NAMPT','NMNAT2','TMEM30A','ATP8A1','PLD3','SLC17A7','GAD1','MAP2','RBFOX3','SLC1A2','SLC1A3','AIF1','GFAP','MYO5A','MYH10','GRM2','SMOC1','CTSA','TPP1','PLXNA1','CDK16','SPOCK3','CAMSAP1','WNK2','TTC5','PPP2R5C','NTN1','MDK','POLR1C','VEGFA']
pairs=[s for s in list(TRANSFER)+EXTRAS if '/' in s]
shortpanel=sorted(set(' '.join(list(TRANSFER)+EXTRAS+NREF).replace('/',' ').split()))
USES=list(NREG.items())+[('MTG',MULTI),('DFC',MULTI)]
DIFF=[('MTG','DFC'),('ITG','STG')]
MIXES=['todos','mismos','comunes','proporcion','fijos']
RATIO=BASE_SEA+['derecho','rel_itg']
def ext(stem,panel=None):
 block=L.loc[L.archivo.eq(stem+'.h5ad')].sort_values('fila_0').reset_index(drop=True).copy()
 with np.load(C/('ext_sea_'+stem+'.npz'),allow_pickle=False) as t:
  assert DESC.loc['pseudobulk/'+stem+'.h5ad'].sha256==t['source'].item()
  assert np.array_equal(block.suma_X,t['tot']) and np.array_equal(block.fila_0,np.arange(len(block)))
  genes=pd.Index(t['labs'])
  if panel is None:m=t['m']
  else:
   genes1=genes.intersection(panel,sort=False)
   m=t['m'][:,genes.get_indexer(genes1)]
   genes=genes1
 assert (P.loc[block.id,'Donor ID'].to_numpy()==block['Donor ID'].to_numpy()).all()
 return block[['id','Brain Region','method','Supertype','n','suma_X','experiment_component_failed','RIN']].copy(),pd.DataFrame(m,columns=genes)
@lru_cache(maxsize=3)
def subset(stem):return ext(stem,shortpanel)
def comb(v,x,limit=50):
 # All combinations used for fixed weights share the same donors and the same included supertypes.
 l=v.groupby('id')[['n','suma_X']].sum().query("n>=@limit")
 v=v[v.id.isin(l.index)]
 x=x.loc[v.index].astype(float)
 if len(l)==0:return {},pd.DataFrame()
 m=x.groupby(v.id).sum()
 z=m.div(l.suma_X,axis=0)*1.e6
 out={'todos':(l,m,z)}
 a=v.groupby(['id','Supertype'])[['n','suma_X']].sum()
 ai=a.n.unstack(fill_value=0)
 rates=ai.ge(5).mean()
 chosen=rates.index[rates>=.8]
 idx=ai.index[ai[chosen].ge(5).all(axis=1)]
 ctl=pd.DataFrame({'supertipo':ai.columns,'tasa':rates.values,'entra':ai.columns.isin(chosen),'n_disponible':len(l),'n_completo':len(idx),'n_seleccionado':len(chosen)})
 if not len(chosen) or not len(idx):
  ctl['peso']=np.nan
  return out,ctl
 out['mismos']=(l.loc[idx],m.loc[idx],z.loc[idx])
 key=pd.MultiIndex.from_product([idx,chosen],names=['id','Supertype'])
 u=x.groupby([v.id,v.Supertype]).sum().loc[key]
 av=a.loc[key]
 l2=av.groupby(level='id').sum()
 m2=u.groupby(level='id').sum()
 out['comunes']=(l2,m2,m2.div(l2.suma_X,axis=0)*1.e6)
 denom=av.n.groupby(level='id').transform('sum')
 fw=av.n/denom
 fixed=fw.groupby(level='Supertype').transform('mean')
 ctl['peso']=ctl.supertipo.map(fw.groupby(level='Supertype').mean())
 assert abs(ctl.peso.sum()-1.)<1.e-10
 for nm,w in [('proporcion',fw),('fijos',fixed)]:
  assert np.allclose(w.groupby(level='id').sum(),1)
  data=u.div(av.suma_X,axis=0).mul(w,axis=0).groupby(level='id').sum()*1.e6
  out[nm]=(l2,m2,data)
 assert l2.n.ge(5).all() and (l2.n<=l.loc[idx].n).all()
 if len(chosen)==1:assert np.allclose(out['fijos'][2],out['comunes'][2])
 return out,ctl
def vars_x(q,m,cpm,place,extra=False):
 d=q[['n','suma_X']].copy()
 d['prof']=np.log(d.suma_X/d.n)
 d['ln']=np.log(d.n)
 z=np.log2(cpm+.5)
 for s in pairs:
  a,b=s.split('/')
  if a in z and b in z:z[s]=z[a]-z[b]
 z['PRE']=z[NREF].mean(axis=1)
 z['R_PRE']=z.NRN1-z.PRE
 if extra:z=pd.concat([z,m.add_prefix('c_')],axis=1)
 u=d.join(z)
 t=clin()
 for s in ['AT8','NeuN','placas','nAT8']:
  u[s]=t[s+'_'+place] if s+'_'+place in t else np.nan
 return u
def generates(stem):
 v,m=subset(stem)
 assert not set(shortpanel)-set(m.columns),set(shortpanel)-set(m.columns)
 ctrl=[];zt={}
 for place,method in USES:
  ok=(v['Brain Region']==place)&(v.method==method)&~v.experiment_component_failed
  out,ct=comb(v[ok],m)
  if ct.empty:continue
  ctrl.append(ct.assign(clase=stem,region=place,metodo=method))
  for how,(q,c,cpm) in out.items():
   r=vars_x(q,c,cpm,place,extra=True)
   r['ntipos']=ct.n_seleccionado.iloc[0]
   zt[(place,method,how)]=r
 for a,b in DIFF:
  for how in MIXES:
   i=zt.get((a,NREG[a],how));j=zt.get((b,NREG[b],how))
   if i is None or j is None:continue
   common=i.index.intersection(j.index)
   cols=['n','suma_X','ntipos']+list(i.filter(regex='^c_'))
   delta=i.loc[common]-j.loc[common]
   delta[cols]=np.minimum(i.loc[common,cols],j.loc[common,cols])
   zt[(a+'-'+b,NREG[a],how)]=delta
 return zt,pd.concat(ctrl,ignore_index=True)
def join0(z):
 d=clin().join(z,how='inner').copy()
 d['rel_itg']=d.inferior-d.cortical
 return d
def principal():
 zt,ct=generates('L23-IT')
 d=join0(zt['MTG',V3,'todos'])
 q=view('L23-IT','MTG')
 for name in ['prof','n','R_PRE','NRN1','PRE','AT8']:
  assert np.allclose(q[name].loc[d.index],d[name],equal_nan=True),name
 out=[]
 d=d[d.con_mri].copy()
 for name,direction in TRANSFER.items():
  fit=tested(d,name,'memoria',ANAT)
  if fit is None:fit={'p':1.,'n':0,'r':np.nan}
  u=d.dropna(subset=[name,'memoria']+ANAT)
  cnt=u[['c_'+s for s in name.split('/')]]
  med=cnt.median().min()
  out.append(dict(senal=name,direccion=direction,mediana_min=med,ceros=(cnt.min(axis=1)==0).sum(),pasa=med>=5,**fit))
 t=pd.DataFrame(out)
 t['holm']=holm(t.p)
 print(report(t,'senal n mediana_min ceros r p holm r_rangos mejora mismo_signo',5))
 save(t,'sea_cociente_principal')
if __name__=='__main__':principal()
