"""Asociación en las alturas públicas previas a la normalización.
El análisis de los seis MSF es condicional. Tres adquisiciones no concuerdan con los nombres del plan.
"""
import itertools
from vf_msf_acuerdo import *
from vf_localizar import position,connected,reference
TRACK='VGF CCK APP SST CHGA CHGB SCG2 SCG3 TAC1'.split()
def means(x,f,q):
 y=x.loc[:,q].T.groupby(f.loc[q,'gen']).mean().T
 assert not x.loc[:,q].isna().any().any()
 return y
def adjust(m,y,s):
 assert y.index.equals(m.index)and np.isfinite(y).all().all()
 a=[]
 for term,b,v,df in model(m,y):
  se=np.linalg.norm(v['HC3'],axis=0)
  t=se>1.e-12
  p=2*stats.t.sf(abs(b[t]/se[t]),df)
  di=stats.t.ppf(.975,df)*se[t]
  a.append(pd.DataFrame(dict(escala=s,n=len(m),contraste=y.columns[t],term=term,gl=df,b=b[t],ee=se[t],li=b[t]-di,ls=b[t]+di,p=p,holm=holm(p))))
 return pd.concat(a,ignore_index=True)
def zones(m,T,f,obs,mode,ref):
 mask=obs&f.gen.isin(['VGF','CCK'])
 a=connected(position(f[mask],ref))
 A=T[a.index];D=A.T.groupby(a.gen).mean().T
 C=A.T.groupby(a.zona).mean().T
 names=a.groupby('zona').gen.first()
 E=C.T.groupby(names).mean().T
 Z={'simple':D.VGF-D.CCK,'zonas':E.VGF-E.CCK}
 for k,l in itertools.product(C.columns[names=='VGF'],C.columns[names=='CCK']):Z['cruza_'+k+'_'+l]=C[k]-C[l]
 for k,l in itertools.product(a.index[a.gen=='VGF'],a.index[a.gen=='CCK']):Z['par_'+a.etiqueta.loc[k]+'_'+a.etiqueta.loc[l]]=A[k]-A[l]
 for k in a.index:
  w=a.index[a.index!=k];t=A[w].T.groupby(a.gen[w]).mean().T
  Z['sin_'+a.etiqueta.loc[k]]=t.VGF-t.CCK
 for k in C.columns:
  w=C.columns[C.columns!=k];t=C[w].T.groupby(names[w]).mean().T
  Z['sin_zona_'+k]=t.VGF-t.CCK
 for ga in ['VGF','CCK']:
  for k in a.index[a.gen==ga]:
   Z['aporte_'+ga+'_'+a.etiqueta.loc[k]]=A[k]-D['CCK'if ga=='VGF'else'VGF']
 return adjust(m,pd.DataFrame(Z),mode),a[['gen','etiqueta','desde','hasta','zona']].assign(escala=mode)
def compare(m,x,f,v,src,out):
 ref=reference(src[0])
 keep=f.unica&f.n.eq(102)
 assert (f.gen[keep].eq('CCK')).sum()==(f.gen[keep].eq('VGF')).sum()==14
 ts=m.canal0.str.split('_').str[0].str[3:].astype(int)
 panels=[];coverage=[];persist=[];pr=[];summ=[];frag=[];ls=[]
 scans0={}
 for name,z in [('tres',ts.le(3)),('otros_tres',ts.ge(4)),('condicional',ts.ge(1))]:
  M=m[z]
  assert M.lote.nunique()in [3,6]
  base_mask=v['base'].loc[z].notna().all()
  for key,o in v.items():
   t=o.loc[z]
   q=t.notna().all()
   if key=='detectado':
    # Todos los lotes tienen al menos un PSM. No rellenar las ausencias de altura en la medida logarítmica.
    assert not t.loc[:,q].isna().any().any()
   j=keep&q
   rec=dict(fuente=name,metodo=key,n=len(M),formas=j.sum(),familias=f.gen[j].nunique(),mono=(q&f.unica).sum(),mono_genes=f.gen[q&f.unica].nunique(),total=q.sum())
   for g in TRACK:rec[g]=(j&f.gen.eq(g)).sum()
   coverage.append(rec)
   if not (rec['VGF']>0 and rec['CCK']>0):continue
   sel=t.loc[:,j]
   shift=sel.median(axis=1)
   level=means(t,f,j)
   diff=level.subtract(shift,axis=0)
   idx=panel(diff);idx['VGF_crudo']=level.VGF;idx['CCK_crudo']=level.CCK
   idx['comun']=shift
   for g in ['VGF','CCK']:
    for a in ('SCG2','SCG3','CHGA','APP'):
     if a in level:idx[g+'_'+a]=level[g]-level[a]
   assert np.allclose(level.VGF-level.CCK,idx.VGF_CCK)
   if key=='base':
    proc=means(x.loc[z],f,j)
    p=panel(proc.subtract(x.loc[z,j].median(axis=1),axis=0))
    panels.append(adjust(M,p,name+'_hoja_mismas_formas'))
    obs=panel(means(x.loc[z],f,keep))
    panels.append(adjust(M,obs,name+'_hoja_102'))
    for tag in ['VGF_CCK','VGF_SCG','CCK_SCG','VGF','CCK','SST','APP']:
     if tag in idx:
      W=tc(M);Q=np.eye(len(W))-W@np.linalg.pinv(W)
      a=idx[tag].to_numpy();b=p[tag].to_numpy()
      summ.append(dict(fuente=name,indice=tag,n=len(M),r=np.corrcoef(a,b)[0,1],r_ajustado=np.corrcoef(Q@a,Q@b)[0,1],desv=np.std(a-b)))
    raw=t.loc[:,base_mask]
    rr,info=zones(M,t,f,j,name,ref)
    frag.append(rr);ls.append(info)
    zz=raw.to_numpy()
    pr.append(dict(fuente=name,n=len(M),formas=len(raw.columns),rango=np.linalg.matrix_rank(zz),pob=len(idx),nulo=len(M)-np.linalg.matrix_rank(zz),s_min=np.linalg.svd(zz,compute_uv=False).min()))
    if name=='condicional':
     scans0['completa']=level
     scans0['todas']=means(t,f,q&f.unica)
    else:
     persist.append(scans(M,level,name))
   fixed=base_mask&keep&q
   if key!='base' and ((fixed&f.gen.eq('CCK')).any()and(fixed&f.gen.eq('VGF')).any()):
    y=means(t,f,fixed)
    b=means(v['base'].loc[z],f,fixed)
    idx['ratio_comunes']=y.VGF-y.CCK
    idx['mismas_en_base']=b.VGF-b.CCK
   panels.append(adjust(M,idx,name+'_'+key))
  # Comparación con el mínimo de formas observadas de los seis lotes, sin rellenar ausencias.
  six=keep&v['base'].notna().all()
  zz=panel(means(v['base'].loc[z],f,six))
  panels.append(adjust(M,zz,name+'_fijas'))
  d=v['base'].loc[z,keep]
  for a in ['VGF','CCK']:
   d0=d.loc[:,f.loc[keep,'gen'].eq(a)].notna().mean(axis=1)
   if d0.std()>0:panels.append(adjust(M,d0.to_frame('observacion_'+a),name+'_cobertura'))
 for key,source in [('panel',pd.concat(panels)),('cobertura',pd.DataFrame(coverage)),('concordancia',pd.DataFrame(summ)),('rango',pd.DataFrame(pr)),('bloques',pd.concat(frag)),('zonas',pd.concat(ls)),('barrido_tres',pd.concat(persist))]:save0(source,out,'msf_'+key)
 h=pd.concat(panels)
 print(h.loc[h.escala.isin([r+'_'+k for r in ['tres','otros_tres','condicional']for k in ['base','hoja_mismas_formas']])&h.contraste.eq('VGF_CCK')&h.term.eq('media')].round(5).to_string(index=False),flush=True)
 return scans0
def run(src,root,out,B=19999):
 result,ok,check0=check(src,root,out)
 assert check0
 m,x,f,v,n,r,t,rep=result
 scans0=compare(m,x,f,v,src,out)
 return tablemain(m,scans0,out,'msf_diseno',B=B)
if __name__=='__main__':
 from origenes import C,F,A,R
 run([F,A/'literatura'],C/'msf_21323',R)
