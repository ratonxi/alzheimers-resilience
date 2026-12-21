from hurst_control_tubos import *
from hurst_qc import polish,paired_quality
MAPAS=['fila','tubo']
def llave():
 w=CalamineWorkbook.from_path(str(next(F.glob('PXD040*.xlsx'))))
 t=w.get_sheet_by_index(1).to_python()
 t=pd.DataFrame(t[1:],columns=t[0]).set_index('batch.channel')
 e,m,n=[pd.to_numeric(t[k],errors='coerce') for k in ['HomogenateTube','Original (Expected) Order\n(HomogenateTube)','REAL\nSAMPLE #']]
 assert e.equals(n) and e.dropna().is_unique and m.dropna().is_unique
 assert (e.isna()==m.isna()).all()
 return e,m
def keymap(d,kind):
 assert kind in MAPAS
 e,m=llave();assert d.index.equals(e.index)
 if kind=='fila':return d.copy()
 h=d.copy()
 idx=e.notna()
 for col in ['zona','dx','persona','edad','marca','dosis']:
  if col in d:
   by=pd.Series(d.loc[idx,col].to_numpy(),index=e[idx])
   h.loc[idx,col]=m[idx].map(by).to_numpy()
 h['uso']=h.dx.isin(['AD','AsymAD','Control'])
 h['alta']=h.dx.isin(['AD','AsymAD'])
 h['libre']=h.dx.eq('AsymAD').astype(float)
 h['control']=h.dx.eq('Control').astype(float)
 h['temp']=h.zona.eq('BA37').astype(float)
 assert h.uso.sum()==d.uso.sum() and h[h.uso].groupby('persona').dx.nunique().max()==1
 assert not h[h.uso].duplicated(['persona','zona']).any()
 return h
def heldset(p,meta,G,d,core):
 use=p['BA37'].index.intersection(p['BA6'].index).intersection(core)
 block=['NRN1','APP','APOE','MAPT']+sum(REFC.values(),[])
 use=use[~meta.set_index('uniprot').loc[use,'gen'].isin(block)]
 return use[G.loc[:,use].notna().all(axis=0)]
def contrast(r,order,reg,tag,norm,adj,X,d,covs):
 z=covars(d,covs);e=d.libre.to_numpy(dtype=float)
 b=np.linalg.pinv(np.column_stack([z,e]))[-1]@X.loc[d.index].to_numpy()
 ref=r.loc[X.columns,'delta' if tag=='AsymAD' else 'control'].values
 top=abs(ref)>np.percentile(abs(ref),95)
 corr=np.corrcoef(b,ref)[0,1]
 hit=np.mean(b[top]*ref[top]>0.)
 return dict(orden=order,region=reg,contraste=tag,norma=norm,ajuste=adj,n=len(e),m=len(b),
   n_top=top.sum(),r=corr,rho=spearmanr(b,ref).statistic,acuerdo=np.mean(b*ref>0.),top=hit,junta=int(corr>.5 and hit>.80),
   rmse=np.sqrt(np.mean((b-ref)**2)),pend=(ref@b)/(ref@ref))
def benchmark(base,m,p,Y,V,G,core):
 use=heldset(p,m,G,base,core)
 mats=[('base',V[use]),('gis',G[use])]
 for b in ['sinGIS','todas','estandar']:
  mats.append(('mediana_'+b,polish(Y[use],base,b)))
 rows=[];pu=[]
 for path in MAPAS:
  d=keymap(base,path)
  for tag,X in mats:
   pu.append(dict(orden=path,**paired_quality(X,d,tag)))
   for reg in ['BA37','BA6']:
    for dx in ['AsymAD','Control']:
     a=d[d.zona.eq(reg)&d.dx.isin(['AD',dx])].copy()
     a['libre']=a.dx.eq(dx).astype(float)
     for how,s,keys in [('sin',a,[]),('canal',a,['tag']),('canal_edad',a.dropna(subset=['edad']),['tag','edad']),
                 ('lote',mix(a),['lote']),('lote_canal',mix(a),['lote','tag'])]:
      rows.append(contrast(p[reg],path,reg,dx,tag,how,X,s,keys))
 a=pd.DataFrame(rows)
 col=['region','contraste','norma','ajuste']
 q=a[a.orden.eq('tubo')].merge(a[a.orden.eq('fila')],on=col,suffixes=('','_f'))
 q['pasa']=q.junta.eq(1)&q.r.gt(q.r_f)&q.top.gt(q.top_f)
 grid=q.groupby(['norma','ajuste']).agg(n=('r','size'),r_min=('r','min'),r_max=('r','max'),top_min=('top','min'),pruebas=('pasa','sum')).reset_index()
 return a,grid,pd.DataFrame(pu)
def main():
 d,m,p,Y,V,G,core=design()
 a,g,h=benchmark(d,m,p,Y,V,G,core)
 save(a,'hurst_valida');save(g,'hurst_umbral');save(h,'hurst_similitud')
 s=a.loc[(a.norma.eq('mediana_sinGIS')&a.ajuste.isin(['sin','canal']))|(a.norma.eq('base')&a.ajuste.eq('lote_canal'))]
 print(report(s,'orden region contraste norma ajuste n m r rho acuerdo top',3))
 print(report(g[g.pruebas.eq(4)],None,3))
 print(report(h,None,4))
if __name__=='__main__':main()
