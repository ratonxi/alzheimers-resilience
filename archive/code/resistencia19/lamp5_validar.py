from capas_memoria import *
from tiempo import visits
from rosmap_sst import matrix
from regional_memoria import totals,L
from programas import INH,EXC
def count(d):
 z=d.groupby(['id','sub'],observed=True).size().unstack(fill_value=0)
 z['I']=z.reindex(columns=INH,fill_value=0).sum(axis=1)
 return z
def features(g):
 t=pd.DataFrame(index=g.index)
 t['razon']=np.log((g.Sst+.5)/(g.Lamp5+.5))
 t['Sst']=np.log((g.Sst+.5)/(g.I+1))
 t['Lamp5']=np.log((g.Lamp5+.5)/(g.I+1))
 t['s_otr']=np.log((g.Sst+.5)/(g.I-g.Sst-g.Lamp5+.5))
 t['l_otr']=np.log((g.Lamp5+.5)/(g.I-g.Sst-g.Lamp5+.5))
 t['suma']=np.log((g.Sst+g.Lamp5+1)/(g.I+1.5))
 assert np.allclose(t.razon,t.s_otr-t.l_otr)
 return t
def repeated_lib(a,f,source):
 g=a[(~a.multi)&a.ok&a.id.isin(ids)&a['sub'].isin(INH+EXC)].groupby(['id','lib','sub'],observed=True).size().unstack(fill_value=0)
 g['den']=g.sum(axis=1);g=g[g.den>=100].reset_index()
 g=g[g.groupby('id').lib.transform('size')>=2]
 both=list(sorted(g.id.unique()))
 M=4999;rng=np.random.default_rng(4118)
 F=f.loc[both]
 V=matrix(F,base);H=np.eye(len(F))-V@np.linalg.pinv(V)
 mats=[]
 for j in both:
  d=g[g.id.eq(j)]
  z=np.log((d.Sst+.5)/(d.Lamp5+.5)).to_numpy()
  ix=rng.random((M,len(z))).argsort(axis=1)[:,:2]
  mats.append(z[ix])
 data=np.stack(mats)
 def compare(A,B):
  W=H@A;Z=H@B
  return (W*Z).sum(axis=0)/np.sqrt((W*W).sum(axis=0)*(Z*Z).sum(axis=0))
 test=compare(data[:,:,0],data[:,:,1])
 rows=[[source,'pares',len(both),M,*np.quantile(test,[.025,.5,.975])]]
 for y in ['memoria','casi']:
  x=compare(data[:,:,0],F[y].to_numpy()[:,None])
  rows.append([source,y,len(both),M,*np.quantile(x,[.025,.5,.975])])
 return rows
def model():
 data=visits().loc[ids].copy()
 g=sources()
 c,_,_,_,raw,_,_,_=tissue()
 data['capas']=anchored(g['ARN'].loc[ids],c,layers[1:],raw.index,True)
 data['r_atac']=features(g['ATAC']).razon
 data['r_arn']=features(g['ARN']).razon
 extra=['rin','ph','pmi','late','lewy','microinfartos','l_tau','l_ab']
 allrows=[]
 def evaluate(gr,method,vars_):
  q=data.join(features(gr),how='inner')
  for tag,k,adj in vars_:
   for y in ['memoria','casi','lineal','menos_ultima']:
    u=q.dropna(subset=[y,k]+base+adj)
    if len(u)<12:continue
    arr=single(u,u[k],base+adj,y)
    allrows.append(dict(fuente=method,senal=k,ajuste=tag,variable=y,**arr))
 decomp=[('base','razon',[]),('base','Sst',[]),('base','Lamp5',[]),('base','suma',[]),('Sst','razon',['Sst']),('Lamp5','razon',['Lamp5']),('otra','l_otr',['s_otr']),('otra','s_otr',['l_otr']),('suma','razon',['suma'])]
 lib=[]
 for label,path in [('ARN','rna_final'),('ATAC','atac_orden')]:
  a=pd.read_parquet(DATA/(path+'.parquet'))
  lib.extend(repeated_lib(a,data,label))
  qc=[('calidad','razon',extra[:3]),('lesiones','razon',extra[3:6]),('amplio','razon',extra),('capas','razon',['capas']),('amplio_capas','razon',extra+['capas']),('metodo','razon',['r_atac' if label=='ARN' else 'r_arn'])]
  evaluate(g[label],label,decomp+qc)
  if label=='ARN':
   pred=pd.read_parquet(DATA/'pred_rna.parquet')
   for view in ['full','low1000','low4000','sin15']:
    chosen=(~a.multi)&pred['acepta_'+view]&pred['clase_'+view].between(0,17)
    ty=pred.loc[chosen,'clase_'+view].to_numpy()
    z=a.loc[chosen,['id']].assign(sub=np.asarray(INH+EXC)[ty])
    evaluate(count(z),'red_'+view,[decomp[0],decomp[4],qc[2]])
 save(pd.DataFrame(lib,columns='fuente variable n repeticiones li mediana ls'.split()),'lamp5_lotes')
 dfc=totals(L[(L['Brain Region']=='DFC')&L.method.eq('10Xv3.1')])
 evaluate(dfc,'DFC',decomp)
 pair=pd.read_parquet(DATA/'pares_orden.parquet')
 rows=[]
 for kind in ['Sst','Lamp5']:
  v=pair[pair.aok&pair.asub.eq(kind)]
  w=v[v.rok]
  rows.append([kind,len(v),len(w),len(w)/len(v),int(w['rsub'].eq('Sst').sum()),int(w['rsub'].eq('Lamp5').sum()),int((~w['rsub'].isin(['Sst','Lamp5'])).sum())])
 x=pd.DataFrame(rows,columns='tipo leidas ambas tasa rna_sst rna_lamp5 otras'.split())
 save(x,'lamp5_multi')
 v=pair[pair.aok&pair.asub.isin(INH+EXC)]
 A=count(v.rename(columns={'asub':'sub'}));B=count(v[v.rok].rename(columns={'asub':'sub'}));C=count(v[v.rok&v['rsub'].isin(INH+EXC)].rename(columns={'rsub':'sub'}))
 for nm,kv in [('multi_a',A),('multi_filtrado',B),('multi_arn',C)]:
  evaluate(kv,nm,[decomp[0]])
 q=features(A).razon;w=features(B).razon
 for source,signal in [('retencion',w-q),('misma_etiqueta',features(C).razon-w)]:
  d=data.join(signal.rename('x'),how='inner')
  if float(d.x.std())<1.e-12:
   assert source=='misma_etiqueta' and np.allclose(d.x,0)
   print('ATAC y ARN tienen la misma etiqueta cuando se conservan ambos en el atlas. Cambio no estimable.',flush=True)
   continue
  for y in ['memoria','casi']:
   allrows.append(dict(fuente=source,senal='delta',ajuste='base',variable=y,**single(d,d.x,base,y)))
 out=pd.DataFrame(allrows);out['q']=stats.false_discovery_control(out.p.to_numpy())
 save(out,'lamp5_ajustes')
 print(x.round(3).to_string(index=False))
 print(out.query("variable=='memoria' and ((fuente=='ARN') or (senal in ['razon','delta'] and ajuste=='base'))")[['fuente','senal','ajuste','n','r','p','q','mejora']].round(5).to_string(index=False))
 print(out.query("fuente=='ARN' and senal=='razon' and ajuste=='base'")[['variable','n','r','p','q','mejora']].round(4).to_string(index=False))
if __name__=='__main__':model()
