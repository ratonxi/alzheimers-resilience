from ca1_giro import *
def prefix(v):
 t=v['t']
 last=int(np.floor(t[-1]))
 use=v['dentro'][v['fr']]&(t[v['fr']]<last)
 ev=np.floor(t[v['fr'][use]]).astype(int);n=v['n']
 ct=np.bincount(ev*n+v['ne'][use],minlength=n*last).reshape(-1,n)
 ok=v['dentro']&(t<last)
 ti=np.floor(t[ok]).astype(int)
 pos,rad=polar(v)
 occ=np.bincount(ti*8+pos[ok],minlength=last*8).reshape(last,8)
 nv=np.bincount(ti,minlength=last)
 walk=np.bincount(ti,weights=(v['speed'][ok]>=2),minlength=last)
 def win(q,W=180):
  y=np.concatenate([np.zeros((1,)+q.shape[1:]),np.cumsum(q,axis=0)],axis=0)
  return y[W:]-y[:-W]
 e=win(ct)
 active=(e>0)
 major=win(occ).max(1)
 return pd.DataFrame(dict(s=np.arange(len(e)),activa=active.mean(1)*100,media=e.mean(1)/3,sector=100*major/win(nv),marcha=100*win(walk)/win(nv),nact=active.sum(1)))
def compare(z,name='activa'):
 a=z[z.ses==1].set_index(['raton','ad','mk','s'])[name];b=z[z.ses==3].set_index(['raton','ad','mk','s'])[name]
 d=(b-a).rename('cambio').reset_index()
 x=d.groupby(['ad','mk','s']).cambio.mean().unstack([0,1])
 y=pd.DataFrame(dict(s=x.index,WT_veh=x[0,0],WT_MK=x[0,1],FAD_veh=x[1,0],FAD_MK=x[1,1],todos=d.groupby('s').cambio.mean()))
 y['dif_FAD']=y.FAD_MK-y.FAD_veh;y['inter']=y.dif_FAD-(y.WT_MK-y.WT_veh)
 return y.reset_index(drop=True)
def main():
 d=tabla();rows=[];comp=[];means=[]
 for animal,td in d.groupby('raton'):
  a=triplet(td)
  for v,r in zip(a,td.itertuples()):
   w=prefix(v);rows.append(w.assign(raton=animal,ad=r.ad,mk=r.mk,ses=r.ses))
 u=pd.concat(rows,ignore_index=True)
 q=tab('ca1_ventana_duracion').query("segundos==180")
 t=u.groupby(['raton','ses']).nact.agg(['first','mean','max','min']).reset_index()
 s=t.merge(q,on=['raton','ses'])
 for name,k in [('first','inicial'),('mean','promedio'),('max','maximo'),('min','minimo')]:assert np.allclose(s[name],s[k])
 last=u.groupby(['raton','ses']).s.max().min()
 for mode in ['comun','relativo']:
  if mode=='comun':g=u.loc[u.s<=last].copy()
  else:g=pd.concat([x.iloc[np.rint(np.linspace(0,len(x)-1,last+1)).astype(int)].assign(s=np.arange(last+1)) for _,x in u.groupby(['raton','ses'])],ignore_index=True)
  assert len(g)==63*(last+1)
  for metric in ['activa','media','marcha','sector']:
   z=compare(g,metric)
   comp.append(z.assign(modo=mode,medida=metric))
   for k in z.columns[1:]:
    h=z[k]
    means.append(dict(modo=mode,medida=metric,grupo=k,pasos=len(z),inicio=h.iloc[0],ultimo=h.iloc[-1],promedio=h.mean(),minimo=h.min(),maximo=h.max(),min_idx=h.idxmin(),max_idx=h.idxmax(),positivos=int((h>0).sum())))
 save(pd.concat(comp,ignore_index=True),'ca1_inicio');save(means,'ca1_inicio_extremos')
 others=[];tests=[]
 for key in ['inicial','activas','promedio','uniforme']:
  tt=s.merge(d[d.ses==1][['raton','ad','mk']],on='raton')
  base=tt.pivot(index=['raton','ad','mk','n'],columns='ses',values=key).reset_index()
  base['pp']=100*(base[3]-base[1])/base.n
  others.append(base[['raton','ad','mk','n','pp']].assign(ventana=key))
 for name,ss in [('primera',u[u.s==0]),('segunda',u[u.s==180]),('tercera',u[u.s==360]),('ultima',u.groupby(['raton','ses'],as_index=False).tail(1))]:
  z=ss.pivot(index=['raton','ad','mk'],columns='ses',values=['activa','media','marcha','sector'])
  v=(z.xs(3,axis=1,level=1)-z.xs(1,axis=1,level=1)).reset_index();v['am']=v.ad*v.mk
  for k in [[],['marcha'],['media'],['sector'],['marcha','sector'],['marcha','sector','media']]:
   for target in ['ad','mk','am']:
    cc={'ad':['mk'],'mk':['ad'],'am':['ad','mk']}[target]
    r=regress(v,target,'activa',cc+k)
    tests.append(dict(ventana=name,contraste=target,ajuste=','.join(k) or 'base',**r))
 g=pd.concat(others,ignore_index=True)
 save(g,'ca1_inicio_raton')
 ts=[]
 for key,w in g.groupby('ventana'):
  for group,b in [('todos',w),('FAD_MK',w.query('ad==1 and mk==1')),('FAD_veh',w.query('ad==1 and mk==0')),('WT_MK',w.query('ad==0 and mk==1')),('WT_veh',w.query('ad==0 and mk==0'))]:
   ts.append(dict(modo=key,grupo=group,pondera=np.average(b.pp,weights=b.n),**prueba(b.pp)))
 save(ts,'ca1_inicio_pruebas')
 f=pd.DataFrame(tests);f['holm']=holm(f.p);save(f,'ca1_inicio_ajusta')
 print(pd.DataFrame(means).query("modo=='comun' and medida=='activa'").round(3).to_string(index=False))
if __name__=='__main__':main()
