from r6_granulos import *
import time
IMPORTANT=[BASE,'quita_VGF','suma','otras_ves','procesa_ves','gr','ves']
def runt(B=399999):
 dat=getdata()
 rng=np.random.default_rng(20261221)
 per=[];mix=[]
 for lab in ['S-E','P-E','S','P','SP-E','S-P','E']:
  for group in ['inicial','nueva']:
   rows=[]
   for (tag,series),dd in dat.items():
    if tag!=group:continue
    tmp=mixture(series,dd,lab)
    if tmp is None:continue
    d,cc,z,meta,(H,r,x)=tmp
    used=[a for a in IMPORTANT if a in z]
    assert set(used)>=set([BASE,'quita_VGF','suma','gr','ves'])
    u=unit(H@stats.rankdata(z[used].values,axis=0))
    assert np.allclose((u*u).sum(axis=0),1.)
    assert np.max(abs(u.sum(axis=0)))<1.e-6
    f=pd.DataFrame(index=d.index)
    for k in cc:f[k]=d[k]
    f['pred']=x;f['valor']=z[BASE]
    r0=regress(f,'pred','valor',cc)
    # Contraste de cada preparación por rangos. Comprobar que la pendiente se reconstruye al quitar una persona.
    chk=[]
    for i in d.index:
     sub=f.drop(index=i)
     hh,_=component(sub,cc)
     v=sub.pred.values
     if np.linalg.norm(hh@v)>1.e-8:
      chk.append((v@hh@sub.valor.values)/(v@hh@v))
    assert np.allclose([min(chk),max(chk)],[r0['omite_min'],r0['omite_max']],atol=2.e-6)
    per.append(dict(clase=lab,serie=series,bloque=tag,**r0))
    rows.append((series,used,r,u,meta['df'],len(x)))
   same=[k for k in IMPORTANT if all(k in j[1] for j in rows)]
   y=np.zeros((B+1,len(same)));z0=np.zeros_like(y)
   weights=[]
   for series,names,x,y0,df,n in rows:
    a0=y0[:,[names.index(k)for k in same]]
    weight=np.sqrt(df+1)
    weights.append(weight)
    # Residuales centrados. Cada misma permutación en todos los marcadores de la serie.
    for i in range(0,B+1,8192):
     k=min(B+1,i+8192)
     perm=rng.permuted(np.broadcast_to(x,(k-i,n)),axis=1)
     if i==0:perm[0]=x
     z=perm@a0
     y[i:k]+=weight*np.sqrt(n-1)*z
     z0[i:k]+=np.sqrt(n-1)*z
   for mode,res in [('raiz_gl',y/np.linalg.norm(weights)),('igual',z0/np.sqrt(len(weights)))]:
    for j,k in enumerate(same):
     obs=res[0,j]
     hit=int((abs(res[:,j])>=abs(obs)-1.e-10).sum())
     p0=hit/(B+1)
     ci=stats.binomtest(hit-1,B).proportion_ci()
     mix.append(dict(clase=lab,bloque=group,modo=mode,senal=k,series=len(weights),personas=sum(q[-1]for q in rows),estadistico=obs,permutaciones=B,iguales_o_mas=hit-1,p=p0,p_inferior=np.mean(res[:,j]<=obs+1.e-10),mc_min=ci.low,mc_max=ci.high))
   print(lab,group,round(y[0,0]/np.linalg.norm(weights),4),flush=True)
 a=pd.DataFrame(per);b=pd.DataFrame(mix)
 ix=b.senal.eq(BASE)&b.clase.isin(MAIN)
 b.loc[ix,'holm4']=b[ix].groupby(['bloque','modo']).p.transform(holm)
 b['q']=b.groupby(['bloque','modo']).p.transform(bh)
 con=[]
 for (c,m,k),q in b.groupby(['clase','modo','senal']):
  if len(q)<2:continue
  t=q.set_index('bloque')
  v=t.estadistico
  pu=t.p_inferior
  p2=q.p.max()if abs(np.sign(v).sum())==2 else 1.
  con.append(dict(clase=c,modo=m,senal=k,p_conj=p2,signos=int(np.sign(v).sum()),p_desc=max(pu)))
 f=pd.DataFrame(con)
 sel=f.senal.eq(BASE)&f.clase.isin(MAIN)
 f.loc[sel,'holm4']=f[sel].groupby('modo').p_conj.transform(holm)
 save(a,'r6_gran_perm_quita');save(b,'r6_gran_perm_montecarlo');save(f,'r6_gran_perm_ambos')
 print(report(b[ix&b.modo.eq('raiz_gl')],'clase bloque personas estadistico iguales_o_mas p mc_max holm4',7))
 print(report(f[sel&f.modo.eq('raiz_gl')],'clase p_conj holm4',7))
if __name__=='__main__':runt()
