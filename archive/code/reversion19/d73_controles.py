"""Cotejo por pares de ensayos y controles de especificidad visual en la prueba inmediata."""
from d73_base import *
def centered(v,gr):
 g=np.unique(gr,return_inverse=True)[1]
 if v.ndim==1:return v-(np.bincount(g,v)/np.bincount(g))[g]
 out=np.empty_like(v,dtype=float)
 for j in np.unique(g):
  ix=g==j;out[ix]=v[ix]-v[ix].mean(axis=0)
 return out
def contrast(y,x,f,adjusted=None):
 if len(y)<2:return
 xx=centered(x,f);a=centered(y,f);c=xx@xx
 if c<=1.e-10:return
 groups=np.unique(f[np.abs(xx)>1.e-12])
 q=np.isin(f,groups)
 if adjusted is not None:
  z=centered(adjusted,f)
  if z.ndim==1:z=z[:,None]
  pr=z@np.linalg.lstsq(z,xx,rcond=None)[0];xx=xx-pr;den=xx@xx
  if den<1.e-8 or den/c<.02:return
 else:den=c
 return dict(b=xx@a/den,n=int(q.sum()),eventos=len(a),grupos=len(groups),den=den,original=c,razon=den/c)
def ratesession(n,q):
 t,g,y,k=eligible(n,q)
 s=trains(q);v=[np.sort(tt)for tt in s];a=areas(q)
 qc=np.array([quality(w)['depurar']for w in s],bool)
 l=q['loads'];ok=valid(n,q,t)
 old=q['probe_in_out']==1;acc=q['response_accuracy']==1
 answer=(old==acc).astype(float);rt=t['R']-t['P'];pr=q['P'].astype(int)
 training=rate(v,t['A'],.2,.8)
 pre=rate(v,t['P'],-.4,0);response=rate(v,t['P'],.2,.6)
 mats={'sonda':response,'inicial':rate(v,t['P'],0,.2),'antes':pre,'resta':response-pre,'corta':rate(v,t['P'],.2,.45)}
 pre_old=None
 first=np.zeros(len(l));orig_cat=np.zeros(len(l),int);orig_pos=orig_cat.copy()
 when=np.full(len(l),np.nan);ordinal=when.copy();correct_prev=when.copy()
 if n==DATA[0]:
  qpic=np.stack([q['A'],q['B'],q['C']],-1)
  ts=np.stack([t[x]for x in 'ABC'],-1)
  ix,jx=np.where(qpic>0)
  assert len(np.unique(qpic[ix,jx]))==len(ix)
  match=pd.Index(qpic[ix,jx]).get_indexer(pr);ix0=match>=0
  ri=ix[match[ix0]];ci=jx[match[ix0]]
  first[ix0]=ts[ri,ci];orig_cat[ix0]=l[ri];orig_pos[ix0]=ci+1
  when[ix0]=t['P'][ix0]-first[ix0];ordinal[ix0]=np.flatnonzero(ix0)-ri
  correct_prev[ix0]=acc[ri]
  assert np.all((ordinal[ix0]==0)==old[ix0])and(when[ix0]>0).all()
  mats['primera']=rate(v,first,.2,.6);mats['mismo_dibujo']=response-mats['primera']
  mats['mismo_cambio']=mats['resta']-(mats['primera']-rate(v,first,-.4,0))
 else:
  z=np.stack([q['A'],q['B'],q['C']],-1)
  stamps=np.stack([t[x]for x in 'ABC'],-1)
  for j in range(len(l)):
   rr,cc=np.where((z==pr[j])&(stamps<t['P'][j])&(stamps>0))
   if len(rr):
    times=stamps[rr,cc];u=np.argmax(times)
    when[j]=t['P'][j]-times[u];ordinal[j]=j-rr[u];orig_pos[j]=cc[u]+1
    orig_cat[j]=l[rr[u]]
 # image duration and identity, never participant details
 return t,g,y,k,l,ok,old,acc,answer,rt,first,orig_cat,orig_pos,when,ordinal,training,mats,a,qc
def pref(t,g,ok,l,A,y,k,same=False):
 # When comparing a probe to its first occurrence, never use that first occurrence to select a cell.
 n=len(l);j=np.arange(n)
 val=np.zeros((n,A.shape[1]));ind=val.copy();cont=val.copy()
 for load,rows in [([1],k),([2,3],y)]:
  test=np.isin(l,load)&ok
  if not test.any():continue
  # The leave-one-out mode uses a separate independent set of trials for every tested probe.
  train=A[rows];cls=g[rows,0];sd=train.std(0)
  means=np.stack([train[cls==u].mean(0) for u in range(1,6)])
  top=exacttop(train,cls);sel=top.sum(0)==1
  val[test]=((top.argmax(0)[None,:]+1==g[test,3,None])&sel)
  ind[test]=sel
  w=(means-means.mean(0))/np.maximum(sd,1.)
  cont[test]=w[g[test,3]-1]
 return val,ind,cont
def independent(n,q,l,g,ok,A,t,train_mask=None):
 # Every occurrence of this target, including earlier trials, is excluded from testing this image's encoding preference.
 v=trains(q);s=[np.sort(a)for a in v]
 pics=np.stack([q['A'],q['B'],q['C']],1)
 clk=np.stack([t[k]for k in 'ABC'],1)
 idx,j=np.where((pics>0)&ok[:,None])
 classes=g[idx,j];mat=rate(s,clk[idx,j],.2,.8)
 rr=pics[idx,j];p=q['P']
 # Exclusion is meaningful only if different images with the same category exist.
 assert len(np.unique(rr))==len(rr)
 ref=pd.Index(rr).get_indexer(p);has=ref>=0
 val=np.zeros_like(A);ind=val.copy();cont=val.copy()
 for k in range(len(l)):
  train=(idx!=k)&(rr!=p[k])
  if has[k]:train&=(idx!=idx[ref[k]])
  assert not (rr[train]==p[k]).any()
  if not ok[k]:continue
  co=classes[train];mm=mat[train];sd=mm.std(0)
  means=np.stack([mm[co==u].mean(0) for u in range(1,6)])
  top=exacttop(mm,co);good=top.sum(0)==1
  val[k]=(top.argmax(0)+1==g[k,3])&good;ind[k]=good
  cont[k]=(means[g[k,3]-1]-means.mean(0))/np.maximum(sd,1.)
 return val,ind,cont
def collect(n,i,h,q):
 t,g,y,k,l,ok,old,acc,answer,rt,first,orig,position,when,ordinal,training,mats,area,qc=ratesession(n,q)
 P=[('base',pref(t,g,ok,l,training,y,k))]
 if n==DATA[0]:P.append(('independiente',independent(n,q,l,g,ok,training,t)))
 out=[];old=old.astype(float)
 for source,(p,b,c) in P:
  for name in REG:
   incl=area==name
   if not incl.any():continue
   for mode in ['completa','limpias']:
    mask=incl&~qc if mode=='limpias'else incl
    if not mask.any():continue
    u=p[:,mask];d=b[:,mask]-u
    ct=c[:,mask]-c[:,mask].mean(1,keepdims=True)
    ct=ct/np.maximum(np.sqrt((ct**2).sum(1,keepdims=True)),1.e-10)
    ab=u.sum(1);ac=d.sum(1)
    yes=u/np.maximum(ab[:,None],1);no=d/np.maximum(ac[:,None],1)
    group=g[:,3]*10+l
    base=(ab>0)&(ac>0)&ok
    for win,mat in mats.items():
     if mode!='completa' and win!='sonda':continue
     first_only=win in ['primera','mismo_dibujo','mismo_cambio']
     if first_only and source!='independiente':continue
     z=mat[:,mask]
     target=np.sum(yes*z,axis=1);other=np.sum(no*z,axis=1)
     diff=target-other
     if not base.any():continue
     methods=['principal']
     if mode=='completa':
      methods+=['preferida','resto','continua','visible','correcta','verdad_aj','respuesta_aj','latencia_aj','primera_tercera','segun_carga','mas_lenta']
      if n==DATA[0] and source=='independiente':methods+=['pareja','misma_posicion','restringida']
     for method in methods:
      if method=='segun_carga':loads=(1,3)
      else:loads=(0,)
      for load in loads:
       mm=base.copy();gr=group.copy()
       x=old;v=diff;adj=None
       if first_only:mm&=first>0
       if method=='preferida':v=target
       elif method=='resto':v=other
       elif method=='continua':
        v=(ct*z).sum(1);mm=ok&(np.abs(ct).sum(1)>0)
        if first_only:mm&=first>0
       elif method=='visible':mm&=rt>=.6
       elif method=='mas_lenta':mm&=rt>=1.
       elif method=='correcta':mm&=acc
       elif method=='verdad_aj':adj=answer
       elif method=='respuesta_aj':adj=old;x=answer
       elif method=='latencia_aj':adj=np.column_stack([np.log(np.maximum(rt,.05)),np.arange(len(l))])
       elif method=='primera_tercera':
        mm&=(l==3)&(old==1)&np.isin(position,[1,3]);x=(position==3).astype(float)
       elif method=='segun_carga':mm&=l==load
       elif method=='pareja':mm&=first>0;gr=gr*10+orig
       elif method=='misma_posicion':mm&=first>0;gr=(gr*10+orig)*10+position
       elif method=='restringida':mm&=(first>0)&(orig==l)
       r=contrast(v[mm],x[mm],gr[mm],None if adj is None else adj[mm])
       if r is None:continue
       out.append(dict(datos=n,ses=i,per=h,region=name,entrenamiento=source,tiempo=win,modo=mode,metodo=method,carga=load,**r))
 return out
def summaries(d):
 rows=[];cols=['datos','region','entrenamiento','tiempo','modo','metodo','carga']
 for labs,t in d.groupby(cols):
  m=t.groupby('per').b.mean()
  assert not t.duplicated(['per','ses']).any()
  if len(m)<2:continue
  rows.append(dict(**dict(zip(cols,labs,strict=True)),**est(m.values),sesiones=len(t),ensayos=t.n.sum(),grupos=t.grupos.sum(),fraccion_residual=t.razon.mean(),promedio_sesiones=t.b.mean(),ponderada=np.average(t.b,weights=t.den)))
 w=pd.DataFrame(rows)
 w['holm']=w.groupby(['datos','region','entrenamiento']).p.transform(adjust)
 w['holm_todo']=w.groupby('datos').p.transform(adjust)
 return w
def main():
 rows=[]
 for n in DATA:
  for i,h,q in ids(n):rows.extend(collect(n,i,h,q))
 t=pd.DataFrame(rows)
 sel=t.query('entrenamiento=="base" and modo=="completa" and metodo=="principal" and carga==0')
 prior=pd.read_parquet(C/'sonda.parquet').query('tipo=="interaccion" and carga==0')
 a=sel.merge(prior,on=['datos','ses','region','per','tiempo'],how='outer',validate='1:1')
 assert len(sel)==len(prior)==len(a)and np.max(abs(a.b_x-a.b_y))<1.e-10
 t.to_parquet(C/'controles_sonda.parquet',index=False)
 w=summaries(t);save(w,'controles_sonda')
 s=w.query('region=="hippocampus" and modo=="completa" and ((tiempo=="sonda" and metodo in ["principal","preferida","resto","verdad_aj","respuesta_aj","visible","continua","correcta"]) or (tiempo=="mismo_dibujo" and metodo in ["principal","pareja","misma_posicion"]))')
 print(s[['datos','entrenamiento','tiempo','metodo','personas','media','li','ls','mediana','p','holm','holm_todo']].round(5).to_string(index=False))
if __name__=='__main__':main()
