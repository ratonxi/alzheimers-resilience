from r7_sst_parejas import *
AUX='ACTB HSPA1A HSPB1 GAPDH RBFOX3 MALAT1 GPHN GRIA2 SLC12A5 SLC12A2 ATP6V1A ATP6V1D GRIN2A NRXN1 NRXN3 NRXN2 RAB3A VAMP2 SYN2 PCLO RIMS1 DLG4 GABBR1 GABBR2 CCK DDIT3 CAP2 RSRP1 RAB27B CRH CORT NPY VIP PVALB STMN2 SLC6A1 SNAP91 SSTR2'.split()
LIST=list(dict.fromkeys(MARKS+AUX))
def load(cache):
 t=pd.read_parquet(cache/'sst_amplio.parquet')
 assert t.index.equals(pd.RangeIndex(len(t)))and len(t)==231107
 t['alta']=t.ad.isin(STRATA['IntHigh_ADNC'])
 t['estado']=t.SST.gt(0).to_numpy(int)*2+t.VGF.gt(0).to_numpy(int)
 return t
def matching(t,p=3,o=0,mode='base'):
 values=t[['u','g']].to_numpy(float)
 z=np.array([.12,.10])
 if mode=='fino':z=z*.5
 if mode=='sin_panel':
  m=t[MARKS].to_numpy()
  values=values-np.c_[m.sum(axis=1),np.sum(m>0,axis=1)]
 if mode=='mito':
  values=np.c_[values,t.mito.to_numpy(dtype=float)+.001,t.doblete.to_numpy(dtype=float)+.025]
  z=np.r_[z,.25,.25]
 assert np.min(values)>0
 log=np.log10(values)
 good=t.u.between(4000,35000)&t.g.ge(1500)
 if mode=='alto':good=t.u.between(10000,60000)&t.g.ge(2500)
 good&=~t.falla&t.estado.isin([p,o])
 ix=np.flatnonzero(good.values)
 e=t.estado.to_numpy()
 rows=[]
 h=t.iloc[ix].groupby(['region','tipo','grupo','sub'],observed=True).indices
 for (reg,tech,person,su),jj in h.items():
  g=ix[jj];a=g[e[g]==p];b=g[e[g]==o]
  if not len(a) or not len(b):continue
  # Matriz de distancias, asignación de máximo cardinal sin reemplazo.
  delta=np.abs(log[a,None,:]-log[b][None,:,:])/z
  cond=delta.max(axis=2)<=1.
  cost=np.linalg.norm(delta,axis=2)
  i,j=linear_sum_assignment(np.where(cond,cost,(1+min(len(a),len(b)))*4.))
  ok=cond[i,j]
  rows.extend(zip(a[i[ok]],b[j[ok]],cost[i[ok],j[ok]]))
 a=pd.DataFrame(rows,columns=['pos','neg','dist'])
 assert a.pos.is_unique and a.neg.is_unique and not set(a.pos)&set(a.neg)
 for k in ['region','tipo','alta','grupo','sub']:
  z=t[k].to_numpy()
  assert np.array_equal(z[a.pos],z[a.neg])
  a[k]=z[a.pos]
 a=a[a.groupby(['region','tipo','grupo']).pos.transform('size')>=2].copy().reset_index(drop=True)
 return a
def effect(y,x,k,tau,columns,z):
 n=len(y);mult=np.log(2)
 assert y.shape==x.shape
 ma=x.mean(axis=0);mb=y.mean(axis=0);diff=y-x
 p=np.array([wilc(xx)if n>=4 else 1. for xx in diff.T])
 res=taux(mb,ma);l,u,k0=ci(taux(tau@y,tau@x))
 r=pd.DataFrame(dict(**k,gen=columns,ambos=ma,cero=mb,delta=mb-ma,ratio=res,li=l,ls=u,validas=k0,p=p,bh=bh(p),holm=holm(p)))
 return r
def stats_one(t,w,label,mode,q,B,out):
 cols=LIST if mode=='base'and label=='3_0'else ['SYP','SYT1','GAD2','SLC32A1','GAD1','SNAP25','FOS','RPH3A','CADPS','ACTB','GAPDH']
 a=t.loc[w.pos].reset_index(drop=True);b=t.loc[w.neg].reset_index(drop=True)
 rng=np.random.default_rng(550763)
 extras=[];allz={};summ=[];effects=[];rit=[]
 for (reg,tech,high),idx in w.groupby(['region','tipo','alta']).indices.items():
  aa=a.iloc[idx];bb=b.iloc[idx]
  n=aa.grupo.nunique()
  if n<3:continue
  info=dict(region=reg,tecnica=tech,alta=bool(high),estados=label,modo=mode,n=n,pares=len(idx))
  ww=rng.multinomial(n,[1/n]*n,size=B)/n
  aux={}
  for k in ['u','g','mito','doblete','MALAT1','GAPDH','ACTB','SST','VGF','SYP','SYT1']:
   aux[k+'_pos']=aa[k].mean();aux[k+'_neg']=bb[k].mean()
  extras.append(dict(**info,**aux))
  for how in (['log','suma','det']if mode=='base'and label=='3_0'else ['log']):
   x=average(aa,aa[cols].astype(float),how)
   y=average(bb,bb[cols].astype(float),how)
   id0=dict(**info,escala=how)
   effects.append(effect(y,x,id0,ww,cols,q))
   m0=cols.index('SYP');m1=cols.index('SYT1')
   def calc(x,y):
    # Cociente de razones sumado a nivel de los grupos. Se ignora la escala de la biblioteca en el contraste por persona.
    return taux(y[:,m0]*x[:,m1],x[:,m0]*y[:,m1])
   co=calc(x.mean(axis=0,keepdims=True),y.mean(axis=0,keepdims=True))[0]
   boot=calc(ww@x,ww@y)
   l,u,vc=ci(boot[:,None])
   dist=y[:,m0]*x[:,m1]-y[:,m1]*x[:,m0]
   p00=wilc(dist)
   prim=np.array([wilc(y[:,j]-x[:,j])for j in [m0,m1]]+[p00])
   summ.append(dict(**id0,razon_de_razones=co,li=l.item(),ls=u.item(),validas=vc.item(),negativo=int((dist<0).sum()),positivo=int((dist>0).sum()),p=p00,holm_rel=holm(prim)[2],holm_syp=holm(prim)[0],holm_syt1=holm(prim)[1]))
   if mode=='base'and label=='3_0':allz[reg,tech,how,high]=((x,y),taux(ww@y,ww@x))
 if allz:
  for (reg,tech,how,hi)in allz:
   if hi and (reg,tech,how,False)in allz:
    pair1,b1=allz[reg,tech,how,True];pair2,b2=allz[reg,tech,how,False]
    c=contrasts(tuple(g[:,:len(MARKS)]for g in pair1),tuple(g[:,:len(MARKS)]for g in pair2),b1[:,:len(MARKS)],b2[:,:len(MARKS)],how)
    rit.append(c.assign(region=reg,tecnica=tech))
  save(pd.concat(rit,ignore_index=True),'itg_interaccion',out)
 return pd.concat(effects,ignore_index=True),pd.DataFrame(summ),pd.DataFrame(extras)
def run(t,cache,out,main=True):
 tasks=[(3,0,'base')]if main else [(3,0,w)for w in ['sin_panel','alto','fino','mito']]+[(p,o,'base')for p,o in [(3,2),(3,1),(2,0),(1,0)]]
 rec=[];zra=[];sel=[]
 for p,o,mode in tasks:
  a=matching(t,p,o,mode);lab=str(p)+'_'+str(o)
  a.to_parquet(cache/f'seleccion_syp_{lab}_{mode}.parquet',index=False)
  print(lab,mode,len(a),flush=True)
  result,rel,q=stats_one(t,a,lab,mode,None,19999 if main else 3999,out)
  rec.append(result);zra.append(rel);sel.append(q)
 for data,name in [(rec,'efectos'),(zra,'relativo'),(sel,'seleccion')]:
  save(pd.concat(data,ignore_index=True),'itg_'+name+(''if main else'_sensibilidad'),out)
if __name__=='__main__':
 from origenes import C,R
 import sys
 folder=C/'r7_auditoria'
 t=load(folder)
 run(t,folder,R,'--variar'not in sys.argv)
