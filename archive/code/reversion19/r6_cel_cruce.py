from r6_ceros import *
from r6_cel_pm import RSCEL
from r6_somas_lee import P
MS=['deposito','pm','pm_fondo','pm_sin_cuantiles']
def all0():
 idx,modes,opts=prepare()
 vv,ct=process(idx,modes)
 ec={}
 for tag in MS:
  with np.load(P/('cel_'+tag+'.npz'))as f:
   mat=pd.DataFrame(f['d'],columns=f['idx'])
   ec[tag]=mat[idx].to_numpy()
 assert np.allclose(ec['deposito'],vv['EC','cuantil','empate'])
 return idx,ct,vv,ec
def many(d,idx):
 v=pd.DataFrame(d,columns=idx)
 z=calc(v)
 assert np.allclose(z.b,d.mean(axis=0))
 return z
def complement(z):
 w=z.copy()
 vals=z.to_numpy()
 w.iloc[:,:]=np.where(vals>=.9999999999,1.,1.-vals)
 return w
def rank3(ba9,ec,stg,early):
 # Basta con que una sola modalidad de EC falle para empeorar el rango robusto.
 def choose(s,k):return s['p_'+k]
 def rowmax(a,b):return np.maximum(a,b)
 def rowmin(a,b):return np.minimum(a,b)
 p0=[choose(ba9,'p'),np.maximum.reduce([choose(x,'p')for x in ec]),choose(stg,'p')]
 n0=[choose(ba9,'n'),np.maximum.reduce([choose(x,'n')for x in ec]),choose(stg,'n')]
 w=pd.DataFrame(dict(B_pos=p0[0],E_pos=p0[1],S_pos=p0[2],B_neg=n0[0],E_neg=n0[1],S_neg=n0[2]))
 w['sgn']=np.where(w.B_pos<w.B_neg,1,-1)+np.where(w.E_pos<w.E_neg,3,-3)+np.where(w.S_pos<w.S_neg,9,-9)
 for label,lim,k in [('libre',np.maximum.reduce(np.minimum(p0,n0)),8),('uniforme',np.minimum(np.maximum.reduce(p0),np.maximum.reduce(n0)),2)]:
  w['lim_'+label]=lim
  w['rango_'+label]=pd.Series(lim,index=w.index).rank(method='min').astype(int)
  w['empates_'+label]=w.groupby('lim_'+label)['lim_'+label].transform('size')
  w['p_conj_'+label]=np.minimum(1.,k*lim)
  w['p_conj_corr_'+label]=holm(w['p_conj_'+label])
  w['p_glob_'+label]=np.minimum(1.,len(w)*k*(np.floor(lim*256+1e-10)/256)*(np.floor(lim*1024+1e-10)/1024)**2)
 w['medible']=early
 w['b_B']=ba9.b;w['b_S']=stg.b;w['b_Emin']=np.minimum.reduce([h.b for h in ec]);w['b_Emax']=np.maximum.reduce([h.b for h in ec])
 return w
def examine():
 idx,raw,xx,ec=all0()
 panels={k:many(v,idx)for k,v in ec.items()}
 te=raw['STG','mediana']
 s=xx['STG','mediana','empate'];stg=many(s,idx)
 out=[];ranks=[];ss=[];cross=[];effects=[]
 focus=idx.intersection(FOCUS)
 for tag in ['si_9','qc_-1']:
  b=xx['BA9',tag,'empate'];b9=many(b,idx);br=raw['BA9',tag]
  early=((br[0]>0)&(br[1]>0)).all(axis=0)&((te[0]>0)&(te[1]>0)).all(axis=0)
  for key in MS+['peor4']:
   tab0=rank3(b9,[panels[key]]if key!='peor4'else list(panels.values()),stg,early)
   view=tab0.loc[focus].copy()
   if key!='peor4':
    z=np.vstack([b,ec[key],s])
    codes,mask=se.encode(z.T)
    pv=se.score(codes,mask,28)
    nneg=(z< -1.e-10).sum(axis=0);npos=(z>1.e-10).sum(axis=0)
    tab0['neg']=nneg;tab0['pos']=npos
    tab0['p_signos']=pv/2**28
    tab0['rango_signos']=pd.Series(pv).rank(method='min').to_numpy()
    tab0['p_signos_holm']=holm(pv/2**28)
    a=idx.get_loc('RSRP1');v=idx.get_loc('LONP1')
    threshold=int(pv[a])
    elig=idx[pv<=58]
    ss.append(dict(BA9=tag,EC=key,extremos=len(elig),genes='|'.join(elig),RSRP1_neg=nneg[a],RSRP1_antes=int((pv<pv[a]).sum()),RSRP1_iguales=int((pv==pv[a]).sum()),RSRP1_p_holm=tab0.p_signos_holm.iat[a],LONP1_pos=npos[v],LONP1_p_holm=tab0.p_signos_holm.iat[v]))
    d=z[:,a,None]-z
    rate_before=((d< -1.e-10).sum(axis=0))
    more=((d>1.e-10).sum(axis=0))
    for k,i,j in [('RSRP1','LONP1',v),('RSRP1','NRXN3',idx.get_loc('NRXN3'))]:
     above=(rate_before>rate_before[j]).sum()
     z0=d[:,j]
     cross.append(dict(BA9=tag,EC=key,objetivo=k,referencia=i,neg=rate_before[j],pos=more[j],antes=above,empates=(rate_before==rate_before[j]).sum(),ref_27=(rate_before>=27).sum(),ref_28=(rate_before>=28).sum(),mediana=np.median(rate_before),q05=np.quantile(rate_before,.05),q95=np.quantile(rate_before,.95),b_B=z0[:8].mean(),b_E=z0[8:18].mean(),b_S=z0[18:].mean()))
    for r in ['BA9','EC','STG']:
     m={'BA9':b,'EC':ec[key],'STG':s}[r]
     f=pd.DataFrame(m[:,idx.get_indexer(focus)],columns=focus)
     f['RSRP1_LONP1']=f.RSRP1-f.LONP1
     f['NRXN3_otras']=f.NRXN3-.5*f.NRXN2-.5*f.NRXN1
     f['RSRP1_neur']=f.RSRP1-np.mean(m[:,idx.get_indexer(idx.intersection(NEUR))],axis=1)
     f['LONP1_neur']=f.LONP1-np.mean(m[:,idx.get_indexer(idx.intersection(NEUR))],axis=1)
     effects.append(calc(f).reset_index(names='gen').assign(BA9=tag,EC=key,lugar=r))
   tab0=tab0.reset_index(names='gen').assign(BA9=tag,EC=key)
   ranks.append(tab0[tab0.gen.isin(focus)|tab0.rango_libre.le(20)|tab0.rango_uniforme.le(20)])
   if key=='peor4':
    out.append(tab0)
    print(tag,'peor 4',flush=True)
    print(report(tab0.nsmallest(5,'lim_uniforme'),'gen b_B b_Emin b_Emax b_S rango_uniforme p_glob_uniforme',4))
    print(report(tab0.nsmallest(5,'lim_libre'),'gen rango_libre p_glob_libre',4))
 print(report(pd.DataFrame(ss),'BA9 EC extremos genes RSRP1_neg RSRP1_antes RSRP1_p_holm LONP1_pos LONP1_p_holm',6))
 print(report(pd.DataFrame(cross).query("referencia=='LONP1'"),'BA9 EC neg antes empates ref_27 ref_28',4))
 for z,n in [(ranks,'rangos'),(out,'amplio'),(effects,'efectos')]:save(pd.concat(z,ignore_index=True),'r6_cel_'+n)
 for z,n in [(ss,'signos'),(cross,'referencias')]:save(pd.DataFrame(z),'r6_cel_'+n)
if __name__=='__main__':examine()
