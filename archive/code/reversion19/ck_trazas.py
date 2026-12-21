from ck_cotas import *
from scipy.spatial.distance import cdist
def inventory(src):
 m=[];y=[]
 def put(fig,region,age,label,v):
  obs=np.r_[:15,21:81]
  assert v.shape[0]==81 and np.isfinite(v[obs]).all()and np.isnan(v[15:21]).all()
  for i,t in enumerate(v[obs].T):
   m.append(dict(fig=fig,area=region,edad=age,brazo=label,col=i+1))
   y.append(t)
 for (tag,area,age),raw,en in curves(src):
  for j,name in enumerate(['veh','CCK4'] if tag=='agudo'else ['veh90','HT']):
   put('6'if tag=='agudo'else'7',area,age,name,raw[:,j,:])
 a=read0(books(src)[1],11,'Supp Fig.7')
 for i,area in enumerate(REG):
  j=75*i
  for k,key in enumerate(['WT','tg']):
   slot=1+j+k*10
   v=a.iloc[2:83,slot:slot+10].apply(pd.to_numeric,errors='coerce').to_numpy(float)
   put('S7AC',area,2,key,v)
   q=a.iloc[86:96,j+k].to_numpy(float)
   assert abs(q-v[-10:].mean(axis=0)).max()<.001
  for k,age in enumerate([2,5]+AGE):
   slot=23+j+10*k
   v=a.iloc[2:83,slot:slot+10].apply(pd.to_numeric,errors='coerce').to_numpy(float)
   put('S7BD',area,age,'tg',v)
   q=a.iloc[2:12,150+7*i+k].to_numpy(float)
   assert abs(q-v[-10:].mean(axis=0)).max()<.001
 m=pd.DataFrame(m);y=np.asarray(y,dtype=float)
 assert len(m)==144+80+40+100 and y.shape==(364,75)
 return m,y
def dupscan(m,y):
 i,j=np.triu_indices(len(y),1)
 z=abs(y[i]-y[j])
 def tag(t):
  return m.iloc[t][['fig','area','edad','brazo']].astype(str).agg('_'.join,axis=1).to_numpy()
 s=np.where(z<1.e-10,1,0).astype(np.int32)
 eq=(z<1.e-5).sum(axis=1)
 shared=(z<.001).sum(axis=1)
 after=(z[:,15:]<.001).sum(axis=1)
 d=y[:,15:]-y[:,15:].mean(axis=1)[:,None]
 d/=np.linalg.norm(d,axis=1)[:,None]
 cor=(d@d.T)[i,j]
 length=np.zeros(len(z),int);big=length.copy()
 for k in range(s.shape[1]):
  length=(length+1)*s[:,k]
  big=np.maximum(big,length)
 nm=tag(np.arange(len(y)))
 same=nm[i]==nm[j]
 full=pd.DataFrame(dict(i=i,j=j,g1=nm[i],g2=nm[j],col1=m.col.values[i],col2=m.col.values[j],misma=same,exacto=(z==0).sum(axis=1),exacto_pre=(z[:,:15]==0).sum(axis=1),exacto_post=(z[:,15:]==0).sum(axis=1),exacto_final=(z[:,-10:]==0).sum(axis=1),practico=eq,similar=shared,similar_post=after,r_post=cor,maximo=z.max(axis=1),tramo=big))
 fr=full.groupby(['g1','g2'],sort=True).agg(pares=('exacto','size'),algun_igual=('exacto',lambda x:(x>0).sum()),igual_total=('exacto',lambda x:(x==75).sum()),igual_casi=('practico',lambda x:(x==75).sum()),tramo_max=('tramo','max'),base_max=('exacto_pre','max'),tras_max=('exacto_post','max'),tras_iguales=('exacto_post',lambda x:(x==60).sum()),r_post_max=('r_post','max'),similares=('similar_post',lambda x:(x>=30).sum()),similares10=('similar_post',lambda x:(x>=10).sum()),tramo10=('tramo',lambda x:(x>=10).sum())).reset_index()
 return full,fr
def matched(m,y):
 rows=[];time=[];areas=[];alternates={}
 for r in REG:
  alt=[]
  for a in AGE:
   def ix(tag,arm):
    return m[m.area.eq(r)&m.edad.eq(a)&m.fig.eq(tag)&m.brazo.eq(arm)].sort_values('col').index
   g=ix('6','veh');w=ix('S7BD','tg');h=ix('6','CCK4')
   assert len(g)==len(h)==12 and len(w)==10
   v=y[g];z=y[w];t=y[h]
   i=cdist(z,v,metric='cityblock').argmin(axis=1)
   vs=v[i];dl=vs-z
   for k,j in enumerate(i):
    d=dl[k]
    rows.append(dict(area=r,edad=a,S7=k+1,vehiculo6=int(j+1),iguales=(d==0).sum(),proximos=(abs(d)<1e-5).sum(),iguales_base=(d[:15]==0).sum(),iguales_post=(d[15:]==0).sum(),iguales_ultimo=(d[-10:]==0).sum(),diferencia_media=d.mean(),max_abs=abs(d).max(),diferencia_final=d[-10:].mean(),r_post=np.corrcoef(vs[k,15:],z[k,15:])[0,1]))
   for tt,values in enumerate(dl.T):
    time.append(dict(area=r,edad=a,minuto=np.r_[-20:-5,1:61][tt],igual=(values==0).sum(),mayor01=(abs(values)>.1).sum(),mayor1=(abs(values)>1.).sum(),maximo=abs(values).max(),cambio=values.mean()))
   # Sustitución si los pares son unívocos y sus números de columna coinciden.
   dij=v.copy()
   if len(set(i))==len(w):
    dij[i]=z
    alt.append(np.vstack([dij[:,-10:].mean(axis=1),t[:,-10:].mean(axis=1)]))
    changed=dij[:,-10:].mean()
   else:changed=np.nan
   areas.append(dict(area=r,edad=a,mismos_indices=np.array_equal(i,np.arange(10)),unicos=len(set(i)),igual_75=(dl==0).sum(),igual_base=(dl[:,:15]==0).sum(),igual_final=(dl[:,-10:]==0).sum(),igual_post=(dl[:,15:]==0).sum(),norma1=np.abs(dl).mean(),media_veh12=v[:,-10:].mean(),media_veh10=vs[:,-10:].mean(),media_S7=z[:,-10:].mean(),media_CCK=t[:,-10:].mean(),b=t[:,-10:].mean()-v[:,-10:].mean(),b_sustituye=t[:,-10:].mean()-changed,b_control_S7=t[:,-10:].mean()-z[:,-10:].mean()))
  if len(alt)==3:alternates[r]=alt
 return pd.DataFrame(rows),pd.DataFrame(time),pd.DataFrame(areas),alternates
def run_traces(src,out):
 m,y=inventory(src)
 v,t=dupscan(m,y)
 a,k,b,al=matched(m,y)
 rows=[]
 from ck_diseno import dominating
 for region,z in al.items():
  b1=np.mean([v[1].mean()-v[0].mean()for v in z])
  c,u=upper(sumdist([dominating(arrange(x))for x in z],'mismos'),b1)
  rows.append(dict(area=region,media=b1,limite=c))
 if len(rows):
  g=pd.DataFrame(rows);g['holm']=holm(np.r_[g.limite,np.ones(2-len(g))])[:len(g)]
  save(g,out,'trazas_sustituye')
 for nm,u in [('similitud',t),('coinciden',v[(v.exacto>=4)|(v.similar>=10)|(v.r_post>.94)]),('control',a),('minuto',k),('diferencia',b)]:save(u,out,'trazas_'+nm)
 return v,t,a,k,b
if __name__=='__main__':
 v,t,a,k,b=run_traces(Path('fuentes'),Path('res'))
 print(t.loc[t.similares10.gt(0)|t.tramo10.gt(0),['g1','g2','igual_total','igual_casi','tramo_max','similares10']].to_string(index=False)[:1390])
 print(b[['area','edad','mismos_indices','unicos','igual_75','igual_base','igual_final','b','b_sustituye','b_control_S7']].round(5).to_string(index=False))
