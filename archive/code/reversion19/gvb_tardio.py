from gvb_respuesta import *
# Los bloques no son necesariamente las mismas neuronas ni el mismo campo de imagen.
# Artículo de Smits et al. (2026), Ligthart es el segundo autor.
cuenta='exp cond well tot pos pct'
morf='exp cond well tot dend bord seg prim sin sin_int'
PANELS.update({'1J':(0,16,cuenta),'2C':(1,1,cuenta),'S1b':(6,1,morf),'S1h':(6,13,'exp cond well tot freq_red freq calcio pico participacion'),'S2a':(7,1,morf),'S2m':(7,13,'exp cond well tot'),'S2o':(7,19,cuenta),'S2p':(7,27,'exp cond well tot ck_nuc'),'S3c':(8,1,cuenta),'S7j':(11,1,cuenta),'S7l':(11,9,cuenta)})
def raw(z):
 d=panel(z)
 if 'pos' in d:
  assert (d['pos']<=d.tot).all()
  assert np.allclose(d['pos']*100/d.tot,d.pct,atol=.0001),z
  d['neg']=d.tot-d['pos']
 if z in ['2C','S2m','S2o','S2p']:d[['tiempo','drug']]=d['cond'].str.split('-',expand=True)
 elif z in ['S2a','S3c']:d[['drug','tiempo']]=d['cond'].str.split('-',expand=True)
 elif z in ['S1b','S1h']:d['tiempo']='15d';d['drug']=d['cond'].replace({'tau-':'Ctr'})
 elif z in ['S7j','S7l']:d['tiempo']='S7';d['drug']=d['cond']
 if 'seg' in d:
  d['sin']=d['sin']/d.dend
  for k in ['dend','bord','seg','prim']:d[k]/=d.tot
 return d
def control(z1,z2):
 a,b=raw(z1),raw(z2)
 x=a[['exp','cond','well','tot']].merge(b,on=['exp','cond','well'],how='outer',indicator=True)
 return dict(a=z1,b=z2,n1=len(a),n2=len(b),en_ambos=(x['_merge']=='both').sum(),conteo_igual=(x.tot_x==x.tot_y).sum(),n1_med=a.tot.median(),n2_med=b.tot.median())
def perf(v,**kw):
 x=v.to_numpy() if hasattr(v,'to_numpy') else np.asarray(v);assert np.isfinite(x).all()
 return summary(x,**kw)
def analisis():
 out=[];comp=[];morf=[];allz=['2C','S2m','S2o','S2p','S3c','S1b','S1h','S2a','S7j','S7l']
 save([control('2C','S2m'),control('S2o','S2p')],'gvb_tardio_compara')
 for z in allz:
  a=raw(z)
  for when,df in a.groupby('tiempo'):
   x=df.groupby(['exp','drug'])
   y=x['tot'].size().unstack()
   h=x.mean(numeric_only=True)
   if 'pos' in h:
    h['fraccion']=h.pos/h.tot;h['fraccion_pozos']=h.pct/100
   drug=[k for k in y.columns if k!='Ctr'];assert len(drug)==1
   b,t=h.xs('Ctr',level='drug'),h.xs(drug[0],level='drug')
   assert len(b)==len(t)==3 and b.index.equals(t.index)
   meta=dict(panel=z,ventana=when,contraste=drug[0],pocillos_base=y.Ctr.sum(),pocillos_bloqueo=y[drug[0]].sum())
   for j in b.index:
    cb,ct=b.at[j,'tot'],t.at[j,'tot']
    row=dict(**meta,replica=int(j),ctrl=cb,exp_final=ct,perdida=(cb-ct)/cb)
    if 'pos' in h:
     pb,pt=b.at[j,'pos'],t.at[j,'pos']
     pq=(pb-pt)/cb
     row.update(pos_ctrl=pb,pos_final=pt,dpos=pq,ganancia_neg=(t.at[j,'neg']-b.at[j,'neg'])/cb,fraccion_ctrl=pb/cb,fraccion_final=pt/ct,razon_fraccion=(pt/ct)/(pb/cb),cuota_total=(cb-ct)/(pb-pt) if pb>pt else np.nan)
     assert np.isclose(row['perdida'],pq-row['ganancia_neg'])
    out.append(row)
   for k in h.columns:
    if k in ['well','pct']:continue
    if (t[k]>0).all() and (b[k]>0).all():
     r=t[k]/b[k]
     comp.append(perf(np.log2(r),**meta,medida=k,tipo='log2',media_razon=r.mean(),media_ctrl=b[k].mean(),media_exp=t[k].mean()))
    else:
     comp.append(perf(t[k]-b[k],**meta,medida=k,tipo='diferencia',media_ctrl=b[k].mean(),media_exp=t[k].mean()))
   if 'pos' in h:
    for k in [0,.25,.5,.75,1]:
     v=((b.tot-t.tot)-k*(b.pos-t.pos))/b.tot
     morf.append(perf(v,**meta,k=k))
 save(out,'gvb_tardio_replicas');save(comp,'gvb_tardio_efectos');save(morf,'gvb_tardio_cotas')
 d=raw('1J');d['tiempo']=d.cond.str.split('d ').str[0].astype(int)
 z=d.groupby(['exp','tiempo'])[['tot','pos','pct']].mean()
 z['fraccion']=z.pos/z.tot;z['neg']=z.tot-z.pos
 rows=[]
 for dia,u in z.groupby(level='tiempo'):
  for k in ['tot','pos','neg','pct','fraccion']:
   m=u[k];assert len(m)==4
   rows.append(dict(dia=dia,variable=k,n=len(m),media=m.mean(),sem=m.sem(),minimo=m.min(),maximo=m.max(),positivos=(m>0).sum()))
 save(rows,'gvb_1j')
 return pd.DataFrame(out),pd.DataFrame(comp)
if __name__=='__main__':
 t,q=analisis()
 print(t[t.panel.eq('S2o')][['ventana','replica','ctrl','exp_final','perdida','pos_ctrl','pos_final','dpos','ganancia_neg','cuota_total']].round(4).to_string(index=False))
 print(q[(q.medida=='tot')&q.panel.isin(['2C','S2m','S2o','S2p'])][['panel','ventana','media_razon','b','li','ls','minimo','maximo','p']].round(3).to_string(index=False))
