from r6_gran_def import *
from r6_nuevas_chicago import B,PRIMARY,SLOPE
from r6_granulos import getdata,mixture,calc_mix,WAYS,MAIN,pool
from r6_diez_sea import localds,series,regul,V3,HT
def chic():
 a=tab('MIT_indice',B/'integrado')
 a=a[a.variable.eq(PRIMARY)&~a.duplicada]
 assert a.sha256.is_unique and len(a)==112
 rows=[]
 for t in a.itertuples():
  path=B/t.archivo;assert digest(path)==t.sha256
  d=pd.read_csv(path,encoding='utf-8-sig',keep_default_na=False,na_values=['','NA','NaN'],usecols=lambda c:not c.startswith('Unnamed:'))
  assert d.cluster_id.nunique()==1 and d.coef.nunique()==1 and d.gene.is_unique
  w=d[d.gene.isin(GP)].copy()
  w=w.rename(columns={'p_adj.glb':'q_original','p_adj.loc':'q_local','p_val':'p','gene':'gen','cluster_id':'subclase'})
  rows.append(w.assign(total=len(d),hash=t.sha256,url=t.url,grupo=t.coleccion))
 d=pd.concat(rows,ignore_index=True)
 d['q_global']=bh(d.p.fillna(1))
 m=d.subclase.str.contains(' SST | PVALB |L2-3 CBLN2')&~d.subclase.str.contains('Chandelier')
 ix=m&d.gen.isin(G+V)&d.coef.eq(SLOPE)
 assert ix.sum()<=56
 d.loc[ix,'holm56']=holm(np.r_[d.loc[ix,'p'].fillna(1),np.ones(56-ix.sum())])[:ix.sum()]
 save(d,'r6_gran_chicago')
 p0=d.pivot(index=['coef','subclase'],columns='gen',values='logFC')
 v=contrasts(p0)
 summary=[]
 for (coef,cl),rows in d.groupby(['coef','subclase']):
  vals=rows.set_index('gen')
  for nm,co in [(BASE,{**{i:1/3 for i in G},**{i:-1/5 for i in V}}),(CREL,{'VGF':1,'SCG2':-.5,'SCG3':-.5}),('VGF_ves',{'VGF':1,**{i:-1/5 for i in V}}),('quita_VGF',{'SCG2':.5,'SCG3':.5,**{i:-1/5 for i in V}})]:
   if not set(co)<=set(vals.index):continue
   w=vals.loc[list(co)]
   b=w.logFC.to_numpy()
   if not np.isfinite(b).all():continue
   z=np.array(list(co.values()))
   est=b@z
   assert np.isclose(v.at[(coef,cl),nm],est)
   # Escala descriptiva, no intervalo ni error exacto por carecer de la covarianza.
   u=np.abs(z*b/np.sqrt(w.F.to_numpy()))
   summary.append(dict(subclase=cl,coef=coef,senal=nm,b=est,escala_max=sum(u),escala_min=max(0.,2*max(u)-sum(u)),escala_independencia=np.linalg.norm(u),cociente=abs(est)/sum(u),signos_a_favor=int(((z*b)*np.sign(est)>0).sum()),genes=len(z)))
 s=pd.DataFrame(summary)
 t=v.reset_index()
 save(s,'r6_gran_chicago_cotas');save(t,'r6_gran_chicago_combinaciones')
 print(report(t[t.coef.eq(SLOPE)&t.subclase.str.contains(' SST | PVALB |L2-3 CBLN2')],'subclase gr_ves VGF_SCG VGF SCG2 SCG3 quita_VGF VGF_ves',4),flush=True)
 print(report(d[ix].nsmallest(6,'p'),'subclase gen logFC p holm56',5),flush=True)
def external():
 rows=[]
 for (block,st),dd in getdata().items():
  for name,how in WAYS.items():
   t=mixture(st,dd,name)
   if not t:continue
   d,cc,z,meta,design=t
   y=0.
   for i,w in how.items():
    u,c,x,lib,mode=dd[i]
    v=np.log2((x.loc[d.index]+.5).div(lib.loc[d.index]+1,axis=0)*1.e6)
    y+=contrasts(v)*w
   assert np.allclose(z[BASE],y[BASE])
   vals=calc_mix((d,cc,y,meta,design),dict(serie=st,bloque=block,clase=name,version='base'))
   rows.append(vals)
 a=pd.concat(rows,ignore_index=True);b=pool(a)
 for g,d in a.groupby(['serie','clase']):
  q=d.set_index('senal')
  assert np.isclose(q.at[BASE,'b'],q.at['quita_VGF','b']+q.at[CREL,'b']/3.)
 save(a,'r6_gran_trio_geo');save(b,'r6_gran_trio_meta')
 print(report(b[b.senal.eq(CREL)],'bloque clase k n neg signo_delta z p',5),flush=True)
def sea():
 ds=localds();out=[]
 for c,how in WAYS.items():
  b=series(ds,how)
  for (a,tec,tag),(q,y)in b.items():
   if tag!='directa' or len(q)<18 or a not in ['MTG+DFC','MTG','DFC','ITG','ITG-STG']:continue
   vals=contrasts(y)
   assert np.allclose(y[BASE],vals[BASE])
   out+=regul(q,vals,c,a,tec,tag)
 a=pd.concat(out,ignore_index=True)
 pri=(a.area.eq('MTG+DFC')&a.tec.eq(V3)&((a.y.eq('memoria')&a.modelo.eq('principal'))|(a.y.eq('cortical')&a.modelo.eq('lesion'))|(a.y.isin(['tau_r','braak'])&a.modelo.eq('base'))))|(a.area.isin(['ITG','ITG-STG'])&a.y.eq('tau_r')&a.modelo.eq('base')&a.tec.eq(HT))
 a['principal']=pri&a.senal.eq(CREL)&a.clase.isin(MAIN)
 assert a.principal.sum()==24
 a.loc[a.principal,'holm24']=holm(a[a.principal].p)
 t=a[a.y.eq('tau_r')&a.modelo.eq('base')&a.senal.isin([CREL,BASE,'quita_VGF'])].pivot(index=['clase','area','tec'],columns='senal',values='b').dropna()
 assert np.allclose(t[BASE],t.quita_VGF+t[CREL]/3.)
 save(a,'r6_gran_trio_sea')
 print(report(a[a.principal].nsmallest(6,'p'),'area clase y n r p holm24',5))
if __name__=='__main__':chic();external();sea()
