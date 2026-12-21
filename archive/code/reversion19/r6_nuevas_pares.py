from r6_nuevas_mtg import *
from r6_nuevas_lee import rds
from r6_doble import detect
def compare():
 q,x=load('297004')
 f=[]
 for cls,g in [('conjunto','todos'),('Sst','SST'),('Sst','VGF'),('Pvalb','VGF'),('L23-IT','NRXN3'),('L23-IT','SYTL2')]:
  how=list(W.get(cls,W['I2-E']))
  for cut in [5,10,20]:
   def prepare(mode):
    d,z,l=rowset(q,x,how,'MTG',mode,cut)
    y=signals(z,l)[0]['todos'][0] if cls=='conjunto' else vector(z,cls,g)
    return d,y
   for m1,m2 in [('autor','alternativa'),('autor','modelo'),('autor','consenso'),('alternativa','modelo')]:
    a,v=prepare(m1);b,w=prepare(m2)
    ix=a.index.intersection(b.index)
    for var in ['dx','tau']:
     def test(d,u):return fit(d,how,u,var)
     res=[test(d,u) for d,u in [(a,v),(b,w),(a.loc[ix],v),(a.loc[ix],w),(b.loc[ix],v),(b.loc[ix],w)]]
     if any(s is None for s in res):continue
     first,last,aa,ab,ba,bb=[j['b']for j in res]
     comp=aa-first+last-bb
     expres=(ab-aa+bb-ba)/2
     ajuste=(ba-aa+bb-ab)/2
     assert abs(comp+expres+ajuste-(last-first))<1e-8
     f.append(dict(clase=cls,medida=g,origen=m1,destino=m2,umbral=cut,variable=var,n1=res[0]['n'],n2=res[1]['n'],comun=res[2]['n'],b1=first,b2=last,variacion=last-first,comun_1=aa,comun_2=bb,
                 cruzado_ab=ab,cruzado_ba=ba,personas=comp,expresion=expres,ajuste=ajuste,p1=res[0]['p'],p2=res[1]['p']))
 a=pd.DataFrame(f)
 save(a,'r6_nuevas_pares')
 print(report(a.query("umbral==10 and origen=='autor' and destino in ['alternativa','modelo'] and variable=='dx' and medida in ['todos','NRXN3','SST','SYTL2']"),'medida destino n1 n2 comun b1 b2 variacion personas expresion ajuste',5),flush=True)
def source297(subgenes=None):
 x,g,y=rds('297004')
 d=pd.read_parquet(P/'297004_clasificacion.parquet')
 assert np.array_equal(d.n,y.nCount_RNA)
 if subgenes is not None:
  sel=g.simbolo.isin(subgenes)
  x=x[:,sel.to_numpy()]
  g=g[sel].reset_index(drop=True)
 return x,pd.Index(g.simbolo),d
def ms(d):
 return {'NPY':d.detalle.eq('IN-SST-NPY'),'CHRNA4':d.detalle.eq('IN-SST-CHRNA4'),
         'VIP':d.detalle.eq('IN-VIP'),'LAMP5':d.detalle.eq('IN-LAMP5'),'PVALB':d.detalle.eq('IN-PVALB'),
         'L2':d.detalle.eq('EN-L2'),'L23':d.detalle.eq('EN-L2-3'),
         'Sst3':d.autor.eq(0)&d.alternativa.eq(0)&d.cl.eq(0)&d.elegible,
         'Pvalb3':d.autor.eq(1)&d.alternativa.eq(1)&d.cl.eq(1)&d.elegible,
         'Exc3':d.autor.eq(9)&d.alternativa.eq(9)&d.cl.eq(9)&d.elegible,
         'CH_VIP':d.detalle.eq('IN-SST-CHRNA4')&d.detalle_alt.str.contains('-VIP-'),
         'Sst1':d.autor.eq(0),'Sst2':d.alternativa.eq(0),'SstMod':d.elegible&d.cl.eq(0),
         'Exc1':d.autor.eq(9),'PV1':d.autor.eq(1)}
def xref():
 d=pd.read_parquet(P/'297004_clasificacion.parquet')
 cols=['detalle','detalle_alt','cl','qc']
 a=d.groupby(cols,observed=True).size().reset_index(name='nucleos')
 save(a,'r6_nuevas_identidad_cruce')
 idx=[]
 for name,m in ms(d).items():
  s=d[m].groupby(['dx','idp']).size()
  for k,h in s.groupby(level=0):
   idx.append(dict(conjunto=name,grupo=k,personas=len(h),nucleos=h.sum(),n5=h.ge(5).sum(),n10=h.ge(10).sum(),n20=h.ge(20).sum()))
 save(idx,'r6_nuevas_identidad_n')
def depth_tables():
 focus={'SST':(0,['NPY','CHRNA4','CH_VIP','Sst3','Sst1','Sst2','SstMod']),'VGF':(0,['NPY','CHRNA4','CH_VIP','Sst3','Sst1','Sst2','SstMod','Pvalb3','Exc3','PV1','Exc1']),'NRXN3':(9,['L2','L23','Exc1','Exc3']),'SYTL2':(9,['L2','L23','Exc1','Exc3']),'GAD1':(0,['Sst3','Sst1','Sst2','SstMod','NPY','CHRNA4']),'GAD2':(0,['Sst3','Sst1','Sst2','SstMod','NPY','CHRNA4']),'SLC32A1':(0,['Sst3','Sst1','Sst2','SstMod','NPY','CHRNA4']),'VIP':(0,['NPY','CHRNA4','CH_VIP','Sst3']),'NPPC':(1,['Pvalb3','PV1'])}
 x,g,m=source297(list(focus));M=ms(m);ff=[];st=[]
 for gene,(i,sets) in focus.items():
  values=x[:,g.get_loc(gene)].toarray().ravel()
  for name in sets:
   for dp in [0,1000,4000,8000]:
    mask=M[name]&m.n.ge(dp)
    u=m[mask].copy()
    u['count']=values[mask]
    u['pos']=detect(u.n,u['count'],dp)
    u['exp']=1.e6*u['count']/u.n
    ag=u.groupby('idp')
    d=ag.first()[['edad','mujer','lote','dx','pTau']].copy()
    d['total']=ag.n.sum();d['suma']=ag['count'].sum()
    d['enfermo']=d.dx.eq('AD').astype(float)
    d['nuc']=ag.size()
    d['dep'+str(i)]=np.log2(ag.n.median())
    d['presencia']=ag.pos.mean()
    d['esperanza']=ag.exp.mean()
    d['si_pos']=d.esperanza/d.presencia.replace(0,np.nan)
    d['pb']=np.log2(1.e6*(d.suma+.5)/(d.total+1.))
    for cut in [10,5,20]:
     v=d[d.nuc>=cut]
     if len(v)<10 or v.dx.nunique()<2:continue
     info=dict(grupo=name,gen=gene,prof=dp,umbral=cut)
     for y in ['presencia','esperanza','pb']:
      z=fit(v,[i],v[y],'dx')
      if z:ff.append(dict(**info,medida=y,**z))
     # Numerador medio por persona dividido por detección media por persona en el conjunto.
     # Es una identidad de totales ponderados por persona y no el promedio de medias de solo positivos.
     t=v.groupby('dx')[['presencia','esperanza']].mean()
     a,b=t.loc['AD'],t.loc['control']
     if min(a.presencia,b.presencia)<=0:continue
     pa,pb=a.presencia,b.presencia
     ea,eb=a.esperanza,b.esperanza
     ca,cb=ea/pa,eb/pb
     det=(pa-pb)*(ca+cb)/2;rest=(ca-cb)*(pa+pb)/2
     assert np.isclose(det+rest,ea-eb)
     st.append(dict(**info,n=len(v),ad=int(v.enfermo.sum()),nucleos=int(v.nuc.sum()),presencia_ad=pa,presencia_control=pb,media_ad=ea,media_control=eb,positiva_ad=ca,positiva_control=cb,
                 total=ea-eb,por_presencia=det,por_positivos=rest,log_total=np.log(ea/eb),log_presencia=np.log(pa/pb),log_positivos=np.log(ca/cb)))
 f=pd.DataFrame(ff);f['q']=bh(f.p.fillna(1))
 save(f,'r6_nuevas_deteccion');save(st,'r6_nuevas_separacion')
 print(report(f.query("grupo in ['Sst3','CHRNA4','Exc3'] and umbral==10 and gen in ['SST','VGF','NRXN3'] and (medida=='pb' and prof==0 or medida=='presencia' and prof==4000)"),'grupo gen medida n ad b li ls p q',5))
if __name__=='__main__':
 compare();xref();depth_tables()
