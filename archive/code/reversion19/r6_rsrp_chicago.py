from r6_rsrp_splice import *
from r6_nuevas_chicago import B,PRIMARY,SLOPE
from r6_tres_sea import TRIO
def chic():
 ind=tab('MIT_indice',B/'integrado')
 a=ind[ind.variable.eq(PRIMARY)&~ind.duplicada]
 assert a.sha256.is_unique and len(a)==112
 gs=set(RSET+REXTRA+RS+TRIO+['C1orf63','C1ORF63','FAM133B','FAM82A1','PR015','TTK','HSP90AB1','SRSF11','ZC3H14'])
 out=[]
 for p in a.itertuples():
  path=B/p.archivo;assert digest(path)==p.sha256
  d=pd.read_csv(path,encoding='utf-8-sig',keep_default_na=False,na_values=['','NA','NaN'],usecols=lambda c:not c.startswith('Unnamed:'))
  assert d.cluster_id.nunique()==1 and d.coef.nunique()==1 and d.gene.is_unique
  d['lugar']=d.p_val.abs().rank(method='min')
  d['q_propia']=bh(d.p_val.fillna(1))
  w=d[d.gene.isin(gs)].copy()
  w=w.rename(columns={'p_adj.glb':'q_original','p_adj.loc':'q_local','p_val':'p','gene':'gen','cluster_id':'subclase'})
  out.append(w.assign(total=len(d),hash=p.sha256,url=p.url,grupo=p.coleccion))
 d=pd.concat(out,ignore_index=True)
 mask=d.subclase.str.contains('L2-3 CBLN2')&d.coef.eq(SLOPE)
 ix=mask&d.gen.isin(RSET)
 assert ix.sum()<=8
 d.loc[ix,'holm10']=holm(np.r_[d.loc[ix,'p'].fillna(1),np.ones(10-ix.sum())])[:ix.sum()]
 d['q_global']=bh(d.p.fillna(1))
 save(d,'r6_rsrp_chicago')
 print(report(d[mask&d.gen.isin(RSET+TRIO+['NRXN1','NRXN2','RBM25'])],'gen logFC p q_original lugar holm10',7))
 print(report(d[d.gen.isin(['RSRP1','LONP1','RBM25'])&d.coef.eq(SLOPE)].nsmallest(6,'p'),'gen subclase logFC p q_original',6))
def proteins():
 import r6_prot as rp
 from razon_trayectoria import dataw
 rows=[];cov=[]
 labels=set(RSET+TRIO+RS+REXTRA+['SORCS3','GRIN2A','GRIN1','RAB3A','RPH3A','SYT1','SYP','SNAP25','DLG4','C1orf63','C1ORF63','FAM82A1'])
 def entry(k,z):
  a=z[z.columns.intersection(sorted(labels))]
  assert not a.columns.has_duplicates
  v=splicing(a)
  for g in sorted(labels):
   if g in a:v[g]=a[g]
  for extra in ['RPH3A','NRXN3','RSRP1','LONP1']:
   if extra not in a:continue
   for ref in ['NRXN1','NRXN2','RAB3A','SYP','SNAP25','SYT1','DLG4','GRIN2A','GRIN1','RBM25','LONP1','HSPA9']:
    if ref in a and ref!=extra and extra+'_'+ref not in v:v[extra+'_'+ref]=a[extra]-a[ref]
  f=rp.features(z)
  for s in ['pre6','post6']:
   if s in f:v[s]=f[s]
  for g in sorted(labels):cov.append(dict(area=k,gen=g,n=len(z),medido=int(g in a)))
  return v
 for k in rp.ALL_H:
  d,c,z,t,f=rp.prim(k)
  w=entry(k,z);lot=k not in rp.UW
  for lab in ['local','cel_sin','celula','sinapsis','amplio','externo','externo_pre']:
   if lab in c:rows+=rp.one(d,w,c[lab],k,lab,lot=lot)
  print(k,len(z),set(z)&set(RSET+RS+TRIO),flush=True)
 for num in [3,5]:
  d,z=rp.syn_data(num)
  w=entry('P2_'+str(num),z)
  cc=[g for g in rp.P2_C if g!='alta']
  mods={'basico':cc,'pre':cc+['an_pre6'],'pre_post':cc+['an_pre6','an_post6'],'lesiones':cc+['lewy','tdp','macro','micro']}
  for gr in ['alta','baja','total','int','dentro']:
   k='P2_'+str(num)+'_'+gr
   u=d[d.alta==1] if gr=='alta' else d[d.alta==0] if gr=='baja' else d
   extra={'alta':[],'baja':[],'total':['alta'],'int':['libre','alta'],'dentro':['dx']}[gr]
   for tag,a in mods.items():
    for tar in ['int'] if gr=='int' else ['cog'] if gr=='dentro' else ['cog','libre']:
     rows+=rp.one(u,w,extra+a,k,tag,tar=tar)
 a=pd.DataFrame(rows);save(cov,'r6_rsrp_prot_cobertura')
 sel=a.variable.eq('libre')&((a.area.eq('BA37')&a.modelo.eq('cel_sin'))|(a.area.eq('P2_3_alta')&a.modelo.eq('basico')))
 for names,label in [(NOBJ,'holm20'),(TRIO,'holm6')]:
  use=sel&a.senal.isin(names)
  a.loc[use,label]=holm(np.r_[a.loc[use,'p'].fillna(1.),np.ones(2*len(names)-use.sum())])[:use.sum()]
 a['q_global']=bh(a.p.fillna(1.))
 save(a,'r6_rsrp_prot')
 print(report(a[sel&a.senal.isin(NOBJ+TRIO)],'area senal n cambio p holm20 holm6',5),flush=True)
 b=dataw()
 s=b[b.gen.isin(labels)].copy();sel=s.gen.isin(TRIO)&s.modelo.eq(5)
 assert sel.sum()<=6
 s.loc[sel,'holm6']=holm(np.r_[s.loc[sel,'p'].fillna(1.),np.ones(6-sel.sum())])[:sel.sum()]
 save(s,'r6_rsrp_blsa')
 print(report(s[s.gen.isin(RSET+TRIO+['RBM25'])&s.modelo.eq(5)],'cohorte gen n5 r b p q holm6',5))
if __name__=='__main__':chic();proteins()
