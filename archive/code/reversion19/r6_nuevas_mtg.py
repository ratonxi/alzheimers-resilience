from r6_nuevas import *
def vector(z,cl,g):
 if '/' in g:
  a,b=g.split('/')
  return vector(z,cl,a)-vector(z,cl,b)
 return sum(w*z[i][g] for i,w in W[cl].items())
def gene_level():
 q,x=load('297004')
 t=terms();links={(v.clase,v.gen):int(np.sign(v.z)) for v in t.itertuples()}
 rows=[]
 for mode in ['autor','alternativa','modelo','segura','consenso','autor_qc','suelta']:
  limits=[10,5,20] if mode in ['autor','alternativa','modelo'] else [10]
  for cut in limits:
   for cl,how in W.items():
    d,z,low=rowset(q,x,how,'MTG',mode,cut)
    if len(d)<12:continue
    genes=set(t.loc[t.clase.eq(cl),'gen'])
    if mode=='autor' and cut==10:genes.update(GENES)
    ratios='VGF/SCG2 SST/GAD1 NPTXR/NPTX2 GAD2/GAD1 VGF/SYP SST/NPY NPPC/VGF'.split()
    genes.update([g for c,g in SEVEN if c==cl])
    genes.update(['VGF','SST','SYTL2','NPPC','SCG2','GAD1','GAD2','SLC32A1','NPTXR','NTRK2','FAM171B','ADCY2','NRXN3','SHC3'])
    genes.update(ratios)
    for g in sorted(genes):
     available=all(a in x for a in g.split('/'))
     key=(cl,g);p102=key in links;p7=key in SEVEN
     if not available:
      if cut==10 and mode=='autor' and (p102 or p7):
       rows.append(dict(clase=cl,gen=g,modo=mode,umbral=cut,variable='dx',ajuste='principal',prevista=links.get(key,0),siete=p7,panel=p102,disponible=False,p=1.))
      continue
     e=vector(z,cl,g)
     for v,m in [('dx','principal')]+([('tau','principal')]if cut==10 and mode in ['autor','alternativa','modelo'] else [])+([('dx','PMD'),('dx','captura'),('dx','sin_profundidad'),('tau','dentro_AD'),('dx','beta')] if mode=='autor'and cut==10 and (p7 or g in ['VGF','SST','NPPC','SYTL2','VGF/SCG2','NPPC/VGF','GAD2/GAD1'])else[]):
      r=fit(d,how,e,v,m)
      if r is not None:
       rows.append(dict(clase=cl,gen=g,modo=mode,umbral=cut,variable=v,ajuste=m,prevista=links.get(key,0),siete=p7,panel=p102,disponible=True,**r))
  print(mode,len(rows),flush=True)
 a=pd.DataFrame(rows)
 a['acuerda']=a.prevista*a.b>0
 a['porcentaje']=np.expm1(a.b*np.log(2))*100
 a['principal']=a.modo.eq('autor')&a.umbral.eq(10)&a.variable.eq('dx')&a.ajuste.eq('principal')
 for k,n,col,method in [('panel',102,'q102',bh),('siete',7,'holm7',holm)]:
  u=a[a.principal&a[k]]
  assert len(u)==n and not u.duplicated(['clase','gen']).any(),(k,len(u))
  a.loc[u.index,col]=method(u.p)
 a['q_global']=bh(a.p.fillna(1))
 save(a,'r6_nuevas_mtg_genes')
 print(report(a[a.principal&(a.siete|a.q102.le(.05))],'clase gen n ad b li ls p holm7 q102 prevista acuerda',6))
 print('coinciden',int(a[a.principal&a.panel].acuerda.sum()),'de',a[a.principal&a.panel].disponible.sum())
if __name__=='__main__':gene_level()
