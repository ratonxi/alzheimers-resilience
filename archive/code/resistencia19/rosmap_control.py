from rosmap_sst import *
def main():
 t,tx,pubcorr,assoc,cm=source()
 # Mantener únicamente subpoblaciones que además se incluyen en las regresiones de la réplica publicada.
 used=set(assoc.loc[assoc.cohort.eq('replication')&assoc.trait.eq(Y),'state'])
 assert set(SST)&used==set(SST[1:])
 rows=[];co=[]
 for label,names in [('todas',SST),('restringidas',SST[1:])]:
  for key,f in t.items():
   a=f.dropna(subset=B+[Y]).copy()
   a['sst_suma']=a[names].sum(axis=1)
   assert a.sst_suma.min()>0
   for mode,cols in [('lesiones',B),('calidad',B+Q[key])]:
    c=a.dropna(subset=cols)
    v=single(c,np.log(c.sst_suma),cols)
    rows.append(dict(fuente=key,seleccion=label,modelo=mode,**v))
  aa=t['nucleos'].loc[tx.index,names].sum(axis=1)
  bb=tx[names].sum(axis=1)
  h=stats.pearsonr(aa,bb);ci=h.confidence_interval()
  co.append([label,len(aa),h.statistic,ci.low,ci.high,stats.spearmanr(aa,bb).statistic])
 z=pd.DataFrame(rows);z['q']=stats.false_discovery_control(z.p.to_numpy())
 out(z,'recorte')
 v=pd.DataFrame(co,columns='seleccion n r li ls rho'.split())
 out(v,'recorte_r')
 print(z[['fuente','seleccion','modelo','n','r','p','mejora']].round(5).to_string(index=False),v.round(3).to_string(index=False),sep='\n')
if __name__=='__main__':main()
