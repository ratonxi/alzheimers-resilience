from aprendizaje import *
from extraer import getx
from scipy.special import gammaln
markers={'Sst':'SST','Pvalb':'PVALB','Vip':'VIP','Lamp5':'LAMP5','Sncg':'SNCG','Pax6':'PAX6','Lamp5 Lhx6':'LHX6','Sst Chodl':'CHODL','L2/3 IT':'CUX2','L4 IT':'RORB','L6 CT':'TLE4','L6 IT Car3':'CAR3','L5 ET':'FEZF2'}
def rare(total,k,m):
 total=total.astype(float);k=k.astype(float)
 ans=np.full(len(k),np.nan);sel=total>=m
 ans[sel]=1;ans[(k==0)&sel]=0
 g=sel&(k>0)&(total-k>=m)
 n=total[g];a=k[g]
 ans[g]=-np.expm1(gammaln(n-a+1)-gammaln(n-a-m+1)-gammaln(n+1)+gammaln(n-m+1))
 if sel.any():assert np.nanmin(ans)>-1.e-6 and np.nanmax(ans)<=1+1.e-6
 return ans
def raw():
 path=DATA/'directos.parquet'
 if not path.exists():
  panel=read(R/'panel.tsv');sel=panel[panel.simbolo.isin(MARKERS+['GRIA1','GRIA2','NTRK2'])]
  print('faltan',set(markers.values())-set(sel.simbolo))
  x=getx();mat=x[:,sel.orden.to_numpy()].toarray()
  z=pd.DataFrame(mat,columns=sel.simbolo)
  z.to_parquet(path,index=False)
 return pd.read_parquet(path)
def build(atype=False):
 r=pd.read_parquet(DATA/'rna_final.parquet')
 pred=pd.read_parquet(DATA/'pred_rna.parquet')
 r['pred']=pred.clase_full;r['accept']=pred.acepta_full;r['conf']=pred.prob_full;r['truth']=encode(r['sub'])
 if atype:
  p=pd.read_parquet(DATA/'pares_orden.parquet')
  a=pd.read_parquet(DATA/'pred_atac.parquet')
  i=p[p.rok]
  assert np.array_equal(r.id.to_numpy()[i.rf],i.id)
  r['apred']=-1;r.loc[i.rf,'apred']=a.identidad.to_numpy()[i.aidx]
  r['aaccept']=False;r.loc[i.rf,'aaccept']=a.acepta.to_numpy()[i.aidx]
  r['aok']=False;r.loc[i.rf,'aok']=i.aok.to_numpy()
 return r
def stats(t):
 out=[]
 params=['lnCPM','detect','detect4000','aj_dentro','mediana_UMI','conf','error','noasig']
 for (mod,typ),z in t.groupby(['grupo','tipo']):
  z=z.set_index('id');z=z[z.n>=20].copy()
  for test,co in [('tau',AGE),('tau_calidad',AGE+Q),('tau_profundidad',AGE+Q),('casi',BASE),('casi_calidad',BASE+Q)]:
   ii=z.index.intersection(ids) if 'casi' in test else z.index
   c=P.loc[ii,co].copy();x=P.loc[ii,'casi'] if 'casi' in test else P.loc[ii,'tau_MTG'].rank(pct=True)
   if test=='tau_profundidad':c['profundidad']=np.log(z.loc[ii,'mediana_UMI'])
   if len(ii)<len(c.columns)+6:continue
   for name in params:
    v=z.loc[ii,name]
    if v.count()<=len(c.columns)+4:continue
    if name=='mediana_UMI' and test=='tau_profundidad':continue
    res=pr(x,v,c,True)
    out.append([mod,typ,test,name,*res])
 f=pd.DataFrame(out,columns=['grupo','tipo','test','variable','n','r','p','inf','sup','beta'])
 f['q']=f.groupby(['grupo','test','variable']).p.transform(bh)
 f['q_total']=bh(f.p);return f
def table(r,direct,atac=False):
 out=[]
 for k,gen in markers.items():
  if gen not in direct.columns:continue
  j=CLASSES.index(k)
  if atac:groups={'ATAC_pred':r.aaccept&(r.apred==j),'ambas_pred':r.accept&r.aaccept&(r.apred==j)&(r.pred==j)}
  else:groups={'RNA_pred':r.accept&(r.pred==j)&~r.multi,'RNA_atlas':(r.truth==j)&~r.multi,'multi_pred':r.accept&(r.pred==j)&r.multi}
  for label,sel in groups.items():
   if not sel.any():continue
   tmp=r[sel].copy()
   tmp['counts']=direct.loc[tmp.index,gen].to_numpy(dtype=float)
   tmp['detect']=(tmp.counts>0).astype(float)
   tmp['rare']=rare(tmp.n.to_numpy(),tmp.counts.to_numpy(),4000)
   tmp['error']=tmp.pred!=tmp.truth;tmp['noasig']=~tmp.accept
   if atac:tmp['error']=tmp.apred!=tmp.truth
   # Cómo cambia el marcador tras quitar la diferencia media de cada subtipo en cada intervalo de profundidad.
   tmp['bins']=np.searchsorted([5000,7000,10000,15000,20000,30000,50000,80000],tmp.n)
   b=tmp.groupby(['sup','bins'],observed=True).rare
   tmp['within']=tmp['rare']-b.transform('mean')
   tab=tmp.groupby('id').agg(n=('counts','size'),mol=('counts','sum'),umi=('n','sum'),detect=('detect','mean'),detect4000=('rare','mean'),mediana_UMI=('n','median'),n4000=('rare','count'),aj_dentro=('within','mean'),error=('error','mean'),conf=('conf','mean'),noasig=('noasig','mean')).reset_index()
   tab['lnCPM']=np.log((tab.mol+.5)/(tab.umi+1)*1e6)
   tab.loc[tab.n4000<15,['detect4000','aj_dentro']]=np.nan
   tab['tipo']=k;tab['gen']=gen;tab['grupo']=label;out.append(tab)
 z=pd.concat(out);res=stats(z)
 tag='ATAC' if atac else 'ARN'
 save(z,'marcadores_donante_'+tag);save(res,'marcadores_estudio_'+tag)
 print(res[res.grupo.isin(['RNA_pred','ATAC_pred'])&res.tipo.isin(['Sst','Pvalb','Vip'])&(res.test=='tau')][['tipo','variable','n','r','p','q','q_total']].round(4).to_string(index=False))
def report(r,direct):
 perf=[];ref=[]
 for method,group in [('31',r[~r.multi]),('multi',r[r.multi])]:
  for dn,sub in group.groupby('id'):
   pred=sub.pred.to_numpy();truth=sub.truth.to_numpy();ac=sub.accept.to_numpy()
   for k in range(NC):
    hit=((truth==k)&(pred==k)&ac).sum();assigned=((pred==k)&ac).sum()
    perf.append([method,dn,CLASSES[k],(truth==k).sum(),assigned,hit])
  for k,gen in markers.items():
   if gen not in direct.columns:continue
   j=CLASSES.index(k)
   p=group[group.accept&(group.pred==j)];du=direct.loc[p.index,gen]
   ref.append([method,k,gen,len(p),int((p.truth==j).sum()),int((du==0).sum()),int(((du==0)&(p.truth==j)).sum()),p.n.median() if len(p) else np.nan,int((p.n>=8000).sum()),int(((du==0)&(p.n>=8000)&(p.truth==j)).sum())])
 save(pd.DataFrame(ref,columns=['metodo','tipo','gen','llamadas','aciertos','ceros','ceros_aciertos','umi_med','profundos','ceros_prof_aciertos']),'cero_marcador')
 save(pd.DataFrame(perf,columns=['metodo','id','tipo','reales','llamadas','aciertos']),'prec_donante_ARN')
if __name__=='__main__':
 direct=raw()
 if '--solo' not in sys.argv:
  at='--atac' in sys.argv;r=build(at);table(r,direct,at)
  if not at:report(r,direct)
