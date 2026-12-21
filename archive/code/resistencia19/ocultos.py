from aprendizaje import *
from filtros import subset
import warnings
NEUR=INH+EXC
def paired():
 p=pd.read_parquet(DATA/'pares_orden.parquet')
 a=pd.read_parquet(DATA/'pred_atac.parquet')
 adeep=pd.read_parquet(DATA/'atac_deep.parquet')
 r=pd.read_parquet(DATA/'pred_rna.parquet')
 ii=p.aidx.to_numpy();rr=p.rf.to_numpy();ok=rr>=0
 p['peakReal']=adeep.leidos.to_numpy()[ii]
 p['cA']=a.identidad.to_numpy()[ii]
 p['altaA']=a.acepta.to_numpy()[ii]
 p['Aprob']=a.prob.to_numpy()[ii];p['Araw']=a.calibrado.to_numpy()[ii]
 p['voto']=(a.par==a.impar).to_numpy()[ii]
 p['cR']=-1;p.loc[ok,'cR']=r.clase_full.to_numpy()[rr[ok]]
 p['altaR']=False;p.loc[ok,'altaR']=r.acepta_full.to_numpy()[rr[ok]]
 p['refA']=encode(p.asub);p['refR']=encode(p['rsub'])
 p['libre']=p['rsub'].isna()&~p.aok
 return p
def summarize(p):
 rows=[];cl=[];refs=[];pa=[]
 for key,m0 in [('ambas',p.rok&p.aok),('ATAC_excluido',p.rok&~p.aok),('ARN_excluido',p.aok&~p.rok),('sin_uso',~p.rok&~p.aok),('sin_etiqueta',p.libre),('ARN_sin_etiqueta',p.aok&p['rsub'].isna())]:
  for pol,mask in [('bare',p.Araw),('voto',p.altaA),('alta',p.altaA&(p.Aprob>=.99)&(p.peakReal>=5000)),('conservadora',p.altaA&(p.Aprob>=.99)&(p.peakReal>=5000)&(p.db<.1)&(p.mito<.01)&p.n.between(2000,60000))]:
   q=p[m0];v=p[m0&mask]
   known=v[v.refR>=0];st=v[v.cA==0]
   rows.append([key,pol,len(q),len(v),len(v)/len(q),v.id.nunique(),len(st),st.id.nunique(),st.peakReal.median(),st.n.median(),(v.cA<18).sum(),len(known),np.mean(known.cA==known.refR) if len(known) else np.nan])
   for t,k in enumerate(CLASSES):
    u=q[q.refR>=0] if key in ['ambas','ATAC_excluido'] else q[q.refA>=0] if key in ['ARN_excluido','ARN_sin_etiqueta'] else q.iloc[:0]
    ref='refR' if key in ['ambas','ATAC_excluido'] else 'refA'
    uu=u[mask.loc[u.index]]
    truth=(u[ref]==t).sum();calls=(uu.cA==t).sum();hit=((uu.cA==t)&(uu[ref]==t)).sum()
    cl.append([key,pol,k,len(q),int((v.cA==t).sum()),int((v.cA==t).groupby(v.id).any().sum()),truth,calls,hit,hit/calls if calls else np.nan,hit/truth if truth else np.nan])
  s=p[m0]
  for dn,group in s.groupby('id'):
   st=group[group.altaA&(group.cA==0)]
   pa.append([key,dn,len(group),group.altaA.sum(),len(st),(st.refA==0).sum(),(st.refR==0).sum(),((group.refA==0)).sum(),((group.refR==0)).sum(),st.n.median(),st.peakReal.median()])
  for j,gen in enumerate(['Sst','Pvalb','Vip']):
   hit=s.altaA&(s.cA==j)
   v=s[hit]
   refs.append([key,gen,len(v),len(v[v.rok]),len(v[v.rok&v.altaR]),len(v[v.altaR&(v.cR==j)]),len(v[v.altaR&(v.cR!=j)]),len(v[v.refR==j]),len(v[v.refA==j]),len(v[(v.refR==-1)&(v.refA==-1)])])
 s=pd.DataFrame(rows,columns=['grupo','regla','n','aceptado','cobertura','donantes','Sst','donantes_Sst','picos_Sst','UMI_Sst','neuronas','ref_R','acc_R'])
 z=pd.DataFrame(cl,columns=['grupo','regla','tipo','n','pred','dn','ref','llamadas','aciertos','vpp','sens'])
 save(s,'ocultos');save(z,'ocultos_tipos')
 save(pd.DataFrame(refs,columns=['grupo','tipo','n','rna','doble','coincide','discordante','etiqueta_R','etiqueta_A','sin_etiqueta']),'ocultos_cruce')
 save(pd.DataFrame(pa,columns=['grupo','id','n','voto','voto_Sst','voto_refA','voto_refR','refA','refR','med_UMI','med_picos']),'ocultos_donante')
 print(s[s.regla=='voto'].round(4).to_string(index=False))
 print(z[(z.regla=='voto')&(z.tipo=='Sst')].round(4).to_string(index=False))
def filter_model(p):
 # Cambiar solo el ancla, manteniendo el denominador en otros perfiles neuronales identificados.
 run=[];sens=[];detail=[]
 for label,valid in [('atlas',p.aok),('ATAC',p.altaA),('ATAC99',p.altaA&(p.Aprob>=.99)&(p.peakReal>=5000)),('ATAC_valido',p.aok&p.altaA),('ATAC_no_usado',~p.aok&p.altaA)]:
  v=p[valid].copy()
  v['type']=v.asub if label=='atlas' else np.array(CLASSES)[v.cA]
  v=v[v.type.isin(NEUR)].copy()
  v['u']=np.searchsorted([1000,2000,3000,4000,5000,6000,8000,10000,15000,20000,30000,50000,80000],v.n);v['lost']=(~v.rok).astype(int)
  for typ in NEUR:
   yes=v.type==typ
   def tab(g):return g.groupby(['id','u']).lost.agg(['sum','size'])
   t=tab(v[yes]).join(tab(v[~yes]),suffixes=('','0')).reset_index().dropna()
   t=t[t.size0>=3].copy();t['exp']=t['size']*t.sum0/t.size0
   u=t.groupby('id')[['sum','size','exp']].sum();u=u[u['size']>=10]
   dif=(u['sum']-u.exp)/u['size']
   j=v.groupby(['id','type']).size().unstack(fill_value=0)
   if typ not in j:continue
   j['N']=j.sum(axis=1)
   kk=v[v.rok].groupby(['id','type']).size().unstack(fill_value=0).reindex(index=j.index,columns=j.columns,fill_value=0)
   kk['N']=kk.drop(columns='N').sum(axis=1)
   ids2=j.index[(j[typ]>=10)&(j.N-j[typ]>=10)]
   raw=1.-kk[typ]/j[typ];other=1.-(kk.N-kk[typ])/(j.N-j[typ])
   rs=(raw-other).loc[ids2]
   run.append([label,typ,yes.sum(),v.loc[yes,'lost'].sum(),v.loc[yes,'lost'].mean(),v.loc[~yes,'lost'].mean(),len(ids2),rs.mean(),(rs>0).sum(),len(dif),dif.mean(),(dif>0).sum(),stats.wilcoxon(dif).pvalue if len(dif)>0 and (abs(dif)>1.e-10).any() else np.nan])
   if typ=='Sst':
    for dn in ids2:detail.append([label,dn,j.loc[dn,typ],j.loc[dn,'N'],raw[dn],other[dn],dif.get(dn,np.nan)])
    sel=j.index[j.N>=500]
    if len(sel)>=12:
     for kind,a in [('total',odds(j)),('RNA_aceptado',odds(kk))]:
      x=P.loc[sel,'tau_MTG'].rank(pct=True);c=P.loc[sel,AGE]
      sens.append([label,kind,*pr(x,a.loc[sel],c,True)])
 df=pd.DataFrame(run,columns=['ancla','tipo','n','fuera','fraccion','otros','personas','dif_cruda','mas','pers_aj','dif_umi','mas_aj','p'])
 save(df,'filtro_modelo');save(pd.DataFrame(detail,columns=['ancla','id','Sst','neur','p','p0','dif_umi']),'filtro_modelo_persona')
 save(pd.DataFrame(sens,columns=['ancla','conjunto','n','r','p','li','ls','beta']),'filtro_modelo_tau')
 print(df[df.tipo=='Sst'].round(4).to_string(index=False))
def main():
 p=paired();summarize(p);filter_model(p)
if __name__=='__main__':main()
