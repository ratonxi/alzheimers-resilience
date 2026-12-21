from estadistica import *
from ocultos import paired
from programas import *
from identidad import raw
def run():
 p=paired();b=pd.read_parquet(DATA/'separado.parquet')
 assert np.array_equal(p.aidx,b.aidx)
 p=pd.concat([p,b.drop(columns='aidx')],axis=1)
 assert p.libre.equals(p.asub.isna()&p['rsub'].isna())
 assert ((p.refA<0)&(p.refR<0)&~p.libre).sum()==48
 p['s1']=p.altaA&(p.cA==0)
 p['adn']=pd.cut(p.peakReal,[0,2500,4000,6000,8000,10000,13000,16000,20000,25000,32000,40000,50000,10000000],labels=False)
 p['arn']=np.searchsorted([500,1000,2000,4000,8000,16000,32000],p.n)
 p['ambiguo']=p.db>=.10
 rng=np.random.default_rng(12881)
 ss=[]
 for name,m in [('ninguna',p.libre),('ambas',p.aok&p.rok),('sin_ARN',p.aok&~p.rok),('sin_ATAC',~p.aok&p.rok)]:
  u=p[m&p.altaA&(p.cA<9)].copy()
  for metric in ['SST','GAD','PVALB','VIP','LHX6','SLC17A7','reserva','inhibidor']:
   u['y']=u[metric] if metric in ['reserva','inhibidor'] else u[metric]*10000./u.peakReal
   for method,more in [('persona',[]),('picos',['adn']),('picos_umi',['adn','arn']),('picos_umi_doblete',['adn','arn','ambiguo'])]:
    def comp(st):return u[u.s1==st].groupby(['id']+more).y.agg(['mean','size'])
    r=comp(True).join(comp(False).add_suffix('_0')).dropna().reset_index()
    r=r[r.size_0>=1].copy()
    r['num']=r['size']*(r['mean']-r.mean_0)
    tab=r.groupby('id')[['num','size','size_0']].sum()
    tab=tab[(tab['size']>=3)&(tab.size_0>=5)]
    if len(tab)<5:continue
    dif=tab.num/tab['size'];boot=rng.choice(dif,(3999,len(tab))).mean(axis=1)
    ss.append([name,method,metric,len(tab),int(tab['size'].sum()),u.s1.sum(),dif.mean(),*np.quantile(boot,[.025,.975]),int((dif>0).sum()),stats.wilcoxon(dif).pvalue])
 r=pd.DataFrame(ss,columns=['grupo','control','marca','n','usados','sst','diferencia','li','ls','mas','p']);r['q']=bh(r.p)
 save(r,'reservas_ajuste')
 print(r[(r.grupo=='ninguna')&(r.marca.isin(['SST','inhibidor']))].round(5).to_string(index=False),flush=True)
 g=p[p.rok&p.s1].copy();g['rna_call']=np.where(g.altaR,np.array(CLASSES)[g.cR],'sin asignacion')
 g['ref']=np.array(CLASSES)[g.refR];g['ambas']=np.where(g.aok,'ambas','fuera_ATAC')
 rn=raw().SST.to_numpy()
 g['SST_ARN']=rn[g.rf.to_numpy().astype(int)]>0
 diag=g.groupby(['ambas','rna_call']).agg(n=('id','size'),personas=('id','nunique'),refS=('refR',lambda z:(z==0).sum()),SST=('SST_ARN','mean'),reserva=('reserva','median'),db=('db','median'),picos=('peakReal','median'),nRNA=('n','median')).reset_index()
 save(diag,'discordantes')
 print(diag[diag.ambas=='ambas'].sort_values('n',ascending=False).head(6).round(3).to_string(index=False))
 y=[]
 for label,w in [('ambas',g.aok),('todas',g.rok),('confirmadas',g.reserva>=.9)]:
  h=g[w].copy();h['diferente']=(h.cR!=0)&h.altaR
  h['dudoso']=(h.cR!=0)|~h.altaR
  h['falta']=~h.SST_ARN
  t=h.groupby('id').agg(n=('id','size'),diferente=('diferente','sum'),dudoso=('dudoso','sum'),falta=('falta','sum'),med=('n','median'),pico=('peakReal','median'),db=('db','mean'))
  t=t[t.n>=20];t['dep']=np.log(t.med);t['logpeak']=np.log(t.pico)
  for method,co in [('edad_sexo',AGE),('tecnico',AGE+['dep','logpeak','db'])]:
   c=t.join(P[AGE])[co]
   for k in ['diferente','dudoso','falta']:
    v=np.log((t[k]+.5)/(t.n-t[k]+.5))
    y.append([label,method,k,*pr(P.loc[t.index,'tau_MTG'].rank(pct=True),v,c,True)])
 z=pd.DataFrame(y,columns=['base','ajuste','variable','n','r','p','li','ls','b'])
 z['q']=bh(z.p);save(z,'discordancia_tau')
 print(z[z.base=='ambas'].round(4).to_string(index=False))
if __name__=='__main__':run()
