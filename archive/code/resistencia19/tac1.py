from chicago_control import *
def main():
 t,F,X,g=clinical()
 assert sheet(10).B.eq('GN_TAC1').sum()==0
 A=raw_panel(X,g,F);u=A['TAC1']
 assert u.shape==(102,3)
 parts=sheet(13).loc[g.index[g.eq('TAC1')],'F'].to_list()
 print('TAC1 · longitudes',list(map(len,parts)),flush=True)
 # La escala VGF/SST ya se había calculado y aquí se compara con numeradores y referencias alternativos.
 r=balances(A,np.arange(len(t)));alternatives=F.columns.difference(GR+['VGF','TAC1']).to_list()
 signal={x:r[x] for x in ['VGF','SST14','promedio','TAC1','NAPP19','sinapsis']}
 signal['promedio']=(r['SST14']+r['VGF'])/2
 for j,b in enumerate(u.T):signal['TAC1_'+str(j+1)]=zscore(b)
 signal['trio']=zscore((signal['VGF']+signal['SST14']+signal['TAC1'])/3)
 graninas={k:r[k] for k in GR};graninas['graninas']=r['graninas']
 rows=[];backs=[]
 for sm,d in systems(t):
  _,z,c=next(configs(d))
  for path,name in [('cogn_global_lv','cognicion'),('cts_mmse30_lv','MMSE'),('cognicion','estado')]:
   for k,x in signal.items():
    for ref,level in graninas.items():
     if ref!='graninas' and k not in ['promedio','TAC1']:continue
     for form in ['dif','cond','solo']:
      if form=='solo' and ref!='graninas':continue
      m=zscore(x-level if form=='dif' else x)
      C=c if form!='cond' else c.assign(referencia=level[z.index])
      if path=='cognicion':args=linear(z.cognicion,m[z.index],C)
      else:args=linear(m[z.index],z[path],C)
      rows.append([sm,name,k,ref,form,*args])
  # Controles de cuatro proteínas con al menos tres péptidos. Mismas familias de referencia para todos los subconjuntos.
  rng=np.random.default_rng(90714)
  controls=np.stack([rng.choice(len(alternatives),size=4,replace=False) for _ in range(4999)])
  V=F[alternatives].to_numpy();base=V[:,controls]
  den=zscore(np.median(base,axis=2))
  for key in ['TAC1','promedio','VGF','SST14']:
   v=signal[key];aa=den[z.index];obs=r['graninas'][z.index]
   H=proj(c)[0];y=unorm(H@z.cogn_global_lv.to_numpy())
   vals=unorm(H@(v[z.index,None]-aa)).T@y
   real=unorm(H@(v[z.index]-obs))@y
   cov0=unorm(H@aa).T@unorm(H@v[z.index])
   match=unorm(H@obs)@unorm(H@v[z.index])
   keep=np.argsort(np.abs(cov0-match))[:100]
   backs.append([sm,key,len(d),len(vals),real,np.median(vals),np.quantile(vals,.975),(vals>=real).sum(),match,cov0.max(),np.median(vals[keep]),(vals[keep]>=real).sum()])
 a=pd.DataFrame(rows,columns=['muestra','objetivo','senal','referencia','modelo']+fields)
 a['q']=bh(a.p_hc3);save(a,'tac1')
 b=pd.DataFrame(backs,columns='muestra senal n combinaciones observado mediana p975 mayores corr_indice corr_max mediana100 mayores100'.split());save(b,'tac1_controles')
 print(a.query("muestra in ['todos','alta'] and referencia=='graninas' and modelo=='dif' and objetivo=='cognicion' and senal.str.startswith('TAC1')",engine='python')[['muestra','senal','r','p_hc3','q']].round(5).to_string(index=False),flush=True)
 print(b.round(4).to_string(index=False),flush=True)
if __name__=='__main__':main()
