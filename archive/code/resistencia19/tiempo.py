from estadistica import *
from scipy.special import log_expit
def visits():
 v=pd.read_excel(D.parent/'hito'/'cog.xlsx')
 v=v[v.study=='ACT'].copy()
 v['id']=v['Donor ID'].map(pd.Series(P.index,index=P['Donor ID']))
 assert v.id.notna().all() and len(v)==551
 a=v.groupby('id').slope_zmem0.first().dropna()
 assert np.allclose(a,P.loc[a.index,'memoria'],atol=1e-6)
 rows=[]
 for dn,d in v.groupby('id'):
  t=d.dropna(subset=['MEM_E','age_vis']).sort_values('age_vis')
  def sl(x):
   if len(x)<2 or x.age_vis.nunique()<2:return np.nan
   return stats.linregress(x.age_vis,x.MEM_E).slope
  def robust(x):
   if len(x)<3 or x.age_vis.nunique()<2:return np.nan
   return stats.theilslopes(x.MEM_E,x.age_vis).slope
  v0=t.MEM_E.iloc[0];v1=t.MEM_E.iloc[-1];a=t.MEM_E.iloc[:2].mean();b=t.MEM_E.iloc[-2:].mean()
  time=t.age_vis.iloc[-1]-t.age_vis.iloc[0];n=len(t)
  early=sl(t.iloc[:3]) if n>=5 else np.nan;late=sl(t.iloc[-3:]) if n>=5 else np.nan
  rows.append([dn,n,time,v0,v1,a,b,b-a,v1-v0,sl(t),robust(t),sl(t.iloc[:-1]) if n>=4 else np.nan,sl(t.iloc[1:]) if n>=4 else np.nan,early,late,late-early])
 v2=pd.DataFrame(rows,columns=['id','n_mem','duracion','primera','ultima','primeras','ultimas','cambio2','cambio','lineal','robusta','menos_ultima','menos_primera','inicial3','final3','diferencia3']).set_index('id')
 u=pd.read_csv(D.parent/'hito2'/'entrada'/'personas.csv').set_index('id')
 assert u.index.is_unique and u.index.isin(P.index).all()
 for lab in ['edad','memoria','casi','neun']:
  assert np.allclose(u['neu_MTG' if lab=='neun' else lab],P.loc[u.index,lab],equal_nan=True)
 t=P.join(v2).join(u[['meses','vol_HIP','vol_MTG','vol_CTX','sa','der']])
 parts=read(R/'partes_valores_ARN.tsv');s=parts[(parts.grupo=='RNA_pred')&(parts.tipo=='Sst')].set_index('id')
 t['fraccion']=np.log(s.f);t['deteccion']=np.log(s.detection);t['prof']=np.log(s.meanumi);t['nuc']=np.log(s.den)
 for col,file in [('A','ATAC'),('R','10Xv3_1'),('espacio','densidad_capas'),('espacio_f','fraccion_capas')]:
  k=read(R/('valores_'+file+'.tsv')).set_index('id')
  t[col]=k.Sst if 'espacio' in col else log_expit(k.Sst.to_numpy()) if k.index.equals(t.index) else pd.Series(log_expit(k.Sst),index=k.index)
 t['media']=(t.R+t.A)/2;t['dif']=t.R-t.A
 t['neu']=np.log(t.neun);t['proxy']=t.fraccion+t.neu;t['proxyA']=t.A+t.neu
 for g in ['vol_MTG','vol_HIP','vol_CTX']:t[g]=np.log(t[g])
 t['l_tau']=np.log(t.tau_MTG+.01);t['l_ab']=np.log(t.ab_MTG+.01)
 return t
def tests(t):
 print('n',t.loc[ids,['memoria','lineal','meses','vol_MTG']].notna().sum().to_dict(),t.loc[ids,'n_mem'].sum(),'rho',t.loc[ids,'memoria'].corr(t.loc[ids,'lineal'],method='spearman'))
 rows=[]
 def add(label,x,y,co,ss=ids,extra=[]):
  d=t.loc[ss,list(dict.fromkeys([x,y]+co+extra))].dropna()
  if len(d)<len(co)+6:return
  r=pr(d[x],d[y],d[co],True)
  z=family(d[x],d[[y]],d[co],9999,738).iloc[0]
  rows.append([label,x,y,','.join(co),*r,z.p_perm,z.min_sin,z.max_sin])
 for x in ['fraccion','deteccion','A']:
  for y in ['memoria','primera','ultima','primeras','ultimas','cambio2','cambio','lineal','robusta','menos_ultima','menos_primera','inicial3','final3','diferencia3','meses','duracion','n_mem']:
   add('temporal',x,y,BASE)
   if y in ['lineal','robusta','ultima','ultimas','cambio2','cambio','memoria','menos_ultima','final3']:
    add('tiempo_aj',x,y,BASE+['primera','duracion','meses'])
  for y in ['memoria','casi']:
   for label,more in [('volumen',['vol_MTG','vol_CTX','der']),('hipocampo',['vol_HIP','vol_CTX','der']),('variables',['prof','nuc','l_tau','l_ab']+CO+Q+['meses','duracion']),('intervalo',['meses','duracion']),('morfologia',['neu','neu_area'])]:
    add(label+'_misma',x,y,BASE,extra=more)
    add(label,x,y,BASE+more)
   for label,mask in [('sin_graves',t.sa.eq(0)),('dos_anos',t.meses<=24),('seis_veces',t.n_mem>=6),('neu_central',t.neun.between(t.neun.quantile(.05),t.neun.quantile(.95)))]:
    add(label,x,y,BASE,ss=ids.intersection(t.index[mask]))
 for x in ['fraccion','A','R','media','dif','proxy','proxyA','neu','espacio','espacio_f']:
  for y in ['memoria','casi']:
   add('modalidad',x,y,BASE);add('modalidad_q',x,y,BASE+Q)
   if x=='R':add('modalidad_ancla',x,y,BASE+['A'])
   if x=='A':add('modalidad_ancla',x,y,BASE+['R'])
   if x=='media':add('modalidad_ancla',x,y,BASE+['dif'])
   if x=='dif':add('modalidad_ancla',x,y,BASE+['media'])
  if x not in ['espacio','espacio_f']:
   add('validar',x,'espacio',[],ss=t.index)
   add('validar',x,'espacio_f',[],ss=t.index)
   add('validar',x,'tau_MTG',AGE,ss=t.index)
 z=pd.DataFrame(rows,columns=['grupo','x','y','co','n','r','p','li','ls','beta','p_perm','min','max'])
 z['q']=bh(z.p_perm)
 save(z,'tiempo')
 print(z[(z.x=='fraccion')&((z.grupo=='temporal')|(z.y=='memoria'))][['grupo','y','n','r','li','ls','p_perm','q']].round(4).to_string(index=False))
 print(z[(z.grupo.isin(['modalidad','modalidad_ancla']))&(z.y=='memoria')][['grupo','x','n','r','li','ls','p_perm','q']].round(4).to_string(index=False))
def contrasts(t):
 out=[]
 for label,x1,y1,x2,y2,co in [('ARN_ATAC','R','memoria','A','memoria',BASE),('ARN_ATAC_CASI','R','casi','A','casi',BASE),('temprano_tardio','fraccion','inicial3','fraccion','final3',BASE),('f_deteccion','fraccion','memoria','deteccion','memoria',BASE),('f_deteccion_CASI','fraccion','casi','deteccion','casi',BASE),('memoria_ejecutiva','fraccion','memoria','fraccion','ejecutiva',BASE),('memoria_espacial','fraccion','memoria','fraccion','espacial',BASE),('memoria_lenguaje','fraccion','memoria','fraccion','lenguaje',BASE)]:
  g=t.loc[ids].dropna(subset=[x1,x2,y1,y2]+co)
  n=len(g);ix=np.vstack([np.arange(n)[None,:],np.random.default_rng(763).integers(n,size=(5999,n))])
  Y=g[[x1,y1,x2,y2]].to_numpy()[ix];X=design(g[co])[ix];res=unorm(Y-X@(np.linalg.pinv(X)@Y),1)
  a=(res[:,:,0]*res[:,:,1]).sum(axis=1);b=(res[:,:,2]*res[:,:,3]).sum(axis=1);d=a-b
  out.append([label,n,a[0],b[0],d[0],*np.quantile(d[1:],[.025,.975])])
 z=pd.DataFrame(out,columns=['contraste','n','r1','r2','dif','li','ls']);save(z,'tiempo_contrastes')
 print(z.round(4).to_string(index=False))
if __name__=='__main__':
 t=visits();tests(t);contrasts(t)
