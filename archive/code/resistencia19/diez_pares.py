from diez_resumen import *
import ajuste_sage
def fe(data,key,xname,outcomes,covs):
 k=[xname]+covs
 q=data[['id','region']+k+outcomes].dropna().reset_index(drop=True)
 q=q[q.groupby('id').id.transform('size')>=2].reset_index(drop=True)
 R0=q.region.nunique()
 if R0<2 or q.id.nunique()<10:return []
 assert not q.duplicated(['region','id']).any()
 X=pd.concat([q[k],pd.get_dummies(q.region,dtype=float,drop_first=True),q[outcomes]],axis=1)
 U=X-X.groupby(q.id).transform('mean')
 Y=U.to_numpy();ix=q.groupby('id').indices;N=len(ix);ld=Y.shape[1]-len(outcomes)
 groups=np.stack([Y[j].T@Y[j] for j in ix.values()])
 rng=np.random.default_rng(2160)
 W=np.r_[np.ones((1,N)),rng.multinomial(N,np.full(N,1/N),9999)]
 terms=(W@groups.reshape(N,-1)).reshape(len(W),*groups.shape[1:])
 betas=np.linalg.pinv(terms[:,:ld,:ld],hermitian=True)@terms[:,:ld,ld:]
 b=betas[:,0,:]
 check=np.column_stack([X.iloc[:,:ld].to_numpy(),pd.get_dummies(q.id,dtype=float)])
 beta=np.linalg.lstsq(check,X[outcomes].to_numpy(),rcond=None)[0]
 assert np.allclose(beta[0],b[0],atol=1.e-7)
 lo,hi=np.quantile(b[1:],[.025,.975],axis=0)
 # Contraste bilateral del producto de residuos con inversión del signo por persona.
 y=Y[:,ld:];x=Y[:,0];Z=Y[:,1:ld];x=x-Z@(np.linalg.pinv(Z)@x);y=y-Z@(np.linalg.pinv(Z)@y)
 contrib=np.stack([x[z]@y[z] for z in ix.values()])
 c=unorm(contrib);obs=np.abs(c.sum(axis=0))
 null=np.abs(rng.choice([-1.,1.],size=(29999,N))@c)
 p=(1+(null>=obs-1.e-10).sum(axis=0))/30000
 ma=(1+(null.max(axis=1)[:,None]>=obs-1.e-10).sum(axis=0))/30000
 r=unorm(x)@unorm(y)
 # Diferencia logarítmica por duplicar AT8+0,01 solo para el modelo de ARN.
 counts=q.groupby('id').size();nfull=int((counts==R0).sum())
 return [[key,'+'.join(sorted(q.region.unique())),xname,','.join(covs) or 'base',v,N,len(q),nfull,r[j],b[0,j],lo[j],hi[j],p[j],ma[j]] for j,v in enumerate(outcomes)]
def rna(t):
 base=['fraccion','deteccion','SSTpm']
 out=[]
 for label,g in [('31',t[t.grupo=='31']),('HT',t[t.grupo=='HT']),('multi',t[t.grupo=='multi']),('main',t[t.main])]:
  g=g[g.ok&g.lg_t.notna()]
  for cov in [[],['lg_prof','mito','dbl'],['lg_a']]:
   out+=fe(g,label,'lg_t',base,cov)
   if label=='31':out+=fe(g[g.groupby('id').id.transform('size')==3],'31_completos','lg_t',base,cov)
  if label=='31':
   for drop in g.region.unique():
    out+=fe(g[g.region!=drop],label+'_sin_'+drop,'lg_t',base,[])
 return out
def chrom(t,modo='excluir'):
 a=ajuste_sage.grupos(modo)
 a=a[a.n>=20].copy()
 a['grupo']=a.method.map({'10xATAC_v1.1':'solo','10xMulti':'multi'})
 b=t[t.ok&t.main][['region','id','deteccion','SSTpm','lg_prof','fraccion','method']].rename(columns={'method':'rna_method'})
 a=a.merge(b,how='left',on=['region','id'],validate='m:1')
 a['casi']=a.id.map(P.loc[S,'casi'])
 out=[];rows=[]
 for label,z in a.groupby('grupo'):
  for x in ['logT','deteccion']:
   for cov in [[],['logP'] if x=='logT' else ['logP','lg_prof']]:
    out+=fe(z,'ATAC_'+label,x,['atac','prom','anyS'],cov)
  for reg,u in z.groupby('region'):
   v=u.set_index('id')
   for role,key,cov in [('tau','logT',AGE),('ARN','deteccion',AGE),('casi','casi',BASE),('calidad','logT',AGE+Q),('fraccion','fraccion',AGE)]:
    y=v[key].rank(pct=True) if key=='logT' else v[key]
    w=P.loc[v.index,cov]
    if (y.notna()&w.notna().all(axis=1)).sum()<12:continue
    tmp=family(y,v[['atac','prom','anyS']],w,9999,634)
    tmp['metodo']=label;tmp['region']=reg;tmp['contraste']=role;tmp['rna']=v.rna_method.dropna().iloc[0] if v.rna_method.notna().any() else None
    rows.append(tmp)
 f=pd.concat(rows);f['q_global']=bh(f.p_perm)
 f['q_pregunta']=f.groupby('contraste').p_perm.transform(bh)
 save(f,'diez_cromatina'+ajuste_sage.suffix(modo))
 print(f[(f.tipo=='atac')&f.contraste.isin(['tau','ARN'])][['metodo','region','contraste','n','r','inf','sup','p_perm','q_pregunta']].round(4).to_string(index=False))
 return out
def main(modo='excluir'):
 t=pd.read_parquet(DATA/'diez_resumen.parquet')
 rows=rna(t)+chrom(t,modo)
 z=pd.DataFrame(rows,columns=['origen','regiones','x','control','y','n','observaciones','completos','r_dentro','b','li','ls','p','pmax'])
 z['q']=bh(z.p);save(z,'diez_pares'+ajuste_sage.suffix(modo))
 print(z[z.y.isin(['deteccion','atac'])][['origen','x','control','y','n','observaciones','completos','r_dentro','b','li','ls','p','pmax']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':main()
