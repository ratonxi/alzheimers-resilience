from tiempo import visits
from estadistica import *
from programas import INH,EXC
from vgf_humano import linear,zscore,fields
def vectors(a):
 g=a.groupby(['id','sub'],observed=True).size().unstack(fill_value=0)
 g['E']=g[EXC].sum(axis=1);g['I']=g[INH].sum(axis=1);g['N']=g.E+g.I
 h=pd.DataFrame(index=g.index);h['n']=g.N;h['k']=g.Sst
 h['f']=np.log((g.Sst+.5)/(g.N+1));h['logit']=odds(g);h['dentro_inh']=odds(g,'Sst','I')
 h['vs_Pvalb']=np.log((g.Sst+.5)/(g.Pvalb+.5));h['vs_exc']=np.log((g.Sst+.5)/(g.E+.5))
 h['inhibidoras']=np.log((g.I+.5)/(g.N+1))
 h['nuc']=np.log(g.N);h['librerias']=a.groupby('id').lib.nunique()
 for k in ['n','g','db','mito','peaks','frag']:
  if k not in a:continue
  t=a.groupby('id')[k].median()
  if t.count()>=10 and t.std()>1.e-10:h['tec_'+k]=np.log1p(t.clip(lower=0)) if k not in ['db','mito'] else t
 return h
def held(y,M,C):
 H,_=proj(C);u=H@y;X=H@M;u2=np.sum(X*X,axis=0)
 delta=(X.T@u)/u2
 r=unorm(X).T@unorm(u)
 resid=u[:,None]-X*delta
 diag=np.diag(H)[:,None]-X**2/u2
 e=np.sqrt(((resid/diag)**2).mean(axis=0))
 b=np.sqrt(np.mean((u/np.diag(H))**2))
 return r,100*(1-e/b)
def median(t):return [*np.quantile(t,[.025,.5,.975])]
def corr_2d(a,b):
 z=a-a.mean(axis=0);w=b-b.mean(axis=0)
 return np.sum(unorm(z)*unorm(w),axis=0)
def by_counts(t,Hs,Y):
 rng=np.random.default_rng(5500);K=4999
 s=Hs['RNA'].loc[ids];a=Hs['ATAC'].loc[ids];m=np.minimum(s.n,a.n).to_numpy()[:,None]
 out=[];prec=[];paired=[]
 y=t.loc[ids,'memoria'].to_numpy();C=t.loc[ids,BASE].to_numpy()
 def extract(x,nn):
  k=x.k.to_numpy()[:,None];n=x.n.to_numpy()[:,None]
  r=rng.hypergeometric(k,n-k,nn,size=(len(x),K))
  return np.log((r+.5)/(nn+1.)),np.log((k-r+.5)/(n-nn+1.))
 for kind,c in [('RNA',s),('ATAC',a)]:
  F,_=extract(c,m)
  A,B=extract(c,c.n.to_numpy()[:,None]//2);H,_=proj(C)
  corr=corr_2d(A,B);part=corr_2d(H@A,H@B)
  prec.append([kind,'nucleos',len(c),K,*median(corr),*median(part)])
  L=Y[kind].query("id in @ids").copy()
  q=L.assign(ss=L['sub'].eq('Sst')).groupby(['id','lib'],observed=True).ss.agg(['size','sum']).reset_index()
  q=q[q['size']>=100];q=q[q.groupby('id')['size'].transform('size')>=2]
  Q=q.groupby('id')['size'].sum()
  if len(Q)>5:
   V=[];W=[]
   for dn,w in q.groupby('id'):
    p=rng.random((K,len(w))).argsort(axis=1)<len(w)//2
    cnt=p@w['size'].to_numpy(float);n1=p@w['sum'].to_numpy(float)
    V.append(np.log((n1+.5)/(cnt+1.)))
    W.append(np.log((w['sum'].sum()-n1+.5)/(w['size'].sum()-cnt+1.)))
   A=np.stack(V);B=np.stack(W);rr=corr_2d(A,B);H1,df=proj(t.loc[Q.index,BASE])
   cond=median(corr_2d(H1@A,H1@B)) if df>=5 else [np.nan]*3
   prec.append([kind,'bibliotecas',len(Q),K,*median(rr),*cond])
  r0,b0=held(y,c.f.to_numpy()[:,None],C)
  rr,bb=held(y,F,C)
  assert np.isclose(r0[0],pr(c.f,y,C))
  out.append([kind,len(c),K,c.n.sum(),m.sum(),int(m.min()),r0.item(),*median(rr),b0.item(),*median(bb)])
  paired.append((rr,bb))
 delta=[]
 for j,metric in enumerate(['r','mejora']):
  diff=paired[0][j]-paired[1][j]
  delta.append([metric,len(c),K,*median(diff),(diff>0).mean()])
 a=pd.DataFrame(out,columns='fuente n repeticiones neuronas comunes minimo r r_025 r_med r_975 mejora m_025 m_med m_975'.split())
 b=pd.DataFrame(prec,columns='fuente division n repeticiones r_025 r_med r_975 parcial_025 parcial_med parcial_975'.split())
 g=pd.DataFrame(delta,columns='medida n repeticiones li mediana ls positivo'.split())
 save(a,'precision_recuento');save(b,'precision_mitades');save(g,'precision_diferencia')
 print(a.round(3).to_string(index=False),b.round(3).to_string(index=False),g.round(3).to_string(index=False),sep='\n',flush=True)
def main():
 t=visits()
 a=pd.read_parquet(DATA/'atac_orden.parquet');s=pd.read_parquet(DATA/'rna_final.parquet')
 def chosen(d):return d[(~d.multi)&d.ok&d['sub'].isin(INH+EXC)].copy()
 data={'RNA':chosen(s),'ATAC':chosen(a)}
 H={k:vectors(v) for k,v in data.items()}
 for mod,cn in [('RNA','R'),('ATAC','A')]:assert np.allclose(t.loc[ids,cn],H[mod].loc[ids,'f'])
 by_counts(t,H,data)
 out=[]
 def add(q,source,name,x,adj,variables):
  for target in ['memoria','casi']:
   v=q[[target]+variables].join(x.rename('_signal')).dropna()
   if len(v)<len(variables)+6 or v._signal.nunique()<2:continue
   co=v[variables]
   xx=v._signal.to_numpy()
   if np.std(proj(co)[0]@xx)<1.e-8:continue
   u=linear(zscore(xx),v[target].to_numpy(),co)
   per=family(v[target],v[['_signal']],co,4999,2180).p_perm.iloc[0]
   out.append([source,name,adj,target,*u,per])
 for assay,h in H.items():
  g=t.loc[ids];other='R' if assay=='ATAC' else 'A'
  for k in h.columns[2:]:
   add(g,assay,k,h[k],'base',BASE)
   if k in ['f','dentro_inh','inhibidoras']:
    add(g,assay,k,h[k],'otra_modalidad',BASE+[other])
    add(g,assay,k,h[k],'calidad',BASE+Q)
  extra=[k for k in h if k in ['nuc','librerias','tec_db','tec_mito','tec_n','tec_peaks'] and h.loc[g.index,k].nunique()>1]
  add(g.join(h[extra],rsuffix='_tmp'),assay,'f',h.f,'tecnico',BASE+[k+'_tmp' if k in g.columns else k for k in extra])
 p=pd.read_parquet(DATA/'pred_rna.parquet')
 for method in ['full','low1000','low2000','low4000','low8000','sin15']:
  tmp=s.loc[(~s.multi)&p['acepta_'+method]&p['clase_'+method].between(0,17),['id']].copy()
  tmp['ss']=p.loc[tmp.index,'clase_'+method]==0
  z=tmp.groupby('id').ss.agg(['sum','size'])
  add(t.loc[ids],'red',method,np.log((z['sum']+.5)/(z['size']+1)),'base',BASE)
 pair=pd.read_parquet(DATA/'pares_orden.parquet')
 w=pair[pair.aok&pair.asub.isin(INH+EXC)]
 vv=w.assign(ss=w.asub=='Sst',kept=w.rok,ss_arn=(w.asub=='Sst')&w.rok)
 v=vv.groupby('id').agg(sst=('ss','sum'),n=('ss','size'),ss_r=('ss_arn','sum'),n_r=('kept','sum'))
 v['multi_antes']=np.log((v.sst+.5)/(v.n-v.sst+.5))
 v['multi_despues']=np.log((v.ss_r+.5)/(v.n_r-v.ss_r+.5))
 v['retencion']=np.log((v.ss_r+.5)/(v.sst+.5))-np.log((v.n_r-v.ss_r+.5)/(v.n-v.sst+.5))
 assert np.allclose(v.multi_despues-v.multi_antes,v.retencion)
 v['RNA_aparte']=H['RNA'].logit;v['ATAC_aparte']=H['ATAC'].logit
 g=t.loc[ids.intersection(v.index)]
 for key in ['multi_antes','multi_despues','retencion','RNA_aparte','ATAC_aparte']:add(g,'multioma',key,v[key],'base',BASE)
 z=pd.DataFrame(out,columns=['fuente','variable','ajuste','resultado']+fields+['p_perm'])
 z['q']=bh(z.p_perm)
 save(z,'precision_asociaciones')
 print(z.query("resultado=='memoria' and ajuste=='base' and fuente in ['red','multioma']")[['variable','n','r','p_perm','q']].round(4).to_string(index=False))
if __name__=='__main__':main()
