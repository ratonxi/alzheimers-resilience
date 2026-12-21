from hurst_espejo import *
# Date-locked primary clinical contrast conditional on the tube interpretation.
def profile():
 check=tab('hurst_umbral')
 assert check.query("norma=='mediana_sinGIS' and ajuste=='sin'").pruebas.item()==4
 d0,m,p,Y,V,G,core=design()
 d=keymap(d0,'tubo')
 a=anchors()
 for k in ['N1a','N1ox','N2','N3','APP6','APP17','AB','TauSeg']:
  d[k]=a[k]
 d['N2N1']=d.N2-d.N1a
 d['N2N1ox']=d.N2-d.N1ox
 d['N3N1']=d.N3-d.N1a
 d['N2N3']=d.N2-d.N3
 with np.errstate(invalid='ignore'):
  d['N1media']=np.logaddexp2(d.N1a,d.N1ox)
 d['N2media']=d.N2-d.N1media
 d['N1ox_vs']=d.N1ox-d.N1a
 for key in ['N2N1','N1a','N2','AB','TauSeg']:
  assert d.loc[d.alta,key].notna().all()
 # Use log normalized 19 with sample medians. Reference subtraction cancels within-batch contrasts.
 u,r=signals(G.loc[d.uso],m)
 d=d.join(u)
 for k in ['N1a','N1ox','N2','N3','AB','APP6','APP17','TauSeg','N1media']:
  ref=d[d.ref].set_index('lote')[k]
  assert ref.index.is_unique
  # pre-synaptic markers from normalized proteins, offset in peptide scale checked within-plex.
  delta=d[k]-d.med
  q=delta.loc[d.ref].copy();q.index=d[d.ref].lote
  d[k+'_gis']=delta-d.lote.map(q)
  d[k+'_PRE']=d[k+'_gis']-d.PRE
 u,v=signals(G.loc[d.uso],m,'todo')
 d['PRE_todo']=u.PRE;d['R_todo']=d.NRN1-u.PRE
 for j,gen in enumerate(['A0A087X2E3','A0A087WW96'],1):
  u,v=signals(G.loc[d.uso],m,gen)
  d['R_var'+str(j)]=d.NRN1-u.PRE
 d['slot']=d.tag.str[:3]
 d['control_tag']=((d.zona.eq('BA37')&d.tipo.eq('C'))|(d.zona.eq('BA6')&d.tipo.eq('N'))).astype(float)
 return d
def pairs(d):
 a=d[d.alta&d.zona.eq('BA37')].set_index('persona')
 b=d[d.alta&d.zona.eq('BA6')].set_index('persona')
 key=a.index.intersection(b.index)
 a=a.loc[key].copy();b=b.loc[key].copy()
 assert len(key)==88 and (a.lote==b.lote).all() and (a.libre==b.libre).all()
 fields=a.select_dtypes(include=np.number).columns.intersection(b.columns)
 v=a.copy()
 v[fields]=a[fields]-b[fields]
 for j in ['libre','edad']:v[j]=a[j]
 v['slot_igual']=a.slot.eq(b.slot).astype(float)
 v['control_tag']=a.control_tag*b.control_tag
 v['area']='BA37-BA6'
 return a,b,v
def fit_plex(a,keys):
 y=a[keys].to_numpy(dtype=float)
 w=covars(a,['lote']);r=run_matrix(y,a.libre.to_numpy(),w)
 r.index=keys
 assert np.isfinite(r.p).all()
 return r
def perms(a,keys,seed=50261219,B=249999):
 # Pairs are kept together across regions. Mixed plexes only, exact sizes in each stratum.
 rng=np.random.default_rng(seed)
 g=a.libre.to_numpy(dtype=float);y=a[keys].to_numpy(dtype=float)
 k=[np.flatnonzero(a.lote.eq(q)) for q in sorted(a.lote.unique())]
 choices=[];obs=np.zeros(len(keys));tv=0.
 U=np.zeros((B,len(keys)))
 for inds in k:
  length=len(inds);s=int(g[inds].sum());assert 0<s<length
  x=y[inds]-y[inds].mean(axis=0)
  obs+=g[inds]@x
  vals=x[np.array(list(combinations(range(length),s)))].sum(axis=1)
  U+=vals[rng.integers(len(vals),size=B)]
  choices.append(len(vals));tv+=s*(length-s)/length
 N=1
 for z in choices:N*=z
 t=(1+(abs(U)>=abs(obs)-1.e-10).sum(axis=0))/(B+1)
 return obs/tv,t,N
def routine(r,key):
 return dict(b=r.b,se=r.se,li=r.li,ls=r.ls,r=r.r,p=r.p,**scale(r,np.log(2)),mejora=r.mejora,mismo=r.mismos)
def lote_jack(z,y):
 b=[];unit=[]
 for q,t in z.groupby('lote'):
  u=z.loc[z.lote.ne(q)]
  r=fit_plex(u,[y]).iloc[0].b
  v=t.groupby('libre')[y].mean()
  b.append(r);unit.append(v[1.]-v[0.])
 k=len(b);se=np.sqrt((k-1)/k*np.sum((np.array(b)-np.mean(b))**2))
 return dict(lote_min=min(b),lote_max=max(b),lote_se=se,lotes=k,lotes_pos=int((np.array(unit)>0).sum()))
def compare():
 d=profile()
 a,b,delta=pairs(d)
 keys=['N2N1','NRN1','PRE','R_PRE','R_AMPA','AMPA','N1a','N2','AB','TauSeg','R_var1','R_var2','R_todo','N1a_PRE','N2_PRE']
 keys+=[k for k in ['R_TIS','R_VES','R_CONTACT','R_NPTX','R_POST','N2media','N2N1ox','N2N3','N3N1','N1ox_vs'] if k in a]
 results=[];summ=[]
 primary=['N2N1','R_PRE']
 for k,df in [('BA37',a),('BA6',b),('BA37-BA6',delta)]:
  z=mix(df)
  assert len(z)==72 and z.lote.nunique()==19 and z.libre.sum()==42
  full=[name for name in keys if z[name].notna().all() and z[name].std()>1.e-8]
  rr=fit_plex(z,full)
  r,t,N=perms(z,full)
  assert np.allclose(rr.b,r)
  for i,key in enumerate(full):
   q=rr.loc[key]
   o=dict(region=k,senal=key,n=len(z),n1=int(z.libre.sum()),n0=int(len(z)-z.libre.sum()),**routine(q,key),
     p_mc=t[i],total_posibles=N,n_mc=249999,lotes=z.lote.nunique())
   if key in primary+['NRN1','PRE','R_AMPA','N1a','N2','N1a_PRE','N2_PRE']:
    check=z[[key,'libre']].join(pd.get_dummies(z.lote,drop_first=True,dtype=float))
    record=regress(check,'libre',key,list(check.columns[2:]))
    assert np.allclose([q.b,q.se,q.p],[record[i] for i in ['b','se','p']])
    o.update(lote_jack(z,key))
    jse=stats.t.ppf(.975,o['lotes']-1)*o['lote_se']
    o.update(lote_li=q.b-jse,lote_ls=q.b+jse)
   results.append(o)
  for key in sorted(set(keys)-set(full)):
   m=mix(z.dropna(subset=[key]))
   summ.append(dict(region=k,senal=key,datos=z[key].notna().sum(),disponibles=len(m),lotes=m.lote.nunique()))
   if len(m)<20:continue
   if m[key].std()<1.e-9:continue
   q=fit_plex(m,[key]).iloc[0]
   results.append(dict(region=k,senal=key,n=len(m),n1=int(m.libre.sum()),n0=int(len(m)-m.libre.sum()),**routine(q,key),lotes=m.lote.nunique()))
 u=pd.DataFrame(results)
 q=u[u.region.eq('BA37')&u.senal.isin(primary)].copy()
 assert len(q)==2
 q['holm_mc']=holm(q.p_mc);q['holm_hc3']=holm(q.p)
 save(q,'hurst_principal');save(u,'hurst_plex')
 if summ:save(summ,'hurst_parcial')
 print(report(q,'region senal n cambio cambio_li cambio_ls r p p_mc holm_mc holm_hc3 lotes_pos',5))
 print(report(u[u.senal.isin(['NRN1','PRE','R_PRE','AMPA','R_AMPA','N2N1','N1a_PRE','N2_PRE','N1ox_vs'])],
 'region senal n cambio cambio_li cambio_ls r p_mc p lotes_pos',4))
if __name__=='__main__':compare()
