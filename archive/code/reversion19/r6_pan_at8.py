from r6_pan_confusion import *
from scipy.stats import rankdata
from base import st
COLS={'dens':'number of AT8 positive cells per area','area':'percent AT8 positive area','n_neu':'number of NeuN positive cells per area','n_hem':'number of Hematoxylin positive nuclei per area','pos_iba':'percent Iba1 positive area','iba_act':'number of activated Iba1 positive cells per area','pos_gfap':'percent GFAP positive area','amiloide':'percent 6e10 positive area','ast':'average AT8 positive cell area'}
@lru_cache(None)
def histo():
 r=xdata('sea-ad-quantitative-neuropathology-063026.xlsx',1)
 f=pd.DataFrame(r[1:],columns=r[0])
 z={}
 for k,c in f.groupby('brain region'):
  z[k]=remap(c.set_index('Donor ID')[list(COLS.values())].rename(columns={s:z for z,s in COLS.items()}).apply(pd.to_numeric,errors='coerce'))
 return z
def process(d,idx,method):
 u=d.loc[idx].copy();t=u.copy()
 for c in u:
  q=u[c]
  if q.notna().sum()<10 or q.std()<1e-14:t[c]=np.nan;continue
  if method=='rangos':q=q.rank()
  elif method=='raiz':q=np.sqrt(q)
  elif method=='log':
   if q.median()==0:q=np.log(q+0.1*q[q>0].median())
   else:q=np.log(q+.1*q.median())
  t[c]=(q-q.mean())/q.std()
 return t
def delta(d,y,cc):
 X=np.c_[np.ones(len(d)),st(d[cc].values.astype(float)),d[['dens','area']].to_numpy()]
 assert np.linalg.matrix_rank(X)==X.shape[1]
 a=d[y].to_numpy(float)
 pinv=np.linalg.pinv(X);coef=pinv@a;res=a-X@coef
 v=(pinv[-2]-pinv[-1])*res/(1-(X*pinv.T).sum(1))
 b=coef[-2]-coef[-1];se=np.linalg.norm(v)
 n=len(d);df=n-X.shape[1];t=stats.t.ppf(.975,df)
 p=2*stats.t.sf(abs(b/se),df)
 return dict(b=b,se=se,li=b-t*se,ls=b+t*se,p=p,n=n,omite_min=(b-v).min(),omite_max=(b-v).max())
def bootstrap(d,y,cc):
 X=st(d[cc].values.astype(float));n=len(X)
 A=np.c_[np.ones(n),X];Z=d[[y,'dens','area']].to_numpy(float)
 rng=np.random.default_rng(855155);W=rng.multinomial(n,[1/n]*n,size=9999);ans=[]
 for j in range(0,len(W),512):
  w=W[j:j+512]
  M=A.T*w[:,None,:];V=M@A
  r=(Z-A@(np.linalg.pinv(V)@(M@Z)))*np.sqrt(w[:,:,None])
  g=r/np.linalg.norm(r,axis=1,keepdims=True)
  c=g[:,:,0]
  dif=(c*(g[:,:,1]-g[:,:,2])).sum(1)
  dif[np.linalg.matrix_rank(V)<A.shape[1]]=np.nan;ans.append(dif)
 o=np.concatenate(ans)
 return dict(B=np.isfinite(o).sum(),li_b=np.nanquantile(o,.025),ls_b=np.nanquantile(o,.975))
def fit(q,h,cc,y,kw,boot):
 d=q.join(h)
 cc=[g for g in dict.fromkeys(cc) if d[g].std()>1e-10]
 d=d.dropna(subset=['dens','area']+cc+[y]).copy()
 if len(d)<len(cc)+11 or min(d.dens.std(),d.area.std())<1.e-9:return [],[]
 for g in ['dens','area']:d[g]=(d[g]-d[g].mean())/d[g].std()
 rows=[];contr=[]
 try:
  for tag in ['dens','area']:
   r='area' if tag=='dens' else 'dens'
   for m,c in [('sola',cc),('junto',cc+[r])]:
    rec=regress(d,tag,y,c)
    rows.append(kw|dict(estimador=m,entrada=tag,y=y,**rec))
  z=delta(d,y,cc)
 except (AssertionError,np.linalg.LinAlgError,ValueError):return [],[]
 assert np.isclose(rows[1]['b']-rows[3]['b'],z['b'])
 x=kw|dict(y=y,r_dens=rows[0]['r'],r_area=rows[2]['r'],d_r=rows[0]['r']-rows[2]['r'],**z)
 if boot:x.update(bootstrap(d,y,cc))
 contr.append(x)
 return rows,contr
def analyse(ds,a,b,tech):
 u,v=dual(ds[1,a,tech],ds[1,b,tech]);ids=u.index
 aa=ds[1,a,tech].loc[ids].copy();bb=ds[1,b,tech].loc[ids].copy()
 out=[];tests=[];special=a=='MTG' and tech==V3
 for sample in ['toda','ACT','sinSA','ACT_sinSA']:
  s=join0(u).join(metadata());idx=s.index
  if sample.startswith('ACT'):idx=idx[s.loc[idx,'act'].eq(1)]
  if sample.endswith('sinSA'):idx=idx[s.loc[idx,'sa'].eq(0)]
  if len(idx)<19:continue
  for method in ['rangos','raiz','log','natural']:
   h=process(histo()[a],idx,method);j=process(histo()[b],idx,method)
   for label,x,z in [('promedio',u,(h+j)/2),('diferencia',v,h-j),(a,aa,h),(b,bb,j)]:
    if label!='promedio' and (sample!='toda' or method not in ['rangos','natural']):continue
    q=join0(x.loc[idx]).join(metadata())
    cc=CC+['act']+TISS
    if label=='diferencia':cc=DP
    sets=[('base',cc)]
    if method=='rangos' and (sample=='toda' or sample=='ACT')and label=='promedio':
     sets+=[('neuronas',cc+['n_neu']),('nucleos',cc+['n_hem']),('glia',cc+['pos_gfap','iba_act']),('amiloide',cc+['amiloide']),('patologia',cc+['braak','cerad']),('SA',cc+['sa']),('CPS',cc+['CPS_Global_pTau']),('calidad',cc+QUALITY)]
     if special:sets+=[('pTaus',cc+['pr','pg']),('razones',cc+['dpr','dpg'])]
    if method=='rangos' and sample=='toda':sets+=[('minimo',CC if label!='diferencia' else DP)]
    for model,adj in sets:
     big=label=='promedio' and method=='rangos' and model=='base'
     targets=['todos','sin','I2-E','L23-IT','Pvalb','Sst'] if big else ['todos']
     for y in targets:
      kw=dict(par=a+'-'+b,tecnica=tech,muestra=sample,transformacion=method,estimacion=label,modelo=model)
      o,r=fit(q,z,adj,y,kw,y=='todos' and big);out+=o;tests+=r
    if label=='promedio' and sample=='toda' and method=='rangos':
     sel=q.con_mri if special else q.inferior.notna()
     for y in ['memoria','casi','lenguaje','ejecutiva','espacial','demencia']:
      for model,ad in [('edad',['edad','mujer']),('anat',ANAT),('firma',ANAT+['todos'])]:
       kw=dict(par=a+'-'+b,tecnica=tech,muestra='resonancia',transformacion=method,estimacion=label,modelo=model)
       o,r=fit(q[sel],z,ad,y,kw,False);out+=o;tests+=r
 return out,tests
def principal(w):
 return w.par.eq('MTG-DFC')&w.tecnica.eq(V3)&w.transformacion.eq('rangos')&w.muestra.eq('toda')&w.estimacion.eq('promedio')&w.modelo.eq('base')&w.y.eq('todos')
def run():
 ds,t,z=coredata();del z
 rows=[];contr=[]
 for a,b,tech in PAIR:
  f,c=analyse(ds,a,b,tech);rows+=f;contr+=c;print(a,b,tech,len(f),flush=True)
 f=pd.DataFrame(rows);g=pd.DataFrame(contr)
 i=principal(f)&f.estimador.eq('junto');j=principal(g)
 assert i.sum()==2 and j.sum()==1
 ps=holm(np.r_[f.loc[i,'p'],g.loc[j,'p']])
 f.loc[i,'holm3']=ps[:2];g.loc[j,'holm3']=ps[2]
 f['qtotal']=bh(f.p.fillna(1));g['qtotal']=bh(g.p.fillna(1))
 save(f,'r6_pan_at8');save(g,'r6_pan_at8_contrastes')
 print(report(f[principal(f)],'estimador entrada n b r li ls p holm3 mejora',5),flush=True)
 print(report(g[j],'n b li ls p holm3 r_dens r_area d_r li_b ls_b',5))
if __name__=='__main__':run()
