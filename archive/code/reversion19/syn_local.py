from syn_modelo import *
def rho(r,i,j,q):
 v=r[np.ix_([i,j],[i,j])]
 if q:
  s=r[np.ix_([i,j],q)]
  v=v-s@np.linalg.pinv(r[np.ix_(q,q)],hermitian=True)@s.T
 return v[0,1]/np.sqrt(v[0,0]*v[1,1]),(v[0,1]/v[0,0])
def run1(d):
 v=syn(d);out=[]
 for mod in ['rango','asinh']:
  D=controls(v,mod)
  pairs=['CD47','GATM','PARK7','CK','VAMP2','CASP3','Ab42','pSyn','APOE','GAD65','VGLUT','SNAP25','CD56']
  totals=['sin','basica','tipo','total','fondo']
  Znames=list(D)
  p=np.column_stack(list(D.values()))
  Znames.extend([k+'2' for k in CTRL+['global']]);p=np.column_stack([p]+[D[k]**2-np.mean(D[k]**2) for k in CTRL+['global']])
  r=p.T@p/(len(p)-1)
  for y in pairs:
   for label,qs in zip(totals,[[],['SNAP25','CD56'],CTRL[1:],CTRL,CTRL+['global']]):
    if y in AUX and 'global' in qs:continue
    ix=[Znames.index(j) for h in qs if h!=y for j in [h,h+'2']]
    corr,b=rho(r,Znames.index('pTau'),Znames.index(y),ix)
    out.append(dict(l=d.l,modo=mod,y=y,ajuste=label,coef=corr,beta=b))
  del p
 return out
def detector(d):
 v=syn(d);out=[]
 x=np.asarray(v[:,NAMES.index('pTau')])
 for target in ['CD47','Tau','VAMP2','CASP3','PARK7','GATM','SNAP25','CD56','GAD65','VGLUT','pSyn','Ab42']:
  a=v[:,NAMES.index(target)]
  for label,cut in [('cero',0),('p90',np.quantile(a,.90)),('p98',np.quantile(a,.98))]:
   for xd,step in [('cero',0),('alto',np.quantile(x,.98)),('uno',1.)]:
    y=a>cut;y0=x>step
    if y.sum()==0 or y0.sum()==0:continue
    out.append(dict(l=d.l,y=target,medida=label,tau=xd,p_marca=y.mean(),p_tau=y0.mean(),p_tau_marca=y0[y].mean(),p_marca_tau=y[y0].mean(),coef=y[y0].mean()-y.mean()))
 return out
def main():
 t=metadata();w=[];f=[]
 parts=t[t.lado.eq('pre')&t.grupo.ne('tecnico')].copy()
 for i,d in enumerate(parts.itertuples(index=False)):
  dest=S/(d.md5+'.corr.parquet')
  det=S/(d.md5+'.det.parquet')
  if not (dest.is_file() and det.is_file()):
   a=run1(d);b=detector(d)
   pd.DataFrame(a).to_parquet(dest,index=False);pd.DataFrame(b).to_parquet(det,index=False)
  w.append(pd.read_parquet(dest));f.append(pd.read_parquet(det))
  if i%10==0:print(i,flush=True)
 a=pd.concat(w).merge(t,on='l');b=pd.concat(f).merge(t,on='l')
 cols=['grupo','region','modo','y','ajuste']
 g=group(a,cols);save(g,'syn_asociaciones')
 h=group(a,['serie']+cols);save(h,'syn_asociaciones_series')
 c=group(b,['grupo','region','y','medida','tau'],lambda v:{**fit_sum(v),**v[['p_tau','p_marca','p_marca_tau','p_tau_marca']].median().to_dict()})
 save(c,'syn_umbral')
 print(report(g.query("modo=='rango' and y=='CD47' and region=='Hipp'"),'grupo ajuste n media mediana positivos p',5))
if __name__=='__main__':main()
