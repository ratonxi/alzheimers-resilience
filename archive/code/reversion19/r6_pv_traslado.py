from r6_maduro import *
from r6_nppc_sea_lee import get2,USES,V3,HT,MULTI,grouped,join0,ANAT
from r6_nppc_lee import NP
from r6_dentro import fit
def reference(cv,selected,avoid,num=9999):
 good=cv[(cv.mediana>=1)&(cv.frac>=.5)&~cv.index.isin(avoid)&~cv.index.str.match(r'^MT-|^RP[S,L][0-9]')]
 seed=np.random.default_rng(116754);loc=cv.index
 ix=[];hist=[]
 for key in selected:
  dist=(good.exp-cv.at[key,'exp'])**2+((good.prop-cv.at[key,'prop'])/.1)**2
  r=dist.nsmallest(50);ix.append(loc.get_indexer(r.index))
  hist.append(dict(gen=key,n=len(r),exp=cv.at[key,'exp'],prop=cv.at[key,'prop'],prop_ref=good.loc[r.index,'prop'].mean(),exp_ref=good.loc[r.index,'exp'].mean(),distancia=np.sqrt(r.values).mean()))
 ix=np.array(ix); assert np.all(ix>=0)
 out=np.zeros((num,len(selected)),int)
 for j,row in enumerate(ix):
  a=seed.choice(row,num)
  if j>0:
   mask=(out[:,:j]==a[:,None]).any(axis=1)
   while mask.sum():
    a[mask]=seed.choice(row,int(mask.sum()))
    mask=(out[:,:j]==a[:,None]).any(axis=1)
  out[:,j]=a
 assert np.all(np.diff(np.sort(out,axis=1),axis=1)>0)
 return out,hist
def panel():
 z=tab('r6_pv_tabla');q=tab('r6_pv_perfil')
 d,x,y=raw(1);m=cover(d,x,y)
 keep=m[(m.mediana>=5)&m.frac.ge(.75)]
 keep2=keep[keep.med_s>=5]
 up0=set(z[z.sentido>0].humano.dropna());neg=set(z[z.sentido<0].humano.dropna())
 up=sorted(set(keep.index)&up0-{'VGF','SCG2'})
 neg=sorted(set(keep.index)&neg)
 chk=tab('r6_maduro_genes')
 assert set(up)==set(chk[chk.clase=='Pvalb'].gen)&up0-{'VGF','SCG2'}
 c=q[q.humano.notna()&q.humano.isin(keep.index)&~q.humano.isin(['VGF','SCG2'])]
 compare={'sube':up,'baja':neg,'procesadas':sorted(set(up)&set(keep2.index)),'dos':['VGF','SCG2'],'cuentas':c[c.log2>np.log2(1.5)].nsmallest(len(up),'p').humano.tolist(),
  'sube_directo':[g for g in up if g!='ALKAL2'],'sube_sin_SLC32A1':[g for g in up if g!='SLC32A1'],'unidos':up+['VGF','SCG2']}
 print({k:len(v)for k,v in compare.items()},up,flush=True)
 save(pd.DataFrame([(k,x)for k,v in compare.items() for x in v],columns=['panel','gen']),'r6_pv_componentes')
 return compare,set(IGNORE)|set(z.humano.dropna())|set(compare['cuentas'])
def human(P,avoid):
 rows=[];controls=[];one=[];null=[]
 for typ in LEVELS:
  for cla,reg in [('modelo','todas'),('autor','todas'),('firme','todas'),('modelo','BA9')]:
   d,x,y=raw(typ,cla,reg)
   cv=cover(d,x,y)
   sel=P['sube']
   cache=cla=='modelo' and reg=='todas'
   if cache:
    ij,h=reference(cv,sel,avoid)
    controls.extend(dict(clase=LEVELS[typ],**z)for z in h)
   cols=set(sum(P.values(),[]))|{'NPPC'}
   if cache:cols.update(x.columns[ij.ravel()].tolist())
   cols=sorted(cols)
   a,b,_=transform(d,x[cols],y[cols])
   for name,f in [('total',a),('procesado',b)]:
    w=pd.DataFrame({p:f[g].mean(axis=1) for p,g in P.items()}|{'sin_'+g:f[[v for v in sel if g!=v]].mean(axis=1) for g in sel})
    w=w.join(f[sel+['VGF','SCG2','NPPC']])
    for scale,cc in [('principal',ADJUST),('minimo',['dep','age','sex']),('separacion',ADJUST+['neu']),('calidad',ADJUST+['neu','pmi','rin','mt','genes'])]:
     data=runfit(d,w,'x',cc)
     if not len(data):continue
     data=data.assign(clase=LEVELS[typ],metodo=cla,zona=reg,capa=name,modelo=scale)
     if cache and scale=='principal':
      # No se ven los estadios para escoger las referencias.
      v=f.to_numpy()[:,f.columns.get_indexer(x.columns[ij.flatten()]).reshape(ij.shape)].mean(axis=2)
      c0=[g for g in cc if d[g].std()>1.e-10]
      H,df=component(d,c0);z=unit(H@d.x.to_numpy())@unit(H@v)
      ref=data.loc[data.senal=='sube'].iloc[0]
      r=unit(H@d.x.to_numpy())@unit(H@w.sube.to_numpy())
      assert abs(ref.r-r)<1.e-9
      p=(1+(abs(z)>=abs(r)).sum())/(1+len(z))
      null.append(dict(clase=LEVELS[typ],capa=name,n=len(d),n_ref=len(z),r=r,p_ref=p,mediana=np.median(z),li=np.quantile(z,.025),ls=np.quantile(z,.975),p=ref.p))
     rows.append(data)
 a=pd.concat(rows,ignore_index=True);b=pd.DataFrame(null)
 k=b.clase=='Pvalb';ps=holm(b.loc[k,['p','p_ref']].to_numpy().flatten())
 b.loc[k,['holm4','holm4_ref']]=ps.reshape(-1,2)
 save(a,'r6_pv_cruce_h');save(b,'r6_pv_cruce_nulo');save(controls,'r6_pv_cruce_ref')
 print(report(b,n=5),flush=True)
def sea(P):
 out=[];controls=[]
 for cl in ['Pvalb','Sst','L23-IT']:
  v,m=get2(cl)
  for a,t,q,u in grouped(v,m):
   gg=P['sube'];miss=[s for s in gg if s not in m];assert not miss,miss
   x=np.log2(u[gg+['VGF','SCG2']]+.5).sub(np.log2(q.suma_X/1.e6),axis=0)
   x['sube']=x[gg].mean(axis=1);x['dos']=(x.VGF+x.SCG2)/2
   x['sin_SLC32A1']=x[[i for i in gg if i!='SLC32A1']].mean(axis=1)
   x['VGF_sube']=x.VGF-x.sube;x['VGF_SCG2']=x.VGF-x.SCG2
   q['tau_r']=q.AT8/np.log(2)-np.log2(100.)
   base=['edad','mujer','prof']
   v0=join0(q.join(x))
   for key,label,ad in [('tau_r','local',base),('braak','estadio',base),('tau_r','calidad',base+['balance','rinlocal','ln']),('memoria','resonancia',ANAT)]:
    w=v0[v0.con_mri] if key=='memoria' else v0
    controls=[g for g in ad if w[g].std()>1.e-10]
    dd=massfit(w,list(x),key,controls,invert=key!='memoria')
    if len(dd):out.append(dd.assign(clase=cl,tecnica=t,zona=a,modelo=label))
 f=pd.concat(out,ignore_index=True)
 key=f.clase.eq('Pvalb')&f.modelo.eq('local')&f.senal.eq('sube')&~f.tecnica.eq(MULTI)&f.zona.isin(['ITG','STG','MTG','DFC'])
 assert key.sum()==4
 f.loc[key,'holm4']=holm(f[key].p);save(f,'r6_pv_cruce_sea')
 print(report(f[key],'clase zona tecnica n r b li ls p holm4',6),flush=True)
def geo(P):
 out=[];missing=[]
 for name in SERIES[1:]:
  meta=pd.read_parquet(NP/(name+'_masas.parquet'))
  with np.load(NP/(name+'_sumas.npz'),allow_pickle=False) as t:
   idx=pd.Index(t['genes']);z=t['cnt']
  assert np.array_equal(z.sum(axis=1)+meta.ndup,meta.sum_n)
  gg=[g for g in P['sube'] if g in idx]
  missing.append(dict(serie=name,usados=len(gg),faltan='|'.join(sorted(set(P['sube'])-set(gg)))))
  c=pd.DataFrame(z[:,idx.get_indexer(gg+['VGF','SCG2'])],columns=gg+['VGF','SCG2'])
  t=link(name)
  for mode in ['principal','segura','mil','SFG']:
   sel=meta.modelo.eq(mode if mode!='SFG' else 'principal')
   if name=='GSE147528':sel&=meta.region.eq('SFG' if mode=='SFG' else 'EC')
   for k,cl in [(0,'Sst'),(1,'Pvalb'),(9,'L23-IT')]:
    good=sel&meta.cl.eq(k)
    m=meta[good];u=c[good].groupby(m.persona,observed=True).sum()
    qq=m.groupby('persona',observed=True).agg(nuc=('n','sum'),lib=('sum_n','sum'),x=('grupo','first'))
    qq=qq[qq.nuc>=5]
    tc=t[t.qc & t.cl.eq(k)].copy()
    if name=='GSE147528':tc=tc[tc.region.eq('SFG' if mode=='SFG' else 'EC')]
    if mode=='segura':tc=tc[tc.sel]
    if mode=='mil':tc=tc[tc.n.between(1500,15000)]
    g=tc.groupby('i',observed=True)
    assert np.array_equal(g.size().loc[qq.index],qq.nuc) and np.array_equal(g.VGF.sum().loc[qq.index],u.loc[qq.index,'VGF'])
    qq['dep']=g.n.median()
    x=np.log2(u.loc[qq.index]+.5).sub(np.log2(qq.lib/1e6),axis=0)
    x['sube']=x[gg].mean(axis=1);x['VGF_sube']=x.VGF-x.sube
    x['VGF_SCG2']=x.VGF-x.SCG2
    out.extend(fit(qq.join(x),['dep'],list(x),name,mode,cl,'extra'))
 a=pd.DataFrame(out)
 b=pd.concat([combine(d).assign(clase=k)for k,d in a.groupby('clase')],ignore_index=True)
 save(a,'r6_pv_cruce_geo');save(b,'r6_pv_cruce_meta');save(missing,'r6_pv_cruce_cobertura')
 print(missing,flush=True)
 print(report(b[(b.modelo=='principal')&b.medida.isin(['sube','VGF_sube','VGF_SCG2'])],'clase medida k n r_neg z p p_peor',6))
def main():
 P,avoid=panel()
 for k in sys.argv[1:] or ['human','sea','geo']:
  if k=='human':human(P,avoid)
  if k=='sea':sea(P)
  if k=='geo':geo(P)
if __name__=='__main__':main()
