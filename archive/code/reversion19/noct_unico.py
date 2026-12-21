from noct_marco import *
from base import holm
from scipy import stats
def test(d,name,k,target,cc,method='principal',tier='total',perm=0,cluster=False,lot=True):
 h=cleanfit(d,cc,key=target,lot=lot)
 if h is None:return
 w,Z,f=h;y=w[name].to_numpy(float)
 x=w[target].to_numpy(float);n=len(y)
 if np.min(np.abs(y-y.mean()))==0 and np.std(y)<1.e-10:return
 m=run_matrix(y[:,None],x,Z).iloc[0]
 if not np.isfinite(m.r):return
 h=np.eye(n)-Z@np.linalg.pinv(Z)
 yr=h@y;xr=h@x
 assert np.isclose(np.corrcoef(yr,xr)[0,1],m.r)
 rr=run_matrix(stats.rankdata(y)[:,None],stats.rankdata(x),Z).iloc[0]
 out=dict(area=k,senal=name,modelo=method,variable=target,estrato=tier,n=n,gl=n-Z.shape[1]-1,
  fraccion=f,frac_prot=yr@yr/(n*y.var()),b=m.b,se=m.se,li=m.li,ls=m.ls,r=m.r,p=m.p,mejora=m.mejora,mismo=m.mismos,r_rango=rr.r,
  p_rango=rr.p,controles=','.join(cc))
 if target=='libre':out.update(**scale(m,np.log(2.)))
 if perm:
  groups=['lote','alta'] if k=='P2' else 'lote'
  out.update(permute(y,x,Z,w.groupby(groups).indices,71845,perm))
 if cluster and w.lote.nunique()<=15:
  out.update(clustered(y,x,Z,w.groupby('lote').indices))
 return out
def models(d,c,k):
 out={'principal':c,'cantidad':c+['intercepto','escala'],'rangos':c+['mediana','iqr'],'respira':c+['resp']}
 if 'slot' in d:out['canal']=c+['slot']
 if 'lncal' in d:out['completitud']=c+['lncal']
 if k=='P2':
  out['otras_lesiones']=c+['tdp','lewy','macro','micro']
  out['pre_post']=c+['ref_Pre','ref_Post']
  out['celula']=c+['ref_'+g for g in ['Neuro','Astro','Micro','Oligo','Vaso','Pre','Post']]
  out['inmune']=c+['ref_Astro','ref_Micro']
  out['autores']=c+[h for h in ['prop_LAP3','prop_SEMA7A'] if h in d]
  out['marca_mito']=c+['ref_Mito']
  out['todo']=list(dict.fromkeys(out['celula']+out['otras_lesiones']+out['respira']+out['cantidad']+['lncal']))
 extras=[v for v in ['granin','bca','CI','prop_NRN1','prop_VGF','prop_NPTX2'] if v in d]
 if len(extras)>=2:out['otras_firmas']=c+extras
 return out
def onearea(k):
 d,z,info=data(k);primary=info['y'];c=info['opciones']['principal']
 rows=[];omit=[];refs=[]
 assert d.index.equals(z.index) and not d[[N,M,BG]].isna().any().any()
 for g in [N,M,NM,BG,'resp']:
  refs.append(dict(area=k,senal=g,media=d[g].mean(),sd=d[g].std(),minimo=d[g].min(),maximo=d[g].max(),
    cor_N=d[g].corr(d[N]),cor_M=d[g].corr(d[M]),cor_mt=d[g].corr(d[BG])))
 tasks=[('total',d,primary,c)]
 if k=='P2':
  tasks+=[('total',d,'libre',c),('dentro',d,'cog',['dx']+BASE_SY),('total',d,'mmse',c),
    ('alta',d[d.alta==1],'cog',BASE_SY),('baja',d[d.alta==0],'cog',BASE_SY),
    ('alta',d[d.alta==1],'libre',BASE_SY),('baja',d[d.alta==0],'libre',BASE_SY)]
  tasks.extend([('omite_'+t,d[d.dx!=t],'cog',['dx']+BASE_SY) for t in sorted(d.dx.unique())])
 for stage,f,key,a in tasks:
  base=stage=='total' and key==primary
  modes=models(f,a,k) if (base or stage=='dentro' or (k=='P2' and stage in ['total','alta','baja'])) else {'principal':a}
  for label,cc in modes.items():
   for name,cx in [(N,['MACROD1',BG]),(M,['NOCT',BG]),(NM,[]),('aN',[]),('aM',[]),('average',[]),(NM,['average']),(N,[BG]),(M,[BG]),(NM,['resp']),(NM,[BG])]:
    c1=list(dict.fromkeys(cc+cx))
    lab=label if len(cx)!=1 else label+'_'+cx[0]
    if label!='principal' and len(cx)==1:continue
    focus=lab=='principal' and name in (N,M,NM)
    perm=49999 if base and focus else 9999 if focus and k=='P2' and stage in ['dentro','alta','baja','total'] else 0
    q=test(f,name,k,key,c1,lab,stage,perm,k=='P2' and focus)
    if q is None:continue
    rows.append(q)
    if not (focus and base):continue
    for cat in ['lote','canal']:
     if cat not in f:continue
     for i,v in enumerate(sorted(set(f[cat].dropna()))):
      u=test(f[f[cat]!=v],name,k,key,c1,lab,stage)
      if u is not None:omit.append(dict(tipo=cat,orden=i+1,**u))
 print(k,len(rows),flush=True)
 return rows,omit,refs
def run():
 pieces=[onearea(k) for k in SETS]
 x,o,j=[pd.DataFrame(sum(t,[])) for t in zip(*pieces)]
 sel=x.area.isin(SETS[:5])&x.senal.isin([N,M])&x.modelo.eq('principal')&x.estrato.eq('total')&x.variable.eq(np.where(x.area.eq('P2'),'cog','libre'))
 assert sel.sum()==10
 for col in ['p','p_rango','p_perm']:x.loc[sel,'holm10_'+col]=holm(x.loc[sel,col])
 x['q']=bh(x.p.fillna(1))
 save(x,'noct_unica');save(o,'noct_unica_omite');save(j,'noct_unica_ref')
 print(report(x[sel],'area senal n gl frac_prot b r p p_rango p_perm holm10_p',6))
 print(report(x.query("area=='P2' & senal=='NOCT_MACROD1' & modelo=='principal'"),'area estrato variable n r p p_perm lotes_pos',5))
if __name__=='__main__':run()
