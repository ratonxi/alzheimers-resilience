from pv_sub_geometria import *
from functools import lru_cache
import re
def lcm_path(root,s):
 return next(root.glob('PXD081647_LCM_'+s+'*.xlsx'))
def check(path,suffix='.origen.tsv'):
 with path.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
 assert h==Path(str(path)+suffix).read_text(encoding='UTF8').splitlines()[1].split('\t')[2]
 return path
def lcm(root=Path('fuentes')):
 def tab(s):
  w=CalamineWorkbook.from_path(str(check(lcm_path(root,s))))
  return w.get_sheet_by_index(0).to_python()
 t=tab('NEU_');meta=pd.DataFrame(t[1:],columns=t[0]).set_index('Sample_ID')
 assert meta.index.is_unique
 # La hoja de muestras denomina KI a App NL-G-F. La matriz usa NLGF.
 assert (meta.index.str.startswith('KI_')==meta.Geno_Group.str.startswith('NLGF_')).all()
 meta.index=meta.index.str.replace('^KI_','NLGF_',regex=True)
 assert meta.index.is_unique
 tables={};checks=[]
 for file,lab in [('Neuron','Neuron'),('astrocytes','Astrocytes'),('Microglia','Microglia')]:
  a=tab(file)
  s=pd.DataFrame(a[3:],columns=a[2])
  ids=meta[meta.Cell_type==lab].index
  names=s.columns.intersection(ids)
  assert len(names)>10
  assert [k for k in s if k not in names and re.match(r'^(MG_|AS_|WT_|NLGF_|FAD_)\w+_[MF]\d+$',k)]==[]
  g=s.Gene.str.upper()
  valid=(g.str.fullmatch('[A-Z0-9][A-Z0-9.\\-]*',na=False)&~g.duplicated(keep=False)&g.eq(s['PG.Genes'].str.upper()))
  x=s.loc[valid,names].apply(pd.to_numeric,errors='coerce')
  x.index=g[valid]
  ss=meta.loc[names].copy()
  assert ss.MouseID.notna().all()
  ss['area']=np.where(ss.Region.str.contains('Plaque_Proximity'),'P',np.where(ss.Region.str.contains('Plaque_distal'),'D','W'))
  ss['tipo']=ss.Geno_Group.str.split('_').str[0]
  ss['etapa']=ss.Geno_Group.str.extract(r'_(\d+)Month',expand=False).fillna('0').astype(int)
  ss['id']=ss.MouseID.astype(str)
  assert ss.area.eq('W').equals(ss.tipo.eq('WT'))
  assert not ss.duplicated(['tipo','etapa','id','area']).any()
  for (m,j),p in ss.groupby(['tipo','etapa']):
   cols=[p[p.area==k].set_index('id')for k in 'PDW']
   both=cols[0].index.intersection(cols[1].index)
   if len(both):assert (cols[0].loc[both].Sex==cols[1].loc[both].Sex).all()
   checks.append(dict(clase=lab,tipo=m,etapa=j,metadatos=len(ids),muestras=len(names),proteinas=len(s),simbolos=len(x),ratones=p.id.nunique(),proximos=len(cols[0]),distales=len(cols[1]),wt=len(cols[2]),parejas=len(both)))
  tables[lab]=(x.T,ss)
 return tables,pd.DataFrame(checks)
def normal_ref(x,g):
 d=pd.concat({k:x.loc[idx].median().where(x.loc[idx].notna().sum()>=max(2,math.ceil(len(idx)*.5)))for k,idx in g.items()},axis=1)
 d=d.dropna(how='all')
 common=d.dropna()
 assert len(common)>250
 d=d-common.median()
 return d
def reference_lcm(db):
 wt={}
 for k,(x,s) in db.items():
  g=s[s.area=='W'].index
  f=x.loc[g]
  wt[k]=f.median().where(f.notna().sum()>=max(2,len(f)*.5))
 d=pd.concat(wt,axis=1)
 return d-d.dropna().median()
def reference_sharma(path,i):
 f=check(path/f'sharma_{i}_proteinGroups.txt','.miembro.tsv')
 with f.open(encoding='utf-8-sig')as buf:names=buf.readline().strip().split('\t')
 keys=['Only identified by site','Reverse','Contaminant' if i==3 else 'Potential contaminant']
 spec={2:['Brain Neurons','Brain Astrocytes','Brain Microglia','Brain Oligodendrocytes'],3:['cortical neurons div15','Astrocytes','adult microglia','mature Oligodendrocytes']}[i]
 labs=['Neuron','Astrocytes','Microglia','Oligodendrocytes']
 g={lab:[k for k in names if k.startswith('LFQ intensity '+a+' ')]for lab,a in zip(labs,spec)}
 sel=sum(g.values(),[])
 assert all(len(v)>=2 for v in g.values())
 d=pd.read_csv(f,sep='\t',usecols=keys+['Gene names']+sel,quoting=3,low_memory=False,encoding='utf-8-sig')
 d=d[d[keys].isna().all(axis=1)]
 z=d['Gene names'].str.upper()
 ok=z.str.fullmatch(r'[A-Z0-9][A-Z0-9.\-]*',na=False)&~z.duplicated(keep=False)
 x=d.loc[ok,sel].astype(float);x.index=z[ok]
 return normal_ref(np.log2(x.where(x>0)).T,g)
def homology(root=Path('fuentes')):
 p=check(root/'HOM_MouseHumanSequence.rpt')
 c=pd.read_csv(p,sep='\t',usecols=['DB Class Key','NCBI Taxon ID','Symbol'],dtype=str)
 c.columns=['orth','org','gen']
 n=c.groupby(['orth','org']).size().unstack().fillna(0)
 sel=n.index[(n['10090']==1)&(n['9606']==1)]
 g=c[c.orth.isin(sel)].pivot(index='orth',columns='org',values='gen')
 g.columns=['raton','humano']if list(g.columns)==['10090','9606']else ['humano','raton']
 for k in g.columns:g[k]=g[k].str.upper()
 v=g[~g.raton.duplicated(keep=False)&~g.humano.duplicated(keep=False)].set_index('raton').humano
 assert len(v)>12500 and v.get('VGF')=='VGF'and v.get('SCG2')=='SCG2'
 return v
def bases(path,root=Path('fuentes')):
 db,q=lcm(root)
 s={'LCM':reference_lcm(db)}
 for i in [3,2]:
  if (path/f'sharma_{i}_proteinGroups.txt').exists():s['purificadas'if i==2 else 'cultivo']=reference_sharma(path,i)
 return db,q,s
def projections(X,idx,refs):
 rows=[];parts=[]
 def ratio(x,y):
  return dict(n=len(x),r=np.corrcoef(x,y)[0,1],producto=np.sum(x*y),cov=np.sum((x-x.mean())*(y-y.mean())),rho=stats.spearmanr(x,y).statistic)
 a=X[:,3:].mean(1)-X[:,:3].mean(1)
 for ref,u in refs.items():
  w=u.dropna().copy()
  keep=idx.intersection(w.index)
  w=w.loc[keep]
  prop=2**w;prop=prop.div(prop.sum(axis=1),axis=0)
  lab=prop.idxmax(axis=1)
  s=prop.to_numpy();ones=np.ones((len(s),1))
  assert len(w)>200
  for am,month in enumerate(AGES):
   xx=a[am];yy=a[3]
   x,y=xx[idx.get_indexer(keep)],yy[idx.get_indexer(keep)]
   total=np.sum((x-x.mean())*(y-y.mean()))
   top=np.argsort(np.abs((x-x.mean())*(y-y.mean())))[::-1]
   omit=np.ones(len(x),bool);omit[top[:math.ceil(.01*len(keep))]]=False
   for typ,design in [('preferente',pd.get_dummies(lab,dtype=float).to_numpy()),('fracciones',s),('log',w.values-w.values.mean(axis=1,keepdims=True))]:
    Q=np.hstack([ones,design[:,:-1]])
    z=np.stack([x,y],axis=1)
    fit=Q@np.linalg.lstsq(Q,z,rcond=1e-10)[0]
    residual=z-fit
    f=ratio(*fit.T);b=ratio(*residual.T);o=ratio(x,y)
    assert np.isclose(f['cov']+b['cov'],o['cov'])
    rows.append(dict(referencia=ref,metodo=typ,mes=month,n=len(x),r=o['r'],rho=o['rho'],r_sin_1=np.corrcoef(x[omit],y[omit])[0,1],r_residual=b['r'],rho_residual=b['rho'],aporte_predicho=f['cov']/total,aporte_residual=b['cov']/total,r2_lesion=np.var(fit[:,0])/np.var(x),r2_accion=np.var(fit[:,1])/np.var(y)))
   for label in list(w)+['todos']:
    for factor in [1,2]:
     m=(lab==label).to_numpy(copy=True)if label!='todos'else np.ones(len(x),bool)
     if factor>1:
      sort=np.sort(s,axis=1)
      m&=sort[:,-1]>=factor*sort[:,-2]
     if m.sum()<8:continue
     between=m.sum()*(x[m].mean()-x.mean())*(y[m].mean()-y.mean())/total
     within=np.sum((x[m]-x[m].mean())*(y[m]-y[m].mean()))/total
     parts.append(dict(referencia=ref,mes=month,clase=label,ventaja=factor,aporte_entre=between,aporte_dentro=within,lesion=x[m].mean(),accion=y[m].mean(),**ratio(x[m],y[m])))
 return pd.DataFrame(rows),pd.DataFrame(parts)
def extra(idx,z):
 x=center(z,'mediana',idx)
 vals,plan=panels(idx,x)
 a=vals['presinapsis'];v={}
 v['precursores']=a+vals['G']
 for k in FAMILIAS:
  if k!='presinapsis':v[k+'_ref']=vals[k]-a
 v['GAD2_GAD1']=vals['GAD2']-vals['GAD1']
 v['SLC32_GAD']=vals['SLC32A1']-.5*(vals['GAD1']+vals['GAD2'])
 v['RPH3A_ref']=vals['RPH3A']-a
 v['SST_ref']=vals['SST']-a
 out=[]
 for k,w in v.items():
  for j,m in enumerate(AGES):out.append(dict(medida=k,mes=m,**info(w[j],w[3])))
 return pd.DataFrame(out)
if __name__=='__main__':
 source=Path(sys.argv[1])
 db,u,diag,a=read()
 idx,X=clean(db);m=homology()
 print('Correspondencia única entre especies',len(m),len(m.index.intersection(idx)),flush=True)
 x=extra(idx,X);print(x[x.mes==6][['medida','pct_lesion','pct_accion','p_accion']].round(4).to_string(index=False),flush=True)
 d,f,refs=bases(source)
 print(f.to_string(index=False),flush=True)
 v,parts=projections(X,idx,refs)
 print(v[v.mes==6][['referencia','metodo','n','r','r_residual','aporte_predicho']].round(4).to_string(index=False),flush=True)
 for name,y in dict(relativos=x,pares_lcm=f,origen=v,grupos=parts).items():y.to_csv(Path('res')/('pv_sub_'+name+'.tsv'),sep='\t',index=False,lineterminator='\n',float_format='%.12g')
