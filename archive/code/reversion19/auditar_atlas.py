"""Reproduce las medidas principales del atlas. No exporta filas individuales."""
from pv_sub_distal import *
from auditar_graninas_fuentes import COV
import argparse,sys,gc,shutil,tempfile,os
import urllib.request
from urllib.parse import urlparse
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).resolve().parent
def table(k):return pd.read_csv(ROOT/'resultados'/(k+'.tsv'),sep='\t',low_memory=False)
def checkfiles():
 items=(ROOT/'SHA256.txt').read_text(encoding='UTF8').splitlines()
 for row in items:
  digest,label=row.split('  ',1);p=(ROOT/label).resolve()
  assert p.is_relative_to(ROOT)
  with p.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==digest,label
 print(len(items),'huellas verificadas',flush=True)
def get(item,a):
 url=item.origen;name=item.fichero;want=item.sha256
 assert urlparse(url).hostname in ['ftp.pride.ebi.ac.uk','pmc-oa-opendata.s3.amazonaws.com']and url.startswith('https://')
 assert Path(name).name==name and name.endswith('.xlsx')
 def valid(p):
  assert p.stat().st_size==item.bytes,p.name
  with p.open('rb')as f:assert hashlib.file_digest(f,'sha256').hexdigest()==want,p.name
 for path in a.entradas+[a.cache]:
  for choice in [name,url.split('/')[-1],'PMC'+url.split('/')[-2].split('.')[0].replace('PMC','')+'__'+name]:
   dest=path/choice
   if dest.exists():valid(dest);return name,dest
 if not a.descargar:raise FileNotFoundError(name+'. Usar --entradas o --descargar.')
 a.cache.mkdir(parents=True,exist_ok=True)
 dest=a.cache/name
 print('Descargando',name,flush=True)
 with tempfile.NamedTemporaryFile(dir=a.cache,delete=False)as f:
  tmp=Path(f.name)
 try:
  with urllib.request.urlopen(url,timeout=170)as r,tmp.open('wb')as out:
   size=0
   while True:
    b=r.read(1024*1024)
    if not b:break
    size+=len(b);assert size<=item.bytes
    out.write(b)
  valid(tmp);tmp.replace(dest)
 finally:
  if tmp.exists():tmp.unlink()
 return name,dest
def datafiles(a):
 u=table('pv_sub_fuentes')
 if a.sin_clinica:u=u[u.bytes<150000000]
 with ThreadPoolExecutor(3) as pool:
  paths=dict(pool.map(lambda row:get(row,a),u.itertuples(index=False)))
 assert len(paths)==len(u)
 print('Fuentes verificadas',len(paths),'bytes',u.bytes.sum(),flush=True)
 temp=a.salida/'lector'
 temp.mkdir(exist_ok=True,parents=True)
 for q in u.itertuples():
  name=q.fichero
  if not (name.startswith('PXD')or '41380_2025'in name):continue
  t=temp/name
  if not t.exists():shutil.copyfile(paths[name],t)
  with t.open('rb')as f:assert hashlib.file_digest(f,'sha256').hexdigest()==q.sha256
  u[u.fichero==name].to_csv(Path(str(t)+'.origen.tsv'),sep='\t',index=False,lineterminator='\n')
 return temp,paths
def frame(X,Y,keys):
 x=X[keys].reset_index(drop=True);y=Y[keys].reset_index(drop=True)
 pd.testing.assert_frame_equal(x,y,check_dtype=False,check_exact=False,atol=2.e-8,rtol=2.e-7)
def same(v,t):
 assert np.isclose(v,t,atol=2.e-9,rtol=2.e-7),(v,t)
def store(d,name,a):
 d=pd.DataFrame(d)
 d.to_csv(a.salida/(name+'.tsv'),index=False,sep='\t',lineterminator='\n',float_format='%.12g')
def mouse(temp,a):
 d,orig,control,meta=read(temp)
 idx,xx=clean(d);assert len(idx)==4018
 au=author(d,orig)
 assert list(au.cercanas)==[45,0,0,45]
 ge,n,part=tests(d,meta)
 target=table('pv_sub_perfiles');assert len(ge)==len(target)
 frame(ge,target,['id','centro','muestra','etapa','r','rho','lesion','accion','diferencia','cor_p_fija','cor_p_doble','par_AB_op'])
 sel=ge.query("id=='unico' and muestra=='todos' and centro=='mediana'")
 print('Subículo',len(ge),'escenarios, r a 6 meses',sel[sel.etapa==6].r.item(),flush=True)
 g=profile(idx,xx,orig)
 cross=extra(idx,xx)
 frame(cross,table('pv_sub_relativos'),['medida','mes','accion','lesion','p_accion','p_lesion'])
 store(ge,'geometria',a);store(cross,'cocientes',a)
 db,m=lcm(temp);D,grp,ss=pairs(db)
 assert len(D)==17
 genes=global_screen(D,g);p=table('pv_sub_union_genes')
 frame(genes,p,list(p));assert (genes.pmax<.05).sum()==50
 store(genes,'cribado',a)
 # Verificación adicional con sumas de dos bloques de ocho animales.
 x=genes.set_index('gen')
 alts,large=check_screen(db,x)
 frame(alts,table('pv_sub_replica'),list(alts));store(alts,'replica',a)
 df,part,con,t=stats_for(D,grp,g,{},'estricto')
 q=table('pv_sub_union_total').query("variante=='estricto' and metodo in ['directa','sin_extremos','sin_APP_APOE']")
 frame(df,q,['perfil','neg','pos','media','mediana','p','maximo','intercambios','variante','metodo','unidad','genes','grupo_min','grupo_max'])
 store(df,'ratones',a)
 z=differential(db,g,x);frame(z,table('pv_sub_distal'),list(z));store(z,'distal',a)
 print(len(genes),'proteínas',int(sum(genes.pmax<.05)),'superan el máximo. Se verificaron',len(z),'comparaciones distales.',flush=True)
 return x.sort_index(),g
def mappings(series):
 c=pd.read_csv(ROOT/'resultados/pv_sub_humanas.tsv',sep='\t',keep_default_na=False)
 d=c.loc[c.serie.eq(str(series))].set_index('acceso').gen
 assert d.index.is_unique and d.notna().all()
 return d
def reduce(t,m):
 u=t[m.index];assert np.isfinite(u.values).all()
 return u.T.groupby(m).mean().T
def human(path,yr):
 w=CalamineWorkbook.from_path(str(path))
 def get(j,r):
  u=w.get_sheet_by_index(j).to_python()
  return pd.DataFrame(u[r+1:],columns=u[r])
 if yr==2026:
  t=get(2,1);z=t.iloc[:,32:].apply(pd.to_numeric,errors='coerce').T
  z.columns=t.ProteinGroupRepresentative
  s=z.index.to_series().str.split('__',expand=True)
  def one(lab):
   ok=s[1].eq(lab);u=z.loc[ok].copy();u.index=s.loc[ok,2];assert u.index.is_unique
   return u
  A=one('p');B=one('np').loc[A.index];assert len(A)==89
  m=get(1,1);m=m[m['Analysis Performed'].str.contains('Proteomics')].copy()
  assert m.shape[0]==151 and m['Case ID'].is_unique
  assert set(A.index)==set(m.loc[m.Group.ne('Control'),'Case ID'].astype(str))
 elif yr==2025:
  t=get(3,1).set_index('Uniprot ID')
  names=[str(g)+'_'+str(j)for g in ['DS','EOAD','LOAD']for j in range(1,21)]
  A,B=(t[[v+' '+k for v in names]].T.reset_index(drop=True).apply(pd.to_numeric,errors='coerce')for k in ['Plaque','Non-plaque'])
 else:
  assert yr==2022
  t=get(1,4).set_index('Uniprot ID')
  A,B=(t[[f'{g}_{k}_{j:02d}' for g in ['DS','eoAD']for j in range(1,6)]].T.reset_index(drop=True).apply(pd.to_numeric,errors='coerce')for k in ['p','np'])
 m=mappings(yr)
 return reduce(A-B,m)
def set_weights(gs,x,g,hom):
 # La correspondencia se congela por acceso y gen. No se emparejan personas entre estudios.
 w={};counts={}
 for tag,db in [('local',x),('subiculo',g)]:
  h=hom.loc[hom.index.intersection(db.index)]
  h=h[h.isin(gs)];q=db.loc[h.index]
  if tag=='local':
   sel=q.pmax.lt(.05)
   wt=pd.DataFrame({'media_50':sel/sel.sum()-(~sel)/(~sel).sum(),'perfil_local':normalized(q.b)})
   counts['media_50']=int(sel.sum())
  else:
   v=main_weights(q,False);wt=v[['accion','salud_6','accion_ortogonal','lista45']+(['GABA_ref']if 'GABA_ref'in v else [])]
  for col in wt:
   w[col]=pd.Series(wt[col].values,index=h.values)
   if col not in counts:counts[col]=int(sum(abs(w[col])>1.e-10))
 W=pd.DataFrame(w,index=gs).fillna(0.)
 assert np.max(abs(W.sum(axis=0).values))<1.e-9
 return W,counts
def mean_p(t,h):
 assert set(h)<=set(t)
 return t[h].mean(axis=1)
def sites(paths,a,x,g,h):
 files={yr:next(val for k,val in paths.items()if k.startswith(tag))for yr,tag in [(2026,'13195_'),(2025,'401_'),(2022,'40478_')]}
 data={yr:human(path,yr)for yr,path in files.items()}
 common=set.intersection(*[set(df.columns)for df in data.values()])
 u=h.loc[h.index.intersection(x.index)]
 common=u[u.isin(common)];sel=x.loc[common.index,'pmax'].to_numpy()<.05
 assert len(common)==742 and sel.sum()==9
 t=table('pv_sub_placas_perfiles').query("metodo=='cruda' and calculo=='base' and mapa=='MGI'")
 sj=table('pv_sub_control_sitio').query("metodo=='cruda' and familia=='base'")
 v=table('bomba_sitio');rows=[]
 for yr,D in data.items():
  W,c=set_weights(D.columns,x,g,h);scores=D@W
  for label,skip in [('comunes',[]),('comun_sin4',['ATP9A','CLU','PLD3','STX12'])]:
   keep=[f for f in common[sel]if f not in skip]
   scores[label]=mean_p(D,keep)-mean_p(D,common[~sel].tolist());c[label]=len(keep)
  V='ATP6V1A ATP6V1B2 ATP6V1C1 ATP6V1D ATP6V1E1 ATP6V1F ATP6V1G2 ATP6V1H'.split()
  vr=[k for k in V if k!='ATP6V1D'];pre=BASEV
  for name,left,right in [('V1D_V1',['ATP6V1D'],vr),('V1D_V1A',['ATP6V1D'],['ATP6V1A']),('V1D_PRE',['ATP6V1D'],pre),('V1_PRE',V,pre),('V1_enz2',V,['CTSD','TPP1']),('V0_enz2',['ATP6V0A1','ATP6V0D1'],['CTSD','TPP1'])]:
   scores[name]=mean_p(D,left)-mean_p(D,right);c[name]=len(left)
  for label,z in scores.items():
   if label=='GABA_ref':continue
   if label in W:ref=t[t.serie.eq(yr)&t.panel.eq(label)]
   elif label.startswith('comun'):ref=sj[sj.serie.eq(yr)&sj.medida.eq(label)]
   else:ref=v[v.serie.astype(str).eq(str(yr))&v.perfil.eq(label)]
   r=ref.iloc[0];assert len(ref)==1 and len(z)==r.n and int(sum(z>0))==int(r.positivos)
   same(z.mean(),r.b);same(z.std(ddof=1)/np.sqrt(len(z)),r.se)
   p=stats.ttest_1samp(z,0.).pvalue
   assert abs(np.log(p)-np.log(r.p))<.00001
   rows.append(dict(serie=yr,perfil=label,genes=c[label],n=len(z),media=z.mean(),positivos=sum(z>0),p=p))
 print(len(rows),'comparaciones espaciales de personas reproducidas',flush=True)
 store(rows,'placas',a)
def patientraw(paths,a,x,g,h):
 path=next(v for k,v in paths.items()if k.startswith('41593_'))
 w=CalamineWorkbook.from_path(str(path))
 sh=w.get_sheet_by_index(2);it=iter(sh.iter_rows())
 hh=[next(it)for _ in range(5)]
 D=np.array(hh[3][18:506]);co,lot,t=np.array([v.split('.')for v in hh[4][18:506]]).T
 maps={k:mappings(k)for k in ['banner','rosmap']}
 needed=set.union(*[set(v.index)for v in maps.values()])|set(' '.join(COV).split())
 data={}
 for row in it:
  key=row[3]
  if key not in needed:continue
  assert key not in data
  data[key]=np.asarray([float(q) if isinstance(q,(int,float)) else np.nan for q in row[18:506]])
 assert set(data)==needed,len(needed-set(data))
 del it,w,sh;gc.collect()
 tb=table('pv_sub_hum_asociacion')
 rows=[]
 for group,mm in maps.items():
  sel=(co==group)&(D!='Control')
  keep=set(lot[sel&(D=='AD')])&set(lot[sel&(D=='AsymAD')])
  sel&=np.isin(lot,list(keep));n=int(sel.sum())
  assert n==dict(banner=130,rosmap=228)[group]
  v={j:t[sel]for j,t in data.items() if np.isfinite(t[sel]).all()}
  raw=reduce(pd.DataFrame(v),mm)
  z=np.stack([np.stack([v[j]for j in q.split()]).mean(axis=0)for q in COV],axis=1)
  t=lot[sel];yy=(D[sel]=='AsymAD').astype(float)
  B=np.column_stack([np.ones(n)]+[(t==f).astype(float)for f in sorted(keep)[1:]]+[(z-z.mean(0))/z.std(0),yy])
  assert np.linalg.matrix_rank(B)==B.shape[1]
  M=np.linalg.pinv(B)
  den=1.-(B*M.T).sum(1)
  assert den.min()>1.e-8
  W,c=set_weights(raw.columns,x,g,h);vals=raw@W
  for key,val in vals.items():
   row=tb[tb.principal&tb.serie.eq(group)&tb.perfil.eq(key)]
   assert len(row)==1
   target=row.iloc[0];assert int(target.n)==n and int(target.marcadores)==c[key]
   y=val.to_numpy();beta=M@y
   b=beta[-1];se=np.linalg.norm(M[-1]*(y-B@beta)/den)
   p=2*stats.t.sf(abs(b/se),n-B.shape[1])
   same(b,target.b);same(se,target.se)
   assert abs(np.log(p)-np.log(target.p))<.00002
   rows.append(dict(serie=group,perfil=key,n=n,genes=c[key],b=b,se=se,p=p))
  print(group,'contrastes ajustados',len(W.columns),flush=True)
 store(rows,'cognicion',a)
def cli():
 if not __debug__:raise RuntimeError('No ejecutar con python -O')
 v=argparse.ArgumentParser()
 v.add_argument('--descargar',action='store_true')
 v.add_argument('--cache',type=Path,default=Path('entradas'))
 v.add_argument('--entradas',nargs='+',type=Path,default=[])
 v.add_argument('--salida',type=Path,default=Path('recalculo'))
 v.add_argument('--sin-clinica',action='store_true')
 a=v.parse_args()
 assert a.salida.resolve()!=ROOT/'resultados'
 checkfiles()
 temp,paths=datafiles(a)
 h=table('pv_sub_mgi').set_index('mouse').human
 assert h.index.is_unique and h.is_unique and len(h)==4730
 x,g=mouse(temp,a)
 sites(paths,a,x,g,h)
 if not a.sin_clinica:patientraw(paths,a,x,g,h)
 print('Todas las comprobaciones solicitadas han pasado.',flush=True)
if __name__=='__main__':cli()
