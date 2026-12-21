from r6_nuevas_otras import *
from r6_nuevas_lee import h5col
import io,h5py,zipfile
from python_calamine import CalamineWorkbook
def extra():
 # Solo campos demográficos y técnicos de acceso público y códigos explícitos de biblioteca.
 path=F/'12734742__rexach_snseq.zip'
 assert digest(path,'md5')=='beba984b91c7b0d69ef2b759448f0e3f'
 with zipfile.ZipFile(path) as z:
  nm=next(n for n in z.namelist() if '/resources/20220119' in n)
  w=CalamineWorkbook.from_filelike(io.BytesIO(z.read(nm)))
  values=w.get_sheet_by_index(0).to_python()
 t=pd.DataFrame(values[1:],columns=values[0]).iloc[:,:23][['Region','library_ID','alt_library_ID','sample_ID','Age','Sex','PMI(h)','BulkRNAseq_RIN','Neuropathological_Diagnosis1']].copy()
 with h5py.File(next(P.glob('*Rexach*.h5ad')),'r')as f:
  a=pd.DataFrame({j:h5col(f,j).astype(str)for j in ['library_id','tissue','donor_id','sex','disease']}).drop_duplicates()
 assert a.library_id.is_unique and len(a)==101
 q=pd.concat([a.merge(t,left_on='library_id',right_on=n)for n in ['sample_ID','library_ID','alt_library_ID']],ignore_index=True).drop_duplicates()
 dx=q.Neuropathological_Diagnosis1.map({'Normal':'normal','Control':'normal',"Pick's":'Pick disease','PiD':'Pick disease','AD':'Alzheimer disease','PSP':'progressive supranuclear palsy'})
 sex=q.Sex.map({'M':'male','F':'female'})
 r=q.Region.map({'PreCG':'Brodmann (1909) area 4','calcarine':'primary visual cortex','insula':'insular cortex'})
 assert dx.eq(q.disease).all() and sex.eq(q.sex).all() and r.eq(q.tissue).all() and q.library_id.nunique()==78
 a['region']=a.tissue.map({'Brodmann (1909) area 4':'M1','primary visual cortex':'V1','insular cortex':'INS'})
 for var,col,link in [('edad','Age','donor_id'),('PMD','PMI(h)','donor_id'),('rin','BulkRNAseq_RIN','library_id')]:
  u=pd.to_numeric(q[col],errors='coerce').groupby(q[link])
  a[var]=a[link].map(u.mean().where(u.nunique()==1))
 assert a.edad.notna().groupby(a.donor_id).max().sum()==38 and a.PMD.notna().groupby(a.donor_id).max().sum()==37
 return a.rename(columns={'donor_id':'idp'})[['idp','region','edad','PMD','rin']].set_index(['region','idp'])
def frame(k,q,x,area,more=None,mode='modelo',cut=5,how=(0,1,9)):
 d,z,low=rowset(q,x,how,area,mode,cut)
 out,s,y=signals(z,low)
 if k=='Rexach'and more is not None:d=d.join(more.loc[area],how='left')
 for name,(u,L) in out.items():d[name]=u
 d['sin_SST']=y.loc[:,s.index[~s.gen.isin(['SST','VGF','NRXN3'])]].mean(axis=1)
 for cl,g in [('Sst','SST'),('Sst','VGF'),('Pvalb','VGF'),('L23-IT','VGF'),('L23-IT','NRXN3'),('I2-E','VGF'),('I2-E','VGF/SCG2')]:
  if not set(W[cl])<=set(how) or not set(g.split('/'))<=set(x):continue
  t=[sum(w*z[j][gi]for j,w in W[cl].items())for gi in g.split('/')]
  d[cl+'_'+g]=t[0]-(t[1]if len(t)==2 else 0)
 d['eficiencia']=d.complejidad-d.dep
 return d,y,s
def checks(k,q,x):
 # Perfiles globales y cotas de los no observados, usando el rango observado en cada comparación.
 t=pd.read_parquet(P/(k+'_clasificacion.parquet'))
 out=[];qc=[]
 for area,x1,x0 in plan(k) if k!='297004' else [('MTG','AD','control')]:
  if '-'in area or k=='287652':continue
  for mode,cut in [('modelo',5)]+([('autor',10),('alternativa',10),('modelo',10)]if k=='297004'else[]):
   a=t[t.region.eq(area)&t.dx.isin([x1,x0])]
   d,_,s=frame(k,q,x,area,None,mode,cut)
   d=d[d.dx.isin([x1,x0])]
   if len(d)<4:continue
   n=a.groupby('dx').idp.nunique()
   m=d.groupby('dx').size().reindex(n.index,fill_value=0)
   assert n.sum()>=m.sum()
   key=dict(serie=k,area=area,modo=mode,corte=cut,grupo=x1,referencia=x0,n1=n[x1],n0=n[x0],entran1=m[x1],entran0=m[x0])
   for feat in ['todos','sin_SST','Sst_SST','Sst_VGF','L23-IT_NRXN3','I2-E_VGF']:
    if feat not in d or not min(m)>0:continue
    u=d.groupby('dx')[feat].mean();s=d.groupby('dx')[feat].sum()
    frac=m/n
    lower=s/n+(1-frac)*d[feat].min();upper=s/n+(1-frac)*d[feat].max()
    aa=lower[x1]-upper[x0];bb=upper[x1]-lower[x0];effect=u[x1]-u[x0]
    assert aa<=effect+1e-8 and bb>=effect-1e-8
    out.append(dict(**key,senal=feat,delta=effect,limite_inf=aa,limite_sup=bb,cabe_cero=int(aa<=1e-10 and bb>=-1.e-10)))
   for label in [0,1,9]:
    if mode=='modelo':mask=a.elegible&a.cl.eq(label)
    else:mask=a[mode].eq(label)
    tmp=a.assign(sel=mask)
    sta=tmp.groupby(['dx','idp']).agg(n=('sel','sum'),total=('sel','size'),qc=('qc','mean'))
    sta['frac']=sta.n/sta.total
    z=sta.loc[x1];w=sta.loc[x0]
    r=stats.fisher_exact([[m[x1],n[x1]-m[x1]],[m[x0],n[x0]-m[x0]]])
    qc.append(dict(**key,tipo=CLASSES[label],seleccion_p=r.pvalue,mediana1=z.n.median(),mediana0=w.n.median(),fraccion1=z.frac.mean(),fraccion0=w.frac.mean(),qc1=z.qc.mean(),qc0=w.qc.mean(),p_num=stats.mannwhitneyu(z.n,w.n).pvalue,p_frac=stats.mannwhitneyu(z.frac,w.frac).pvalue))
 return out,qc
def reg(d,feat,cc):
 if not set(cc+[feat])<=set(d):return
 v=d.dropna(subset=cc+[feat])
 adj=[c for c in cc if v[c].nunique()>1]
 if len(v)<len(adj)+5 or v.x.nunique()<2 or min(v.x.value_counts())<2:return
 try:o=regress(v,'x',feat,adj)
 except AssertionError:return
 return dict(**o,n1=int(v.x.sum()),gl=len(v)-len(adj)-2,controles='+'.join(adj))
def run():
 more=extra();rows=[];bounds=[];qc=[];summ=[];sense=[]
 for k in ['Rexach','297004','222494','243292','272082']:
  q,x=load(k)
  a,b=checks(k,q,x);bounds+=a;qc+=b
  if k!='Rexach':continue
  frames={area:frame(k,q,x,area,more) for area in ['INS','M1','V1']}
  for name,(z,y,tt) in frames.items():
   for dx,t in z.groupby('dx'):
    for c in ['edad','PMD','rin','mujer','dep','celulas','mito','eficiencia','complejidad','todos','Sst_SST','Sst_VGF','I2-E_VGF','L23-IT_NRXN3']:
     if t[c].count()<3:continue
     summ.append(dict(area=name,grupo=dx,variable=c,n=t[c].count(),mediana=t[c].median(),promedio=t[c].mean(),sd=t[c].std()))
  for area,x1,x0 in plan(k):
   if '-'in area or area=='V1':continue
   r,y,s=frames[area];d=r[r.dx.isin([x1,x0])].copy()
   d['x']=d.dx.eq(x1).astype(int)
   for opt,cc in [('bruta',[]),('prof',['dep']),('tres',['dep0','dep1','dep9']),('edad_sexo',['dep','edad','mujer']),('pmi',['dep','edad','mujer','PMD']),
                  ('rin',['dep','edad','mujer','PMD','rin']),('calidad',['dep','celulas','eficiencia','mito']),('numero',['dep','celulas']),('mito',['dep','mito']),('eficiencia',['dep','eficiencia'])]:
    feats=['todos','sin_SST','sin_clasificador','abundantes','Sst_SST','Sst_VGF','I2-E_VGF','I2-E_VGF/SCG2','L23-IT_NRXN3']
    for feat in feats:
     o=reg(d,feat,cc)
     if o:
      info=dict(area=area,grupo=x1,referencia=x0,modelo=opt,medida=feat)
      rows.append(dict(**info,**o))
      if feat=='todos':
       v=d.dropna(subset=cc);c=reg(v,feat,['dep'])
       if c:sense.append(dict(**info,n=o['n'],b=o['b'],p=o['p'],base=c['b'],p_base=c['p'],cambio=o['b']-c['b']))
 print('comparaciones',len(rows),flush=True)
 a=pd.DataFrame(rows);a['q']=bh(a.p.fillna(1))
 save(a,'r6_rexach_ajuste');save(bounds,'r6_nuevas_faltantes');save(qc,'r6_nuevas_seleccion');save(summ,'r6_rexach_calidad');save(sense,'r6_rexach_cambio')
 print(report(a.query("medida=='todos' and area=='INS' and grupo in ['AD','Pick'] and referencia=='control'"),'grupo modelo n b li ls p',4))
 print(report(pd.DataFrame(bounds).query("senal=='todos' and modo=='modelo' and grupo=='AD' and referencia in ['control','amiloide']"),'serie area n1 n0 entran1 entran0 delta limite_inf limite_sup',4))
if __name__=='__main__':run()
