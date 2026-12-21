from eef_extract import *
from gvd_hipocampo import read_raw,ind
from gvd_lectura import score,calc
from gvd_asignaciones import exhaustive
from gvb_contraste import block,perm_pair
from eef_fuente import file_ref,file_mouse
import gzip,bisect
AA=['EEF1A1','EEF1A1P5','EEF1A2']
def il(s):return s.upper().replace('I','L')
def targets(fasta,peptides):
 with (gzip.open if fasta.suffix=='.gz' else open)(fasta,'rt') as f:
  lines=re.split('^>',f.read(),flags=re.M)[1:]
 ids=[];seqs=[];pos=[0]
 for x in lines:
  h,rest=x.split('\n',1);s=il(''.join(rest.split()))
  m=re.search(r' GN=(\S+)',h)
  ids.append(m[1].upper() if m else 'ACC_'+h.split()[0])
  assert len(s)>0
  seqs.append(s);pos.append(pos[-1]+len(s)+1)
 data='|'.join(seqs)
 out={}
 for q in set(peptides):
  p=il(q)
  u=set()
  for m in re.finditer(p,data):u.add(ids[bisect.bisect_right(pos,m.start())-1])
  out[q]=u
 return out
def class0(x):
 if x=={'EEF1A2'}:return 'A2'
 if x and x<=set(AA[:2]):return 'A1_familia'
 if x and x<=set(AA) and 'EEF1A2' in x:return 'ambas'
 return 'otra'
def prep():
 m,e=read_raw()
 v=read(F/'PXD023199_AllQuantifiedPeptides.tsv')
 d=v[v['Gene Names'].str.contains(r'EEF1A[12]',na=False)].copy()
 d['genes']=d['Gene Names'].map(lambda x:set(re.split('[;|]',x)))
 d['clase']=d.genes.map(class0)
 ext=targets(file_ref(),d['Base Sequence'])
 d['coincide']=d['Base Sequence'].map(ext).map(class0)
 d['valida']=d.clase.eq(d.coincide)&d.clase.ne('otra')
 d['marcada']=d['Base Sequence']!=d.Sequence
 d['ind_peptido']=['H'+str(i+1).zfill(2) for i in range(len(d))]
 d['peptido']=pd.factorize(d['Base Sequence'].map(il))[0]+1
 for a in ['coincide','clase']:assert not d[a].isna().any()
 intcols=['Intensity_'+p for p in m.sample_id];stcols=['Detection Type_'+p for p in m.sample_id]
 x=d[intcols].mask(d[intcols]<=0)
 q=d[stcols];q.columns=x.columns=m.index
 assert (x.notna()==q.isin(['MSMS','MBR'])).all().all()
 a=getpep()
 a=a[a.Genes.str.contains(r'Eef1a[12]',na=False,case=False)].copy()
 a['clase']=a.Genes.str.upper().map(lambda s:class0(set(s.split(';'))))
 a['nombre']=a['Stripped.Sequence'];a['marcada']=a['Modified.Sequence']!=a.nombre
 for k,f in [('actual',F/'uniprot_10090_revisado_isoformas.fasta.gz'),('original',file_mouse())]:
  tx=targets(f,a.nombre)
  a[k]=a.nombre.map(tx).map(class0)
 a['valida']=a.clase.eq(a.actual)&a.clase.eq(a.original)&a.clase.ne('otra')
 a['peptido']=pd.factorize(a.nombre.map(il))[0]+1
 a['ind_peptido']=a['peptido'].map(lambda x:'M'+str(x).zfill(2))
 return m,e,d,np.log2(x),q,a
def puentes(m,t,mode):
 x=t.dropna();u=m.loc[x.index]
 p1=u.type.eq('AT8');p2=u.type.eq('GVD');pc=u.type.eq('control')
 z=dict(AT8=p1.sum(),GVD=p2.sum(),ctrl=pc.sum())
 dif=[];base=[]
 for l in ['A','B']:
  i=u.cohort.eq(l)
  a=x[p1&i];b=x[p2&i];c=x[pc&i]
  z[l+'_AT8']=len(a);z[l+'_GVD']=len(b)
  z[l]=a.mean()-b.mean()
  dif.append(z[l]);base.append(b.mean()-c.mean())
  z[l+'_ctrl']=len(c)
 z['efecto']=np.mean(dif);z['GVD_control']=np.mean(base)
 if len(x)==len(m):res=calc(x.sort_index().to_numpy(),m)
 elif x.loc[u.type.ne('control')].count()==23:
  ar=t.reindex(m.index).to_numpy();res=calc(ar,m)
 else:res={}
 return {**z,**res}
def medcenter(m,x):
 return (x.T-x.T.groupby(m.cohort).transform('median')).T
def human(m,e,d,x,q):
 cov=[];rows=[]
 for i,h in d.iterrows():
  for modo,t in [('intensidad',x.loc[i]),('MSMS',x.loc[i].where(q.loc[i]=='MSMS'))]:
   r=puentes(m,t,modo)
   cov.append(dict(grupo=h.clase,referencia=h.coincide,valida=h.valida,modificada=h.marcada,ind_peptido=h.ind_peptido,base=h.peptido,modo=modo,conteo=t.count(),**r))
 save(cov,'eef_h_peptidos')
 assert set(d.clase)=={'A1_familia','A2','ambas'}
 a,b,c,l=ind(m);idx=np.r_[a,b,c,l]
 ref=e.dropna(axis=1).median(axis=1)
 for modo,amount in [('todos',x),('MSMS',x.where(q=='MSMS'))]:
  for filtr,sel in [('alguna',d.valida),('completa',d.valida&amount[idx].notna().all(axis=1)),('no_modif',d.valida&~d.marcada),('al_menos_mitad',d.valida&(amount[idx].notna().sum(axis=1)>=12))]:
   t=amount.loc[sel].copy()
   if not len(t):continue
   y=medcenter(m,t).groupby([d.loc[t.index,'clase'],d.loc[t.index,'peptido']]).median()
   z=y.groupby(level=0).median()
   for g in ['A2','A1_familia','ambas']:
    if g not in z.index:continue
    for how,w in [('bruto',z.loc[g]),('normalizado',z.loc[g]-ref)]:
     rows.append(dict(grupo=g,metodo=modo,filtro=filtr,medida=how,n_peptidos=len(y.loc[g]),**puentes(m,w,modo)))
   for den in ['A1_familia','ambas']:
    if 'A2' not in z.index or den not in z.index:continue
    t2=z.loc['A2']-z.loc[den]
    rows.append(dict(grupo='A2/'+den,metodo=modo,filtro=filtr,medida='cociente',n_peptidos=len(y.loc['A2'])+len(y.loc[den]),**puentes(m,t2,modo)))
 g=pd.read_csv(F/'PXD023199_AllProteinGroups.tsv',sep='\t',low_memory=False,index_col=False)
 ids=['Intensity_'+r for r in m.sample_id]
 g=g[g['Protein Decoy/Contaminant/Target'].eq('T')&g['Protein QValue'].lt(.01)]
 f=g[g.Gene.isin(['EEF1A2|EEF1A2','EEF1A1|EEF1A1P5'])]
 assert len(f)==2
 vals=np.log2(f[ids].to_numpy())
 p,r=[pd.Series(vals[f.Gene.str.startswith(k)][0]) for k in ['EEF1A2','EEF1A1']]
 for g,z in [('A2',p),('A1_familia',r),('A2/A1_familia',p-r)]:
  for how,t0 in [('bruto',z)]+([('normalizado',z-ref)] if '/' not in g else []):
   rows.append(dict(grupo=g,metodo='grupo_proteina',filtro='PRIDE',medida=how,n_peptidos=np.nan,**puentes(m,t0,how)))
 f=pd.DataFrame(rows);save(f,'eef_h_huella')
 return f
def mouse(m,e,d,x,q,a):
 u=a[(a['Q.Value']<=.01)&(a['PG.Q.Value']<=.01)]
 s=meta()
 col='Precursor.Normalised'
 raw=loadlong()
 g=raw[raw.Genes.isin(['Eef1a2','Eef1a1','Eef1a1;Eef1a2'])]
 pg=g.pivot(index='Run',columns='Genes',values=Q[0]).loc[s.index]
 pg.columns=['A1_familia','ambas','A2']
 assert pg.notna().all().all();pg=np.log2(pg)
 p=pg.copy()
 for j in ['A1_familia','ambas']:p['A2/'+j]=p.A2-p[j]
 def paired(z):
  a=z.copy();a.index=pd.MultiIndex.from_frame(s[['rep','batch','group']].astype({'batch':int}));return a
 sets=[('MaxLFQ',paired(p))]
 cov=[]
 for cond in ['t','g']:
  base=s[s.group.isin(['c',cond])].index
  data=u[u.Run.isin(base)&u.valida&(u[col]>0)]
  g=data.pivot(index='Run',columns='Precursor.Id',values=col).reindex(s.index)
  h=data.drop_duplicates('Precursor.Id').set_index('Precursor.Id').reindex(g.columns)
  for nome,ok in [('todos',g.loc[base].notna().all()),('sin_modificar',g.loc[base].notna().all()&~h.marcada)]:
   al=np.log2(g.loc[:,ok].astype(float));w=al-al.loc[base].median()
   z=w.T.groupby([h.clase,h.ind_peptido]).median();v=z.groupby(level=0).median().T
   for j in ['A1_familia','ambas']:v['A2/'+j]=v.A2-v[j]
   sets.append((nome+'_'+cond,paired(v)))
   if nome=='todos':
    for (m1,j1),cur in z.iterrows():
     t=paired(cur);diff=t.xs(cond,level='group')-t.xs('c',level='group')
     cov.append(dict(grupo=m1,ind_peptido=j1,brazo=cond,n=diff.count(),b=diff.mean(),positivos=(diff>0).sum(),lote1=diff.xs(1,level='batch').mean(),lote2=diff.xs(2,level='batch').mean()))
 save(cov,'eef_m_peptidos')
 from gvb_contraste import stats_set
 out=[]
 for k,z in sets:
  for cond in ['t','g']:
   if k!='MaxLFQ' and not k.endswith('_'+cond):continue
   d=z[z.index.get_level_values('group').isin(['c',cond])]
   r=stats_set(d,cond,False).rename_axis('grupo').reset_index().assign(brazo=cond,modelo=k.split('_'+cond)[0])
   r['holm']=holm(r.p7)
   out.append(r)
 save(pd.concat(out,ignore_index=True),'eef_m_huella')
 return pd.concat(out)
if __name__=='__main__':
 t=prep()
 h=human(*t[:5])
 print(h[h.filtro.isin(['PRIDE','completa'])][['grupo','metodo','filtro','medida','n_peptidos','AT8','GVD','efecto','p_signo_max']].round(5).to_string(index=False),flush=True)
 f=mouse(*t)
 print(f[f.brazo.eq('t')][['grupo','modelo','b','pos','sem1','sem2','p7','p14','p_sin_parejas']].round(5).to_string(index=False))
