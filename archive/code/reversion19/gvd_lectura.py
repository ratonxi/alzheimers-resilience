from ovillos_referencia import *
from gvd_cotas import one
def peptide0():
 f=F/'PXD023199_AllQuantifiedPeptides.tsv'
 if not f.exists():get('023199','AllQuantifiedPeptides.tsv',limit=675000000)
 checks=(F/'PXD023199_checksum.txt').read_text(encoding='UTF8').splitlines()
 line=[v for v in checks if 'AllQuantifiedPeptides.tsv' in v]
 assert len(line)==1 and hashlib.sha1(f.read_bytes()).hexdigest()==line[0].split()[-1]
 q=pd.read_csv(f,sep='\t',low_memory=False)
 m,e=read_raw()
 ids=['Intensity_'+p for p in m.sample_id];st=['Detection Type_'+p for p in m.sample_id]
 assert len(q)==19868==q.Sequence.nunique()
 def ug(g):
  if not isinstance(g,str):return None
  p=re.split(r'[;|]',g)
  return p[0] if len(set(p))==1 and p[0] in e.columns else None
 genes=q['Gene Names'].map(ug)
 keep=genes.notna()
 raw=q[ids].to_numpy(dtype=float);det=q[st].to_numpy()
 assert np.array_equal(raw>0,(det=='MSMS')|(det=='MBR'))
 valid=raw>0
 xx=pd.DataFrame(np.log2(np.where(valid,raw,np.nan)),columns=m.index)
 split=q['Base Sequence'].map(lambda x:hashlib.sha256(str(x).encode('utf-8')).digest()[0]%2)
 ann=pd.DataFrame({'gen':genes,'seq':q['Base Sequence'],'mitad':split,'unmod':q['Base Sequence']==q['Sequence']})
 dd=ann[keep].groupby('seq').gen.nunique()
 # Descartar también las asignaciones en conflicto después de quitar modificaciones.
 keep&=ann.seq.map(dd).eq(1)
 info=pd.DataFrame({'N_gen':e.notna().sum(axis=1),'N_pep':valid.sum(axis=0),'N_MSMS':(det=='MSMS').sum(axis=0),'N_MBR':(det=='MBR').sum(axis=0),'MBR_pct':100*(det=='MBR').sum(axis=0)/valid.sum(axis=0),'med_gen':e.median(axis=1),'med_pep':xx.median(axis=0),'log_suma':np.log2(np.nansum(raw,axis=0)),'orden':m.shortname.str.extract(r'^(.*)_(\d+)_(\w+)$')[1].astype(int)})
 return m,ann[keep],xx[keep],pd.DataFrame(det=='MSMS',columns=m.index)[keep],info,int(keep.sum())
def calc(y,m):
 i=ind(m);q=one(*[y[u] for u in i])
 for cond in ['AT8','GVD']:
  if not np.isfinite(y[m.type=='control']).all():continue
  t=permctrl(m,y,cond)
  q.update({cond+'_'+k:v for k,v in t.items()})
 return q
def score(mx,m,w):
 g=mx.columns.intersection(w.dropna().index)
 ww=st(w[g].to_numpy())
 y=mx[g].to_numpy()@ww/(len(g)-1)
 assert len(ww)>5
 u=ind(m);a,b,c,d=u
 assert np.isfinite(y[np.r_[a,b,c,d]]).all()
 scores={}
 for k,i,j in [('A',a,b),('B',c,d)]:
  scores.update({k+'_pares':len(i)*len(j),k+'_menores':int((y[i,None]<y[None,j]).sum()),k+'_margen':y[j].min()-y[i].max()})
 return y,dict(genes=len(ww),**scores,**calc(y,m))
def paneldata(m,ann,x,ms,idx,name):
 w=x[idx]
 if name=='msms_solo':w=w.where(ms[idx])
 ok=w.notna().all(axis=1)
 if name=='sin_modificar':ok&=ann.unmod
 if name in ['mitad0','mitad1']:ok&=ann.mitad.eq(int(name[-1]))
 if name=='msms_mitad':ok&=ms[idx].mean(axis=1)>=.5
 if name=='msms_cada_lote':
  for batch in ['A','B']:
   j=m.loc[idx];u=j.index[j.cohort==batch]
   ok&=ms[u].sum(axis=1)>=2
 if name in ['deteccion','MBR']:
  w=ms[idx].astype(float) if name=='deteccion' else (x[idx].notna()&~ms[idx]).astype(float)
  ok=x[idx].notna().sum(axis=1).gt(0)
 f=ann.loc[ok]
 if name=='dos_peptidos':
  counts=f.groupby('gen').seq.nunique()
  f=f[f.gen.isin(counts[counts>=2].index)]
 npep=len(f);nbase=f.seq.nunique()
 if not npep:return None,0,0
 z=w.loc[f.index]
 ref=z.T.groupby(m.loc[idx,'cohort']).transform('median').T
 z=z-ref
 h=z.groupby(f.gen).median().T.reindex(m.index)
 return h,npep,nbase
def go():
 m,ann,x,ms,cov,selected=peptide0()
 refs0=gr();entries=[];coverage=[];links=[]
 u=ind(m)
 for tag,idx in [('todos',m.index.to_numpy()),('lesion',np.sort(np.concatenate(u)))]:
  for how in ['principal','dos_peptidos','sin_modificar','mitad0','mitad1','msms_mitad','msms_cada_lote','msms_solo','deteccion','MBR']:
   h,pep,base=paneldata(m,ann,x,ms,idx,how)
   offer=dict(cobertura=tag,modelo=how,sujetos=len(idx),seleccionables=selected,peptidos=pep,bases=base,proteinas=0 if h is None else h.shape[1])
   coverage.append(offer)
   if h is None:continue
   for ref in STRUCT:
    w=refs0[ref].dropna();count=len(h.columns.intersection(w.index))
    if count<30:continue
    y,rec=score(h,m,w)
    entries.append(offer|dict(referencia=ref,**rec))
    if tag=='todos' and how=='principal':cov[ref]=y
 q=pd.DataFrame(entries)
 q['holm']=holm(q.p_signo_max)
 for tag in ['lesion','todos']:
  for how in ['principal','dos_peptidos','mitad0','mitad1']:
   take=(q.cobertura==tag)&(q.modelo==how)
   if take.sum()==4:q.loc[take,'holm4']=holm(q.loc[take,'p_signo_max'])
 save(q,'gvd_peptidos');save(coverage,'gvd_cobertura_pep')
 m,e=read_raw();y0,_=score(e.dropna(axis=1),m,refs0.SP)
 cov['SP_797']=y0
 qc=[]
 for key,y in cov.items():
  rr=calc(y.to_numpy(),m)
  qc.append(dict(rasgo=key,**rr))
 for (batch,cond),p in m.groupby(['cohort','type']):
  for key,y in cov.items():
   r=y.loc[p.index];links.append(dict(lote=batch,grupo=cond,rasgo=key,n=len(r),media=r.mean(),mediana=r.median(),sd=r.std()))
 save(links,'gvd_metodo');save(qc,'gvd_calidad')
 cov.to_parquet(C/'gvd_cov.parquet')
 print(report(q[q.referencia.eq('SP')&q.cobertura.eq('todos')],'modelo peptidos genes A_menores B_menores b_min b_max p_signo_max holm4 holm',6))
 print(report(pd.DataFrame(qc),'rasgo b_min b_max p_signo_max',5))
 print(pd.DataFrame(coverage).query("modelo=='msms_solo'").to_string(index=False))
if __name__=='__main__':go()
