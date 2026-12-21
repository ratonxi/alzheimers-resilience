"""GSE118553. Separar el efecto diagnóstico de la resistencia a igualdad de lesión."""
from pathlib import Path
import numpy as np,pandas as pd,sys,gzip,csv,hashlib
from scipy import stats
REF='SYP SYN1 SYT1 SNAP25 STXBP1'.split()
AUX='RAB3A RAB3B RAB3C RAB3D RAB3GAP1 RAB3GAP2 RIMS1 RIMS2 RPH3A FOS SST VGF SCG2 SCG3 PCSK2 CPE DDIT3 CAP2 GAD2 SLC32A1 CCK NELL2 RBMS3 TMSB4X NDRG4 RSRP1 NRN1 SYN2 SNAP91'.split()+REF
CT='Entorhinal_Cortex Temporal_Cortex Frontal_Cortex'.split()
CB='Cerebellum'
MARK={'neurona':'RBFOX3 ELAVL3 ELAVL4 MAP2 NEFL NEFM TUBB3 STMN2 ENO2 UCHL1',
      'glia':'AQP4 ALDH1L1 SLC1A3 GLUL MBP MOG MOBP PLP1 C1QA CX3CR1 AIF1',
      'inhibicion':'GAD1 SLC6A1 DLX1 DLX2 LHX6 ARX ERBB4 PVALB VIP',
      'rapidas':'SV2A VAMP2 SYNGR1 STX1A RAB3A CPLX1 STX1B PCLO BSN SYT7'}
VAR=['RPH3A_pre','V_VGF_vs_SCG','G_Granin_vs_SSV','S_SCG_vs_SSV','VGF_ves','RPH3A','VGF','SST','CAP2_vs_DDIT3']
HASH={'GSE118553_series_matrix.txt.gz':'2b039a1c0edb9f2adb7034ecdf26d824b235b826370df102b9327f5e3095432b','GPL10558.annot.gz':'c914fdbe1130906ce3b9c97f5a75280591c89c617c168fb687c641f683e76b45'}
def load(path):
 for k,h in HASH.items():assert hashlib.sha256((path/k).read_bytes()).hexdigest()==h
 tab=pd.read_csv(path/'GPL10558.annot.gz',sep='\t',skiprows=27,comment='!',low_memory=False)
 gene=tab[['ID','Gene symbol']].dropna().set_index('ID')['Gene symbol']
 gene=gene[gene.str.fullmatch('[A-Za-z0-9._-]+',na=False)]
 assert gene.index.is_unique
 code={};data=[];rows=[]
 with gzip.open(path/'GSE118553_series_matrix.txt.gz','rt',encoding='utf8')as f:
  for line in f:
   if line.startswith('!Sample_geo_accession'):code['sample']=next(csv.reader([line],delimiter='\t'))[1:]
   if line.startswith('!Sample_characteristics_ch1'):
    v=next(csv.reader([line],delimiter='\t'))[1:]
    code[v[0].split(':')[0]]=[s.split(':',1)[1].strip()for s in v]
   if line.startswith('!series_matrix_table_begin'):break
  cols=next(csv.reader([next(f)],delimiter='\t'))[1:]
  for line in f:
   if line.startswith('!series_matrix_table_end'):break
   key,a=line.split('\t',1);key=key.strip('"')
   if key in gene.index:
    data.append(np.fromstring(a,sep='\t'));rows.append(key)
 m=pd.DataFrame(code).set_index('sample').loc[cols].reset_index(drop=True)
 m=m.rename(columns={'disease state':'estado','tissue':'zona','individual':'persona'})
 m['sexo']=m.gender.eq('MALE').astype(float)
 m['age']=pd.to_numeric(m.age,errors='coerce')
 assert m.groupby('persona')[['age','sexo','estado']].nunique().max().max()==1
 m['n_rep']=m.groupby(['persona','zona']).zona.transform('size')
 x=pd.DataFrame(np.array(data).T,columns=rows)
 assert m.shape[0]==401 and np.isfinite(x.values).all()and x.to_numpy().max()<30
 g=gene.reindex(x.columns)
 z=x.T.groupby(g).mean().T
 print('Leídas',z.shape,len(g),flush=True)
 return m,z,x,g
def panels(z,x,g):
 d=z[z.columns.intersection(AUX)].copy()
 for name,lst in MARK.items():
  have=z.columns.intersection(lst.split())
  assert len(have)>=4
  d[name]=z[have].mean(axis=1)
 d['SSV5']=z[REF].mean(axis=1)
 d['SCG23']=(z.SCG2+z.SCG3)/2
 d['V_VGF_vs_SCG']=z.VGF-d.SCG23
 d['S_SCG_vs_SSV']=d.SCG23-d.SSV5
 d['G_Granin_vs_SSV']=d.S_SCG_vs_SSV+d.V_VGF_vs_SCG/3
 d['CAP2_vs_DDIT3']=z.CAP2-z.DDIT3
 d['VGF_ves']=z.VGF-d.SSV5
 d['RPH3A_pre']=z.RPH3A-d.SSV5
 d['RPH3A_otros']=z.RPH3A-d.rapidas
 d['VGF_RPH3A']=z.VGF-z.RPH3A
 add={}
 for k in ['RPH3A','RAB3B','RAB3A','NELL2','VGF','SCG23','CAP2','DDIT3','SST','GAD2']:
  if k not in d:continue
  add[k+'_SSV5']=d[k]-d.SSV5
  add[k+'_neurona']=d[k]-d.neurona
  for r in REF:
   add[k+'_sin_'+r]=d[k]-d[[t for t in REF if t!=r]].mean(axis=1)
  if k!='SCG23':
   for col in g.index[g==k]:
    add[k+'_'+col]=x[col]
    if k in ['RPH3A','RAB3B','VGF']:add[k+'_'+col+'_pre']=x[col]-d.SSV5
 for k in ['SCG2','SCG3']:add['VGF_'+k]=z.VGF-z[k]
 for k in ['RAB3A','RAB3C','RAB3D']:
  if k in d and 'RAB3B'in d:add['RAB3B_'+k]=z.RAB3B-z[k]
 d=pd.concat([d,pd.DataFrame(add)],axis=1)
 return d
def calc(y,t,X):
 n=len(y);M=np.column_stack([np.ones(n),t,X])
 assert np.linalg.matrix_rank(M)==M.shape[1]
 B=np.linalg.pinv(M);hat=M@B
 r=y-M@(B@y)
 df=n-M.shape[1]
 b=B[1]@y
 se=np.sqrt((r*r).sum(axis=0)/df*(B[1]@B[1]))
 robust=np.sqrt(((r*(B[1]/(1-hat.diagonal()))[:,None])**2).sum(axis=0))
 def p(v):return 2*stats.t.sf(np.abs(b)/np.maximum(v,1e-14),df)
 tcrit=stats.t.ppf(.975,df)
 return pd.DataFrame(dict(b=b,se=se,robusta=robust,p=p(se),hc3=p(robust),porcentaje=100*np.expm1(np.log(2)*b),li=100*np.expm1(np.log(2)*(b-tcrit*robust)),ls=100*np.expm1(np.log(2)*(b+tcrit*robust))))
def bh(p):return stats.false_discovery_control(p,method='bh')
def run(path,out,team=None):
 m,z,x,g=load(path)
 d=panels(z,x,g)
 info=['persona','estado','zona']
 m['rep']=m.n_rep.gt(1).astype(float)
 labels=['age','sexo','rep']
 q=pd.concat([m[info+labels],d],axis=1)
 base=q.groupby(info).mean().reset_index()

 corteza=base[base.zona.isin(CT)]
 media=corteza.groupby(['persona','estado']).mean(numeric_only=True).reset_index()
 completa=corteza.groupby('persona').zona.nunique()
 completas=media[media.persona.isin(completa.index[completa.eq(3)])]
 raw=q[q.zona.isin(CT)].groupby(['persona','estado']).mean(numeric_only=True).reset_index()
 cer=base[base.zona.eq(CB)].set_index('persona')
 tests=[];count=[];screen=[];mark=[];quality=[]
 t=base.groupby(['zona','estado']).agg(n=('persona','size'),edad=('age','mean'),mujeres=('sexo',lambda v:(v==0).sum()),rep=('rep','sum')).reset_index()
 t['arrays']=m.groupby(['zona','estado']).size().reindex(pd.MultiIndex.from_frame(t[['zona','estado']])).to_numpy()
 t.to_csv(out/'r7_londres_grupos.tsv',sep='\t',index=False)
 for k,l in MARK.items():
  for gt in l.split():mark.append(dict(tipo=k,gen=gt,sondas=(g==gt).sum()))
 for gt in set(AUX):mark.append(dict(tipo='panel',gen=gt,sondas=(g==gt).sum()))
 pd.DataFrame(mark).sort_values(['tipo','gen']).to_csv(out/'r7_londres_sondas.tsv',sep='\t',index=False)
 def compare(a,name,model,case='AsymAD',ctrl='AD',adj=None):
  a=a[a.estado.isin([case,ctrl])].reset_index(drop=True)
  assert a.persona.is_unique
  cat=a.estado.eq(case).to_numpy(float)
  X=a[['age','sexo']+(adj or [])].copy();X['age']=X.age.fillna(X.age.median())
  vals=calc(a[d.columns].to_numpy(),cat,X.to_numpy())
  return vals.assign(zona=name,modelo=model,contraste=case+'_vs_'+ctrl,senal=d.columns,n=len(a),n_asignadas=int(cat.sum()))
 def sub(a):
  ai=a.set_index('persona')
  j=ai.index.intersection(cer.index);aa=ai.loc[j].copy()
  assert aa.estado.equals(cer.loc[j].estado)
  aa[d.columns]=aa[d.columns]-cer.loc[j,d.columns]
  return aa.copy().reset_index()
 for name,a in [*list(base.groupby('zona')),('Cortical_SubjectMean',raw),('media_zonas',media),('tres_zonas',completas)]:
  print(name,len(a),flush=True)
  tests+=[compare(a,name,'base'),compare(a,name,'base','AD','control'),compare(a,name,'composicion',adj=['neurona','glia','inhibicion'])]
  if a.rep.std()>0:tests+=[compare(a,name,'ajustar_repetidas',adj=['rep']),compare(a[a.rep.eq(0)],name,'sin_repetidas')]
  if name!=CB:tests+=[compare(sub(a),name,'menos_cerebelo')]
 # Control del transcriptoma. Media de todas las sondas con nombre inequívoco, una media por persona en cada zona.
 for name in CT+[CB]:
  pick=m.zona.eq(name)&m.estado.isin(['AsymAD','AD'])
  Y=z[pick].groupby(m.loc[pick,'persona']).mean()
  a=base[base.zona.eq(name)].set_index('persona').loc[Y.index]
  t2=a.estado.eq('AsymAD').astype(float).to_numpy();X=a[['age','sexo']].to_numpy()
  h=calc(Y.to_numpy(),t2,X)
  h['gen']=Y.columns
  h['fdr_hc3']=bh(h.hc3)
  h['rango_hc3']=h.hc3.rank()
  h['rango_b_abs']=h.b.abs().rank(ascending=False)
  screen.append(h.assign(zona=name,n_genes=len(h)))
 zt=pd.concat(tests,ignore_index=True)
 # Las tres variables que son controles del mismo ajuste no tienen contraste interpretable como respuesta.
 zt=zt[~(zt.modelo.eq('composicion')&zt.senal.isin(['neurona','glia','inhibicion']))].copy()
 assess=zt.senal.isin(VAR)&zt.zona.isin(CT+['Cortical_SubjectMean'])&zt.modelo.eq('base')
 assert assess.sum()==72
 zt.loc[assess,'q_bh']=bh(zt.loc[assess,'p'])
 zt.loc[assess,'q_hc3']=bh(zt.loc[assess,'hc3'])
 if team:
  a=pd.read_parquet(team)
  s=a[a.source_dataset.str.startswith('GSE118553')].copy()
  s['contraste']=s.contrast.str.replace('_Preservation','',regex=False).str.replace('Control','control',regex=False)
  u=s.merge(zt[assess],left_on=['compartment_or_layer','contraste','signal'],right_on=['zona','contraste','senal'],validate='one_to_one')
  print('N coinciden',len(u),flush=True)
  assert len(u)==72
  for x0,y0 in [('n_total','n'),('pct_change','porcentaje'),('p_nominal','p'),('q_bh_within_modality','q_bh'),('effect_log2_or_r','b')]:
   err=np.abs(u[x0]-u[y0])
   quality.append(dict(variable=x0,n=len(err),max_error=err.max()))
  pd.DataFrame(quality).to_csv(out/'r7_londres_cotejo.tsv',sep='\t',index=False)
  print(quality)
 cc=pd.concat(screen,ignore_index=True)
 cc[cc.gen.isin(AUX)].to_csv(out/'r7_londres_rangos.tsv',sep='\t',index=False)
 zt.to_csv(out/'r7_londres_estimacion.tsv',sep='\t',index=False)
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3])if len(sys.argv)>3 else None)
