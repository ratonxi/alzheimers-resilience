from glun_tejido import *
from pep_pares import collect,book,REGIONS,l2,common,hurst_path,qq,pairs,mix
import bisect
from functools import lru_cache
import gzip
def fmt(s):return s.upper().replace('I','L')
def fast(items):
 z={}
 for v in items:
  if v.startswith('>'):
   k=v.split('|')[1];gn=re.search(r' GN=(\S+)',v)
   z[k]=[gn[1] if gn else '-'+k,'']
  else:
   if v.strip():z[k][1]+=fmt(v.strip())
 return z
@lru_cache(None)
def refs():
 with gzip.open(F/'uniprot_9606_revisado_isoformas.fasta.gz','rt') as f:raw=fast(f)
 old={k for k,(g,s) in raw.items() if g=='GRIN1'}
 assert len(old)==7
 for fn in ['hom_9606_fasta.fasta','UniProt_Q5VSF9.fasta']:
  for k,v in fast((F/fn).read_text().splitlines()).items():
   assert k not in raw or raw[k]==v
   raw[k]=v
 cum=np.cumsum([len(x[1])+1 for x in raw.values()])
 labels=list(raw);S='|'.join(t[1] for t in raw.values())
 short={k for k,(g,s) in raw.items() if g=='HOMER1' and len(s)<=224}
 large={k for k,(g,s) in raw.items() if g=='HOMER1' and len(s)>224}
 assert len(short)+len(large)==11
 return raw,cum,labels,S,short,large,old
@lru_cache(None)
def cls(p,gen):
 raw,cum,labels,S,short,large,old=refs()
 p=fmt(p)
 if not re.fullmatch('[A-Z]+',p):return {}
 hit={labels[bisect.bisect_right(cum,m.start())] for m in re.finditer(p,S)}
 poses=['Q86YM7'] if gen=='HOMER1' else ['Q05586-5','Q05586','Q5VSF9']
 target=next((k for k in poses if k in hit and raw[k][1].count(p)==1),None)
 if not target:return {}
 members={raw[k][0] for k in hit}
 i=raw[target][1].index(p)+1;j=i+len(p)-1
 if gen=='HOMER1':
  sub='H_largo' if not hit&short else 'H_mixto'
  info=dict(n_cortas=len(hit&short),n_largas=len(hit&large),comun=bool(hit>=short|large),rev=bool({'Q86YM7','Q86YM7-2','Q86YM7-3'}<=hit))
 else:
  sub='G_comun' if {'Q5VSF9','Q05586-5'}<=hit else 'G_uno'
  info=dict(n_cortas=0,n_largas=0,comun=bool(old|{'Q5VSF9'}<=hit),rev=old<=hit)
 return dict(gen=gen,ac=target,ini=i,fin=j,aa=len(p),valida=members=={gen},clase=sub,totalformas=len(hit),otras=len(members-{gen}),**info)
def ch():
 z=pd.read_parquet(hurst_path(),filters=[('Master Protein Accessions','in',['Q05586-5','Q5VSF9; Q05586-5','Q5VSF9','Q86YM7'])])
 assert len(z)==93
 d=common('Chicago');y=np.log2(qq(z))
 assert y.index.equals(d.index)
 y=y.sub(d.med,axis=0)
 base=y.loc[d.ref].copy().set_axis(d.loc[d.ref,'lote'].to_numpy(),axis=0)
 y-=base.loc[d.lote].set_axis(y.index,axis=0)
 notes=[]
 for i,h in z.iterrows():
  g='HOMER1' if h['Master Protein Accessions']=='Q86YM7' else 'GRIN1';r=cls(h.Sequence,g)
  if not r:raise ValueError((g,i))
  clean=not bool(re.search('Oxidation|Deamidat|Acetyl',str(h.Modifications),re.I))
  notes.append(dict(id0=i,**r,seq=fmt(h.Sequence),bruto=h['Master Protein Accessions'],alta=h.Confidence=='High',limpia=clean,psm=h['# PSMs'],n=y.loc[d.alta,i].count(),t=d.alta.sum()))
 a=pd.DataFrame(notes)
 a=a.sort_values(['seq','alta','limpia','n','psm','id0'],ascending=[True,False,False,False,False,True]).drop_duplicates('seq')
 a=a.sort_values(['clase','fin','ini'],ascending=[True,True,False]).reset_index(drop=True)
 a['marca']=['CH%02d'%j for j in range(len(a))]
 a['apta']=a.alta&a.limpia&a.valida
 x=y[a.id0].copy();x.columns=a.marca.to_list()
 out={}
 for name,u in zip(['BA37','BA6','BA37-BA6'],pairs(d.join(x))):
  t=mix(u)
  ref=pd.read_parquet(C/('gf_'+name+'.parquet'))
  assert np.allclose(t['libre'],ref.libre) and np.allclose(t.NRN1,ref.NRN1) and np.allclose(t.APP17solo,ref.APP17solo)
  out[name]=t[x.columns].reset_index(drop=True).copy()
 return a,out
def uw(reg,src):
 d=collect(reg)
 p=C/('uw_'+REGIONS[reg]+'-pepGrp.batchadj.csv')
 a=pd.read_csv(p,index_col=0)
 tbl=book()[list(REGIONS).index(reg)]
 ids=pd.DataFrame(tbl[1:],columns=tbl[0])['Sample Label']
 raw,signals,q,qidx=l2(reg)
 qc=pd.read_parquet(C/('gf_'+reg+'.parquet'))
 assert np.allclose(d.loc[d.alta,'NRN1'],qc.NRN1) and np.allclose(d.loc[d.alta,'rad'],qc.libre)
 notes=[];z={};v={}
 for j,k in enumerate(a.index):
  if not re.search(r'\|(?:Q86YM7|Q05586|Q5VSF9)\|',k):continue
  ac=k.split('|')[1];gen='HOMER1' if ac=='Q86YM7' else 'GRIN1'
  key=k.split(' @ ')[0]
  s=re.sub(r'\[.+?\]','',key)
  r=cls(s,gen)
  if not r:raise ValueError('Sin referencia '+str(j))
  val=a.loc[k,ids].astype(float).reset_index(drop=True).replace(0,np.nan)
  clean=not re.search('Oxidation|Deamidat|Acetyl',key,re.I)
  row=dict(id0=j,**r,seq=fmt(s),bruto=ac,alta=True,limpia=clean,psm=np.nan,n=val[d.alta].count(),t=d.alta.sum(),una=', ' not in k,multiple='[' in key)
  notes.append(row);z[j]=val[d.alta].reset_index(drop=True)
  match=raw[raw.prot.eq(ac)&raw.secuencia.eq(s)].index
  if len(match)==1:v[j]=pd.Series(signals[match.item()]).loc[d.alta].reset_index(drop=True)
 m=pd.DataFrame(notes).sort_values(['seq','una','limpia','n','multiple','id0'],ascending=[True,False,False,False,True,True]).drop_duplicates('seq').sort_values(['clase','fin','ini'],ascending=[True,True,False]).reset_index(drop=True)
 m['apta']=m.una&m.limpia&m.valida
 w=src.set_index('seq').marca
 m['marca']=m.seq.map(w).fillna(pd.Series(['WA%02d'%i for i in range(len(m))]))
 cols=m.set_index('id0').marca
 x=pd.DataFrame(z).reindex(columns=m.id0).rename(columns=cols);y=pd.DataFrame(v).reindex(columns=m.id0).rename(columns=cols)
 assert len(x)==len(qc)==len(y)
 return m,x,y
def choose(t):
 out=[]
 for k,h in t.sort_values(['clase','fin','ini'],ascending=[True,True,False]).groupby('clase'):
  end=0
  for r in h.itertuples():
   if r.ini<=end:continue
   end=r.fin;out.append(r.marca)
 return out
def store0():
 h,s=ch()
 a0=[];samples={k:(h,x) for k,x in s.items()}
 for reg in UW:
  m,x,y=uw(reg,h)
  samples[reg]=m,x
  samples[reg+'_raw']=m,y
 for k,(m,x) in samples.items():
  g=m.set_index('marca').copy()
  assert set(g.index)==set(x.columns) and g.index.is_unique
  g['completa']=x.notna().all()
  g['muestras']=x.count()
  g['esperadas']=len(x)
  ok=g.apta&g.completa
  g['escogida']=g.index.isin(choose(g.loc[ok].reset_index()))
  g['area']=k
  a0.append(g.reset_index().drop(columns=['seq','id0']))
  x.to_parquet(C/('glu_pep_'+k+'.parquet'),index=False)
 a=pd.concat(a0,ignore_index=True);save(a,'glu_pep')
 print(a[a.escogida].groupby(['area','clase']).size().unstack().fillna(0).to_string())
 print(a.query("area=='BA37'").groupby(['gen','clase'])[['comun','valida','apta','completa','escogida']].sum())
if __name__=='__main__':store0()
