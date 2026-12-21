"""Cotejar en hg19 las regiones interrogadas por las cuatro sondas comerciales, sin publicar secuencias."""
from r6_nuevas_fuentes import *
import numpy as np,pandas as pd,io,tarfile
from base import save,tab
def down():
 files={'ucsc_19ncbiRefSeq.txt.gz':'https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/ncbiRefSeq.txt.gz',
        'ucsc_19affyU133Plus2.txt.gz':'https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/affyU133Plus2.txt.gz',
        'hgu133plus2probe_2.18.0.tar.gz':'https://bioconductor.org/packages/3.24/data/annotation/src/contrib/hgu133plus2probe_2.18.0.tar.gz',
        'ucsc_19NRXN3.json':'https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr14;start=78635715;end=80335634'}
 for name,u in files.items():
  p=public(name,u,root=P,wait=45);assert digest(p)==pd.read_csv(str(p)+'.origen.tsv',sep='\t').sha256.iat[0]
 if not (P/'commercial_probe.parquet').exists():
  import rdata
  f=tarfile.open(P/'hgu133plus2probe_2.18.0.tar.gz');a=f.extractfile('hgu133plus2probe/data/hgu133plus2probe.rda').read()
  d=rdata.read_rda(io.BytesIO(a))['hgu133plus2probe']
  assert d.shape==(604258,6)
  d.to_parquet(P/'commercial_probe.parquet')
def mapping():
 down()
 st=78635715
 ref=json.loads((P/'ucsc_19NRXN3.json').read_bytes())['dna'].upper()
 assert len(ref)==80335634-st
 ann=[r.strip().split('\t')for r in gzip.open(P/'ucsc_19ncbiRefSeq.txt.gz','rt')if '\tNRXN3\t'in r]
 assert all(r[2:4]==['chr14','+']for r in ann)
 lookup={}
 for v in ann:
  u=v[1]
  pos=np.concatenate([np.arange(int(i),int(j))for i,j in zip(v[9].split(',')[:-1],v[10].split(',')[:-1])])
  seq=''.join(ref[i-st]for i in pos)
  lookup[u]=(seq,pos,int(v[6]),int(v[7]))
 v=pd.read_parquet(P/'commercial_probe.parquet')
 a=tab('r6_somas_4757_sondas')
 b=a[(a.modo=='cuantil')&(a.gen=='NRXN3')];assert len(b)==4
 m=v[v['Probe.Set.Name'].isin(b.sonda)]
 rows=[]
 for probe,w in m.groupby('Probe.Set.Name',observed=True):
  for j,seq in enumerate(w.sequence):
   assert len(seq)==25
   both=[seq,seq.translate(str.maketrans('ACGT','TGCA'))[::-1]]
   for u,(s,ix,lo,hi)in lookup.items():
    match=[(k,d.start())for k,r in enumerate(both)for d in re.finditer(r,s)]
    assert len(match)<=1
    z=dict(sonda=probe,indice=j+1,transcrito=u)
    if not match:
     rows.append(dict(**z,region='no_asignada'));continue
    k,j0=match[0];sites=ix[j0:j0+25]
    reg=('no_codificante'if lo==hi else '3UTR'if min(sites)>=hi else '5UTR'if max(sites)<lo else 'CDS'if min(sites)>=lo and max(sites)<hi else 'mixta')
    rows.append(dict(**z,region=reg,orientacion=k,ini0=sites.min(),fin_excl=sites.max()+1,empalme=int(sites.max()-sites.min()!=24)))
 d=pd.DataFrame(rows)
 assert d.transcrito.nunique()==12 and d.sonda.nunique()==4
 save(d,'r6_somas_4757_asignacion')
 print(d.groupby(['sonda','region']).size(),flush=True)
 f=d[d.region.ne('no_asignada')]
 print(f.groupby('sonda').agg(oligos=('indice','nunique'),refseq=('transcrito','nunique'),posiciones=('ini0','nunique'),ini=('ini0','min'),fin=('fin_excl','max')))
 print(f.groupby(['sonda','transcrito']).size().unstack().to_numpy())
if __name__=='__main__':mapping()
