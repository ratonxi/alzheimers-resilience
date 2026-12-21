from r6_somas_sondas import *
from r6_somas_cruce import calc
from r6_somas_4757 import normal,data,paired
from scipy import stats
def rev(s):
 return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def compare(z,name='cuantil'):
 d=z.copy()
 p=list(z.columns)
 assert len(p)==2 and p[0].startswith('209006') and p[1].startswith('209007')
 d['media']=(z[p[0]]+z[p[1]])*.5
 d['primera_menos_segunda']=z[p[0]]-z[p[1]]
 r=calc(d).reset_index(names='medida')
 r=r.assign(modo=name,r=stats.spearmanr(z[p[0]],z[p[1]]).statistic)
 return r
def map_probes():
 f=P/'ucsc_19ncbiRefSeq.txt.gz'
 ann=[v.strip().split('\t')for v in gzip.open(f,'rt')if '\tRSRP1\t'in v]
 assert len(ann)==20 and all(r[2:4]==['chr1','-']for r in ann)
 lo=min(int(v[4])for v in ann);hi=max(int(v[5])for v in ann)
 url=f'https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr1;start={lo};end={hi}'
 p=public('ucsc_19RSRP1.json',url,root=P,wait=45)
 assert digest(p)==pd.read_csv(str(p)+'.origen.tsv',sep='\t').sha256.iat[0]
 ref=json.loads(p.read_bytes())['dna'].upper()
 assert len(ref)==hi-lo
 probes=sorted(tab('r6_rsrp_sondas').query('gen=="RSRP1" and modo=="cuantil"').sonda)
 v=pd.read_parquet(P/'commercial_probe.parquet')
 m=v[v['Probe.Set.Name'].isin(probes)]
 assert len(m)==22
 out=[]
 for row in ann:
  g=row[1];left=int(row[6]);right=int(row[7])
  pos=np.concatenate([np.arange(int(i),int(j))for i,j in zip(row[9].split(',')[:-1],row[10].split(',')[:-1])])
  seq=rev(''.join(ref[i-lo]for i in pos))
  pos=pos[::-1]
  assert len(pos)==len(seq)
  for probe,w in m.groupby('Probe.Set.Name',observed=True):
   for j,oligo in enumerate(w.sequence):
    assert len(oligo)==25
    hits=[(k,d.start())for k,r in enumerate([oligo,rev(oligo)])for d in re.finditer(r,seq)]
    assert len(hits)<=1
    z=dict(sonda=probe,indice=j+1,transcrito=g,codificante=int(g.startswith('NM_')),longitud=len(pos),asignado=len(hits))
    if not hits:out.append(dict(**z,region='no_asignada'));continue
    k,j0=hits[0];sites=pos[j0:j0+25]
    reg=('no_codificante'if left==right else '5UTR'if min(sites)>=right else '3UTR'if max(sites)<left else 'CDS'if min(sites)>=left and max(sites)<right else 'mixta')
    out.append(dict(**z,region=reg,orientacion=k,ini0=sites.min(),fin_excl=sites.max()+1,empalme=int(sites.max()-sites.min()!=24),distancia3=len(pos)-j0-25))
 a=pd.DataFrame(out)
 save(a,'r6_rsrp_posiciones')
 print(a.groupby(['sonda','region']).size(),flush=True)
 f=a[a.asignado.eq(1)]
 print(f.groupby('sonda').agg(oligos=('indice','nunique'),refseq=('transcrito','nunique'),ini=('ini0','min'),fin=('fin_excl','max'),d3mi=('distancia3','min'),d3ma=('distancia3','max')))
 print(a.groupby(['transcrito','sonda']).asignado.sum().unstack().value_counts())
 x,g=data()
 rows=[]
 for key in ['cuantil','log','centro','rango']:
  a,b=paired(normal(np.log2(x),key).loc[probes])
  rows.append(compare(a-b,key))
 t=pd.concat(rows);t.loc[t.modo.eq('rango'),'delta']=np.nan
 save(t,'r6_rsrp_diferencia_sondas')
 print(t[t.modo.eq('cuantil')]['medida delta p fneg r'.split()].round(4).to_string(index=False))
if __name__=='__main__':map_probes()
