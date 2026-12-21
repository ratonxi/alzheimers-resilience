from hurst_segmentos import *
from vgf_funcion import TARGETS
from origenes import public
EXTRA={'TMEM30A':'Q9NV96','ATP8A1':'Q9Y2Q0','PLD3':'Q8IV08','ATG9A':'Q7Z3C6','SNAP25':'P60880','SYP':'P08247','STX1A':'Q16623','SEPTIN5':'Q99719'}
VGFMAP=TARGETS|EXTRA
def fasta(item):
 gene,ac=item
 try:
  p=public('UniProt_'+ac+'.fasta','https://rest.uniprot.org/uniprotkb/'+ac+'.fasta',limit=200000,wait=25)
  s=p.read_text()
  assert s.startswith('>sp|'+ac+'|') and 'OS=Homo sapiens' in s.splitlines()[0]
  return gene,''.join(s.splitlines()[1:])
 except Exception as e:print(gene,ac,str(e)[:99],flush=True);return gene,''
def vscan():
 fn=next(C.glob('pride_040*PeptideGroups.txt'))
 cache=C/'hurst_graninas.parquet'
 if not cache.exists():
  hv=sha256();raw=[]
  terms=[i.encode() for i in VGFMAP.values()]+[('GN='+k+' ').encode() for k in VGFMAP]
  pattern=re.compile(b'|'.join(terms))
  with fn.open('rb',buffering=8*2**20) as f:
   line=f.readline();hv.update(line);raw.append(line)
   for i,L0 in enumerate(f):
    hv.update(L0)
    if pattern.search(L0[:2400]):raw.append(L0)
  assert hv.hexdigest()==fn.with_name(fn.name+'.miembro.tsv').read_text(encoding='UTF8').splitlines()[1].split('\t')[2]
  print('filas',i+1,len(raw)-1,flush=True)
  t=pd.read_csv(io.BytesIO(b''.join(raw)),sep='\t',low_memory=False)
  k=['Sequence','Annotated Sequence','Modifications','Confidence','Qvality q-value','# Protein Groups','# Proteins','# PSMs','Master Protein Accessions','Protein Accessions','Master Protein Descriptions']
  ll=[q for q in t if q.startswith(('Abundance: F','Abundances (Normalized): F','Abundances (Grouped): F'))]
  t=t[k+ll];t.to_parquet(cache,index=False)
 return pd.read_parquet(cache)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(4) as ex:seq=dict(ex.map(fasta,VGFMAP.items()))
 print({k:len(u) for k,u in seq.items() if u},flush=True)
 g=vscan()
 z=g['Master Protein Accessions'].str.split('-').str[0].map({v:k for k,v in VGFMAP.items()})
 print(z.value_counts(dropna=False).to_dict())
