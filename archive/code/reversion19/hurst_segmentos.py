from hurst_canal import *
from uw_nerve import MAPP
from hashlib import sha256
import json
def scan():
 fn=next(C.glob('pride_040*PeptideGroups.txt'))
 cache=C/'hurst_seleccion.parquet'
 if not cache.exists():
  hv=sha256();raw=[]
  # Select annotated protein groups in a single pass. Keep peptide data in the research cache.
  terms=[b'Q9NPD7',b'A0A087WWT2',b'GN=NRN1 ',b'P02649',b'P05067',b'P10636',b'HDSGYEVHHQK',b'LVFFAEDVGSNK',b'LGADMEDVR',b'LGADMEDVCGR',b'GN=APOE ']
  terms+=[k.encode() for k,u in MAPP.items() if u.startswith('N')]
  for k in REFC['PRE']+REFC['AMPA']:terms.append(('GN='+k+' ').encode())
  terms.extend(s.encode() for s in REF_ACC['PRE']+REF_ACC['AMPA'])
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
def nrpep(t):
 return t[t['Master Protein Accessions'].isin([HNR,NR])|t.Sequence.isin([q for q,v in MAPP.items() if v.startswith('N')])].copy()
def qq(t,method='Abundances (Normalized)'):
 h=list(t);mp=mapping(h,method);d=key_file()
 assert set(mp)==set(d.index)
 y=t.iloc[:,[mp[t] for t in d.index]].apply(pd.to_numeric,errors='coerce').T
 y.index=d.index;return y.where(y.gt(0))
def coverage():
 t=scan()
 g=nrpep(t);u=qq(g)
 print('NR',len(g),flush=True)
 d=key_file()
 for i,r in g.iterrows():
  print(MAPP.get(r.Sequence,'otro'),r['Master Protein Accessions'],r['Confidence'],r['# Protein Groups'],r['# Proteins'],r['# PSMs'],int(u.loc[d.alta,i].notna().sum()),str(r.Modifications)[:78])
 for key in ['LGADMEDVR','LGADMEDVCGR','LVFFAEDVGSNK','HDSGYEVHHQK','IGSLDNITHVPGGGNK']:
  sub=t[t.Sequence.eq(key)];v=qq(sub) if len(sub) else None
  print(key[:6],len(sub),v.loc[d.uso].count().to_list() if v is not None else '-')
if __name__=='__main__':coverage()
