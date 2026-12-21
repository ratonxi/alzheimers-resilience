from pep_pares import *
def annotate():
 fn=next(C.glob('pride_040*_Proteins.txt'))
 cache=C/'pep_hurst_desc.parquet'
 if not cache.exists():
  assert digest(fn)==fn.with_name(fn.name+'.miembro.tsv').read_text(encoding='UTF8').splitlines()[1].split('\t')[2]
  t=pd.read_csv(fn,sep='\t',usecols=['Accession','Description','Sequence','FASTA Title Lines'],low_memory=False)
  t.to_parquet(cache,index=False)
 t=pd.read_parquet(cache)
 print('registros',len(t),t.Accession.nunique(),flush=True)
 g=t.Description.str.extract(r'\bGN=([^ \t;]+)',expand=False).fillna(t['FASTA Title Lines'].str.extract(r'\bGN=([^ \t;]+)',expand=False))
 t['gen']=g
 genes=t.groupby('Accession').gen.first().to_dict()
 seq=t.groupby('Accession').Sequence.first().to_dict()
 extras=info_pos()
 z=tab('pep_cruce')
 entries=[]
 for name,m in extras[extras.senal.isin(z.senal)].groupby('senal'):
  a=m.ac.iloc[0];ids=set()
  for f in m['Protein Accessions']:ids.update(k.strip() for k in f.split(';'))
  ref=seq.get(a)
  ini=int(m.inicio.iloc[0]);end=int(m.fin.iloc[0])
  if isinstance(ref,str):good=(ref[ini-1:end]==m.Sequence.iloc[0])
  else:good=False
  allgenes=set(genes.get(k) for k in ids)
  known={s for s in allgenes if isinstance(s,str) and s}
  unknown=any(not isinstance(x,str) or not x for x in allgenes)
  matches=[(m.Sequence.iloc[0].replace('I','L') in seq[key].replace('I','L')) for key in ids if isinstance(seq.get(key),str)]
  entries.append(dict(senal=name,ac=a,gen=m.gen.iloc[0],localiza=good,alternativas=len(ids),todos_cubiertos=not unknown,
    n_seq=len(matches),acuerdan=sum(matches),genes=' '.join(sorted(known)),unitario=not unknown and len(known)==1))
 df=z.merge(pd.DataFrame(entries),on=['senal','gen','ac'],validate='one_to_one')
 assert len(df)==len(z)
 print(report(df[df.dosniveles&df.gen.isin(['TRAPPC3','PAFAH1B3','TXNRD1','ATAD1'])],'gen senal localiza alternativas todos_cubiertos n_seq acuerdan genes unitario'))
 print(df.groupby(['dosniveles','localiza','unitario']).size().to_dict())
 save(df,'pep_verificado')
if __name__=='__main__':annotate()
