from gvd_hipocampo import *
MOUSE,RAT=10090,10116
STRUCT=['SP','Soma','Rata','Humano']
SYN='SYP SYN1 SYN2 SYT1 RAB3A SV2A SV2B SNAP25 CPLX1 STX1A STXBP1 SYNGR1 SLC17A7 BSN VAMP2'.split()
CHR='H2AZ1 MACROH2A1 HIST1H1B H1-0 H1-1 H1-2 H1-3 H1-4 H1-5 H2AX H2AFX H3-3A H3-3B H3F3A H3F3B H3C1 H4C1 HMGB1 HMGB2 HNRNPU LMNA LMNB1 LMNB2 LAP2 SNRNP70 RBFOX3 SFPQ NCL NPM1 PCNA SMARCA4'.split()
@lru_cache(None)
def mapper0(species):
 u='https://www.informatics.jax.org/downloads/reports/'
 d=pd.read_csv(public('HOM_AllOrganism.rpt',u+'HOM_AllOrganism.rpt',limit=186000000),sep='\t',low_memory=False)
 a=[]
 for sp in [species,9606]:
  q=d.loc[d['NCBI Taxon ID'].eq(sp),['DB Class Key','Symbol']].dropna().drop_duplicates()
  q=q[~q['DB Class Key'].duplicated(keep=False)&~q.Symbol.duplicated(keep=False)].set_index('DB Class Key').Symbol
  a.append(q.str.upper() if sp!=9606 else q)
 h=pd.concat(a,axis=1).dropna();h.columns=['original','gen']
 if species==MOUSE:
  c=pd.read_csv(public('HOM_ProteinCoding.rpt',u+'HOM_ProteinCoding.rpt'),sep='\t',header=None)
  z=pd.DataFrame({'original':c[1].str.upper(),'gen':c[4]})
  h=h.merge(z.drop_duplicates(),on=['original','gen'],how='inner')
 h=h[~h.original.duplicated(keep=False)&~h.gen.duplicated(keep=False)]
 return h.set_index('original').gen
def book(k,j,q=0,col='Genes'):
 v=new(str(k),j).get_sheet_by_index(q).to_python()
 i=next(i for i,s in enumerate(v[:12]) if col in s)
 return pd.DataFrame(v[i+1:],columns=v[i])
def single(s):
 g=str(s).strip().split(';')
 return g[0] if len(set(g))==1 and re.fullmatch('[A-Za-z0-9._-]+',g[0]) else None
def grouped(d,name,species=None):
 name=name.map(single)
 if species:name=name.str.upper().map(mapper0(species))
 return d.apply(pd.to_numeric,errors='coerce').replace([np.inf,-np.inf],np.nan).groupby(name).median()
def strata():
 d=book(12381143,2,2)
 cols=['SP','SO','SR','SLM']
 x=grouped(d[['log2fc_'+v for v in cols]],d.Genes,MOUSE)
 x.columns=cols
 return x
def soma():
 d=book(5605627,0,0,'gene_name')
 t=d[d.Proteomics_peptide_filter.eq(True)].copy()
 x=grouped(t[['Proteomics_log2FC_Neurite_Soma','rzRNA_log2FC_Neurite_Soma','RiboSeq_log2FC_Neurite_Soma','Proteomics_log2_mean_LFQ_Neurite','Proteomics_log2_mean_LFQ_Soma','gene_width','CDS_width']],t.gene_name,MOUSE)
 x.columns=['Soma','soma_rna','soma_ribo','media_N','media_S','long_gene','long_cds']
 for k in ['Soma','soma_rna','soma_ribo']:x[k]=-x[k]
 x['ab_2017']=(x.media_N+x.media_S)/2
 assert x.Soma.corr(x.media_S-x.media_N)>.95
 return x
def rat():
 d=book(12337303,2,1);cols=[c for c in d if c.startswith('lys_')]
 assert len(cols)==10
 x=grouped(d[cols],d.Genes,RAT)
 a=x.loc[:,x.columns.str.startswith('lys_soma_')];b=x.loc[:,x.columns.str.startswith('lys_dend_')]
 return pd.DataFrame({'Rata':(a.mean(axis=1)-b.mean(axis=1)).where((a.count(axis=1)>=3)&(b.count(axis=1)>=3)),'ab_2025':x.mean(axis=1)})
def human():
 d=book(6456870,1,0,'Gene names')
 assert set(['Reverse','Potential contaminant','Only identified by site']).issubset(d)
 use=~d[['Reverse','Potential contaminant','Only identified by site']].eq('+').any(axis=1)
 d=d.loc[use].copy()
 z={}
 for fmt in ['LFQ intensity ','Intensity ']:
  tags=['Purkinje Cap SP3 ','Molecular Cap SP3 TFE ','Molecular Cap SP3 RIPA ','Molecular Buffer SP3 TFE ','Betz Cap SP3 ']
  cols={tag:[c for c in d if c.startswith(fmt+tag)] for tag in tags}
  assert all(len(v)==3 for v in cols.values()),[c for c in d if c.startswith(fmt)][:22]
  all0=sum(list(cols.values()),[])
  x=grouped(d[all0],d['Gene names'])
  x=np.log2(x.where(x>0))
  x=x-x.median(axis=0)
  mean={k:x[v].mean(axis=1).where(x[v].count(axis=1)>=2) for k,v in cols.items()}
  for j,key in [(1,'Humano'),(2,'Pur_RIPA'),(3,'Pur_buffer'),(4,'Pur_Betz')]:
   label=key+('' if fmt.startswith('LFQ') else '_raw')
   z[label]=mean[tags[0]]-mean[tags[j]]
 return pd.DataFrame(z)
EXTERNAL=C/'ovillos_referencia_externa.parquet'
def structures():
 x=pd.concat([strata(),soma(),rat(),human()],axis=1)
 x.index.name='gen'
 x.to_parquet(EXTERNAL)
 return x
def gr():
 return pd.read_parquet(EXTERNAL) if EXTERNAL.exists() else structures()
def check():
 x=structures()
 rows=[]
 for col in x:
  z=x[col].dropna()
  if not len(z):continue
  p=z.reindex(SYN).dropna();t=z.reindex(CHR).dropna()
  rows.append(dict(panel=col,n=len(z),media=z.mean(),sd=z.std(),mediana=z.median(),n_sin=len(p),n_nuc=len(t),sinapsis=p.median(),nucleo=t.median(),**{k+'__r':z.corr(x[k]) for k in STRUCT}))
 s=pd.DataFrame(rows)
 save(s,'ovillos_estructura');save(x.reset_index(),'ovillos_referencia')
 print(len(mapper0(MOUSE)),len(mapper0(RAT)))
 print(report(s,'panel n sd n_sin n_nuc sinapsis nucleo SP__r Soma__r Rata__r Humano__r',3))
if __name__=='__main__':check()
