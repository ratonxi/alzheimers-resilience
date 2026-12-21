from r6_nuevas_lee import *
from r6_geo_in import old,tarfile,gzip,io,re
k='GSE129308'
LOC=OLD/'cohortes'/k
NUEVO=P/'somas'
NUEVO.mkdir(exist_ok=True)
def source129():
 meta={}
 with gzip.open(LOC/(k+'_series_matrix.txt.gz'),'rt')as f:
  for line in f:
   if not line.startswith('!Sample_'):continue
   key,*v=line.strip().replace('"','').split('\t')
   if key.endswith('characteristics_ch1'):continue
   meta[key]=v
 with tarfile.open(LOC/(k+'_RAW.tar'),'r:')as tar:
  for code,title in zip(meta['!Sample_geo_accession'],meta['!Sample_title']):
   mat=re.fullmatch(r'(Control-)?([0-9]+)-(AT8|MAP2)',title)
   if not mat:continue
   ctrl,j,kind=mat.groups()
   u=[m for m in tar if m.name.startswith(code+'_')and m.name.endswith('.h5')]
   assert len(u)==1 and title in u[0].name
   with h5py.File(io.BytesIO(tar.extractfile(u[0]).read()),'r')as h:
    a=h[list(h.keys())[0]]
    genes=a['gene_names' if 'genes' in a else 'features/name'].asstr()[:]
    ens=a['genes' if 'genes'in a else 'features/id'].asstr()[:]
    x=sparse.csr_matrix((a['data'][:].astype('int32'),a['indices'][:],a['indptr'][:]),shape=tuple(a['shape'][:][::-1]))
    x.sum_duplicates();x.eliminate_zeros()
    g=pd.DataFrame(dict(simbolo=genes,Ensembl=ens))
   yield code,int(j)+(8 if ctrl else 0),('control' if ctrl else kind),x,g
def readall():
 prev=old(k)
 gs=None;ls=[];dat=[];summary=[]
 for code,j,kind,x,g in source129():
  if gs is None:gs=g.copy()
  assert gs.equals(g)
  n=x.sum(1).A1;ng=np.diff(x.indptr);mt=x[:,g.simbolo.str.startswith('MT-').to_numpy(bool)].sum(1).A1/np.maximum(n,1)
  t=pd.DataFrame(dict(idp=j,grupo=kind,n=n,genes=ng,mt=mt))
  t['qc']=t.n.ge(1000)&t.genes.ge(500)&t.mt.lt(.05)
  mp=mapper(g)
  t['cl'],t['prob'],t['ok']=predict(x,mp,np.ones(len(n),bool))
  t['si']=t.qc&t.ok
  t['relajada']=t.qc&t.prob.ge(.5)
  h=prev[prev.codigo.eq(code)];c=h.celdas.to_numpy(int)
  if kind=='AT8':assert len(h)==0
  else:
   assert np.array_equal(n[c],h.n) and not t.drop(index=c).qc.any()
   q=t.loc[c]
   summary.append(dict(grupo=kind,nuevo=len(n),viejo=len(c),desacuerdos=int((q.cl.to_numpy()!=h.pred.to_numpy()).sum()),delta_qc=int((q.qc.to_numpy()!=h.qc.to_numpy()).sum()),delta_acepta=int((q.si.to_numpy()!=(h.acepta&h.qc).to_numpy()).sum()),delta_conf=float(np.max(abs(q.prob.to_numpy()-h.conf.to_numpy())))))
  ls.append(t);dat.append(x)
 assert len(ls)==24
 t=pd.concat(ls,ignore_index=True);x=sparse.vstack(dat,format='csr')
 assert len(t)==x.shape[0] and t.idp.nunique()==16 and len(t[t.grupo.ne('AT8')])>=len(prev) and sum(a['viejo']for a in summary)==len(prev)
 t.to_parquet(NUEVO/'d.parquet');gs.to_parquet(NUEVO/'g.parquet')
 sparse.save_npz(NUEVO/'x.npz',x,compressed=False)
 b=pd.DataFrame(summary).groupby('grupo').agg({'nuevo':'sum','viejo':'sum','desacuerdos':'sum','delta_qc':'sum','delta_acepta':'sum','delta_conf':'max'}).reset_index()
 print(b.to_string(index=False),flush=True)
 a=t.groupby(['grupo','idp']).agg(total=('n','size'),qc=('qc','sum'),si=('si','sum'))
 print(a.groupby(level=0).sum(),flush=True)
 print(t[t.si&t.cl.eq(9)].groupby(['grupo','idp']).size().groupby(level=0).agg(['size','min','max','sum']),flush=True)
 save(b,'r6_somas_control')
def getarr():
 d=pd.read_parquet(NUEVO/'d.parquet');g=pd.read_parquet(NUEVO/'g.parquet')
 x=sparse.load_npz(NUEVO/'x.npz')
 assert x.shape==(len(d),len(g)) and np.array_equal(x.sum(1).A1,d.n)
 return d,g,x
if __name__=='__main__':readall()
