"""Two conventions, identical input. Check every architecture against the actual data generator."""
import r74_enlace as m
from r74_enlace import np,pd,torch,Path,sys
import ast,types,hashlib
def alternate(seed):
 cells,out,perm,labels=m.coords(seed)
 a=cells.copy()
 a[2:4,:16]=np.roll(a[2:4,:16],8,axis=-1)
 # This changes the convention for measuring two response groups but no physical membership.
 assert np.array_equal(a[:2],cells[:2])and np.array_equal(a[:,16:],cells[:,16:])
 return a,out,perm,labels^1
def changed(seed):
 a,b,c,d=m.coords(seed);return a,b,c,d^1
def version(coords):return types.FunctionType(m.design.__code__,dict(m.design.__globals__,coords=coords))
def same(a,b):
 if isinstance(a,torch.Tensor):return torch.equal(a,b)
 if isinstance(a,np.ndarray):return np.array_equal(a,b)
 if isinstance(a,(list,tuple)):return len(a)==len(b)and all(same(x,y)for x,y in zip(a,b))
 return a==b
def check(out):
 code=[];old=m.change
 def inspect(s,a,b):
  t=old(s,a,b);code.append(t);return t
 m.change=inspect
 try:g=m.init()
 finally:m.change=old
 body=code[-1];statements=body.splitlines()
 tree=ast.parse(body)
 uses=[q.lineno for q in ast.walk(tree)if isinstance(q,ast.Constant) and q.value=='mitades']
 assert len(uses)==1 and "prm['conteos']=torch.stack" in statements[uses[0]-1]
 assert body.count('conteos')==1 and 'datos'not in body
 # The only use is the post-loop summary; never a factor of the dynamics.
 loop=[q for q in ast.walk(tree)if isinstance(q,ast.For)and isinstance(q.target,ast.Name)and q.target.id=='t']
 assert len(loop)==1 and max(q.end_lineno for q in loop)<uses[0]
 v=version(alternate);w=version(changed)
 rows=[]
 for seed in [86000,87000]:
  net=g['build_architectures'](list(range(seed,seed+64)))
  for part in (0,1):
   for j in (0,1):
    ci=120+(seed-86000)//100+j+part*2
    for mode,query in [('sinhint',0),('sinhint',1),('ambos',0),('ambos',1),('sinclave',0)]:
     def data(fn):return fn(g['slice_arch'](net,j*32,j*32+32),part,query,mode)
     a,l,y=data(m.design);b,s,f=data(v);c,h,d=data(w)
     assert set(a)==set(b) and all(same(a[k],b[k])for k in a if k!='mitades')
     assert torch.equal(a['mitades'][:,[0,1,2,3,5,4,7,6]],b['mitades'])
     assert np.array_equal(s,l^1) and np.array_equal(h,s)and np.array_equal(f,d)
     assert np.array_equal(f[:,:2],y[:,:2]) and np.array_equal(f[:,2:],-y[:,2:])
     diff=(a['pulsos']!=c['pulsos']).sum((0,2))
     assert (diff==32*16*2).all()
     assert torch.equal(a['test'],c['test']) and torch.equal(a['priv_masks'],c['priv_masks'])
     with np.load(m.ROOT/f'antes_{seed}_{ci}.npz',allow_pickle=False)as q:
      assert np.array_equal(q['labels'],l)and np.array_equal(q['datos'],y)and np.array_equal(q['semillas'],a['seeds'])
     rows.append(dict(semilla=seed,modo=mode,consulta=query,historias=l.size,cambia_objetivo=int((s%2!=l%2).sum()),
       entradas=a['pulsos'].numel(),distintas=(a['pulsos']!=b['pulsos']).sum().item(),diferencias_control=int(diff.sum()),
       consultas=a['test'].numel(),cambia_consulta=(a['test']!=b['test']).sum().item(),
       mascaras=a['priv_masks'].numel(),cambia_mascara=(a['priv_masks']!=b['priv_masks']).sum().item()))
 df=pd.DataFrame(rows).groupby(['semilla','modo','consulta'],as_index=False).sum(numeric_only=True)
 df['usa_en_dinamica']=False;df['sha_ecuaciones']=hashlib.sha256(body.encode()).hexdigest()
 print(df.iloc[:,0:9].to_string(index=False),flush=True)
 f=out/'r74_polaridad_entradas.tsv';tmp=f.with_suffix('.nuevo.tsv');df.to_csv(tmp,index=False,sep='\t',lineterminator='\n');tmp.replace(f)
if __name__=='__main__':check(Path(sys.argv[1]))
