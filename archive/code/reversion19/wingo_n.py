from base import *
from python_calamine import CalamineWorkbook
def wdata():
 out=[]
 for k in [4,7]:
  path=A/'literatura'/('41467_2019_9613_MOESM'+str(k)+'_ESM.xlsx')
  key=tab('sinapsis_fuentes',A/'res')
  assert digest(path)==key[key.clave.str.endswith('/'+path.name)].sha256.item()
  w=CalamineWorkbook.from_path(str(path))
  for j,site in enumerate(['Banner','BLSA']):
   h=w.get_sheet_by_index(j).to_python()
   assert site in h[0][0]
   ix=next(i for i,row in enumerate(h) if row[1]=='N')
   d=pd.DataFrame(h[ix+1:],columns=['proteina','n','b','se','p','q'])
   assert d.proteina.is_unique and len(d)==[3710,3933][j]
   d['cohorte']=site;d['modelo']={4:2,7:5}[k]
   d['linea']=np.arange(ix+2,ix+2+len(d),dtype=int)
   d['ac']=d.proteina.str.split('|',regex=False).str[1]
   d['gen']=d.proteina.str.split('|',regex=False).str[0]
   d['ac_unica']=~d.ac.duplicated(keep=False)
   out.append(d)
 allz=pd.concat(out,ignore_index=True)
 m=allz[allz.modelo.eq(5)][['proteina','cohorte','n']].rename(columns={'n':'n5'})
 w=allz.merge(m,how='left',on=['cohorte','proteina'],validate='many_to_one')
 assert w.n5.notna().all()
 return w
def tol(z):
 return np.where(abs(z)<.001,.50001*10**(np.floor(np.log10(abs(z)))-2),1e-10*np.maximum(1,abs(z)))
def inversion(z,total,par):
 p=z.p.to_numpy();b=abs(z.b.to_numpy());s=z.se.to_numpy()
 assert np.all(p>0) and np.all(s>0) and np.all(b>0)
 # Solve the inverse quantile problem under precision and compare magnitude of beta in the source.
 n=np.arange(5,total+1)
 low=(s-tol(s))[:,None]*stats.t.isf(np.minimum(1,p+tol(p)+1e-13)[:,None]/2,n[None,:]-par)
 up=(s+tol(s))[:,None]*stats.t.isf((p-tol(p)-1e-13)[:,None]/2,n[None,:]-par)
 accept=(low<=(b+tol(b))[:,None])&(up>=(b-tol(b))[:,None])
 return n,accept
def main():
 allz=wdata()
 rows=[]
 for site,n in [('Banner',104),('BLSA',39)]:
  mask=allz.cohorte.eq(site)
  masks=[]
  base=None
  for model,k in [(2,2),(5,4)]:
   t=allz[mask&allz.modelo.eq(model)].set_index('proteina').sort_index()
   nv,match=inversion(t,n,k)
   assert match[np.arange(len(t)),t.n5.astype(int)-5].all()
   masks.append(match)
   if base is None:base=t[['gen','ac','ac_unica']].copy()
   assert t.index.equals(base.index)
   for field in ['n','b','se','p','linea']:base[field+str(model)]=t[field]
   base['opciones'+str(model)]=match.sum(axis=1)
   for name,u in [('propia',t.n),('tabla5',t.n5)]:
    v=2*stats.t.sf(abs(t.b/t.se),u-k)
    base['error_'+name+str(model)]=abs(t.p-v)
    base['cambio_'+name+str(model)]=(v<.05)!=(t.p<.05)
  base['comun']=(masks[0]&masks[1]).sum(axis=1)
  base['cohorte']=site
  rows.append(base.reset_index())
  r=(base.n2.ne(base.n5))
  print(site,len(base),r.sum(),(base.comun==1).sum(),((base.n2==n)&(base.n5<n)).sum(),((base.n2<n)&(base.n5==n)).sum(),int((base.n2-base.n5).abs().max()),base.ac_unica.sum())
  print(report(base[base.cambio_propia2].reset_index(),'proteina linea2 linea5 n2 n5 p2 error_propia2',8))
 z=pd.concat(rows,ignore_index=True)
 assert z.loc[z.cohorte.eq('BLSA'),'comun'].eq(1).all()
 save(z,'wingo_filas')
 allz.to_parquet(C/'wingo_n.parquet',index=False)
if __name__=='__main__':main()
