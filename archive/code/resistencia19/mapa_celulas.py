from mapa_crudo import *
import pyarrow.parquet as pq,pyarrow as pa
def extract(src=NBB,out='celdas'):
 fn=XDIR/(out+'.parquet');tmp=fn.with_suffix('.tmp')
 if fn.exists():return fn
 vals=pd.read_parquet(XDIR/'cadenas.parquet').value.to_numpy()
 cols=pd.read_csv(XDIR/'nombres.csv',keep_default_na=False).name.tolist()
 cols[0]='row';assert len(cols)==163 and len(set(cols))==163
 finder=re.compile(rb'<v>([^<>]+)</v>')
 t0=time.time();pos=0;z=0;writer=None
 with zipfile.ZipFile(src) as f, f.open('xl/worksheets/sheet13.xml') as h:
  block=b'';end=b'</row>';done=False
  while True:
   chunk=h.read(12*1024*1024)
   if not chunk:break
   blob=block+chunk
   i=blob.rfind(end)
   if i<0:block=blob;continue
   block=blob[i+len(end):]
   blob=blob[:i]
   if pos==0:blob=blob.split(end,1)[1]
   n=blob.count(b'<row ')
   if not n:continue
   data=finder.findall(blob)
   assert n*len(cols)==len(data),(pos,n,len(data),blob[-400:])
   m=np.fromstring(b' '.join(data),sep=' ').reshape(n,len(cols))
   assert np.array_equal(m[:,0],np.arange(pos+1,pos+n+1)),(pos,n,m[:3,:4])
   assert (m[:,8:]>=0).all() and (m[:,8:]<65536).all() and (m[:,8:]==m[:,8:].astype(np.uint16)).all()
   table={}
   for j,k in enumerate(cols[:8]):
    if j in [1,2,3,7]:table[k]=vals[m[:,j].astype(np.int32)]
    elif j in [0,4]:table[k]=m[:,j].astype(np.int32)
    else:table[k]=m[:,j]
   for j,k in enumerate(cols[8:],8):table[k]=m[:,j].astype(np.uint16)
   tab=pa.table(table)
   if writer is None:writer=pq.ParquetWriter(tmp,tab.schema,compression='snappy')
   writer.write_table(tab);pos+=n;z+=1
   if z==1 or z%40==0:print('filas',pos,table['sample'][-1],round(time.time()-t0,1),flush=True)
  assert b'<row ' not in block
 assert pos>50000
 writer.close();tmp.replace(fn)
 print('filas totales',pos,flush=True)
 return fn
if __name__=='__main__':extract()
