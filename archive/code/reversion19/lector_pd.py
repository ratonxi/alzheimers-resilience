"""Lectura acotada de una base de resultados de espectrometría pública sin bajar todo el fichero."""
from pride_serie import DataRange,files,C,sys,Path,hashlib,save_rows
from functools import lru_cache
import os,contextlib
if (C/'lector_sqlite').is_dir():sys.path.insert(0,str(C/'lector_sqlite'))
import apsw
class Store:
 def __init__(self,a='005824',which='Human',filename=None,block=512*1024,lim=1500):
  if filename is None:filename=f'AD_Plaque_{which}_Lumos.pdResult'
  assert Path(filename).name==filename
  self.directory=C/'pd_lectura'/a/filename
  self.directory.mkdir(exist_ok=True,parents=True)
  self.f=DataRange(files(a)[filename])
  assert self.f.bytes0[:16]==b'SQLite format 3\x00'
  self.sz=self.f.size;self.block=block;self.log={};self.url=self.f.url
  self.cap=lim;self.pages=set()
 @lru_cache(maxsize=32)
 def get(self,s):
  n=min(self.sz-s,self.block)
  filename=f'{s:012d}_{n:08d}.bin'
  p=self.directory/filename
  if not p.exists():
   if self.f.requests>=self.cap:raise IOError('Se agotó el número de intervalos de esta lectura')
   b=self.f.fetch(s,n+s)
   q=p.with_suffix('.tmp.'+str(os.getpid()));q.write_bytes(b);q.replace(p)
   if self.f.requests%50==0:print('pdResult',self.f.requests,self.f.transferred,flush=True)
  else:b=p.read_bytes()
  assert len(b)==n
  self.log[s]=[filename,self.url,self.sz,s,n,hashlib.sha256(b).hexdigest()]
  return b
 def xRead(self,amount,offset):
  assert 0<=offset<=self.sz and 0<=amount<32*1024*1024
  b=b'';end=min(self.sz,amount+offset)
  while offset<end:
   s=offset//self.block*self.block
   part=self.get(s)[offset-s:end-s]
   if not part:raise IOError()
   b+=part;offset+=len(part)
  return b
 def xFileSize(self):return self.sz
 def xDeviceCharacteristics(self):return apsw.SQLITE_IOCAP_IMMUTABLE
 def xFileControl(self,op,ptr):return False
 def xSectorSize(self):return 4096
 def xCheckReservedLock(self):return False
 def xLock(self,level):return None
 def xUnlock(self,level):return None
 def xClose(self):pass
 def finish(self,tag):
  if self.log:
   save_rows(self.directory/('leido_'+tag+'.tsv'),[['bloque','url','total','inicio','tam','sha256']]+[self.log[k] for k in sorted(self.log)])
  print('SQLite',self.directory.name,len(self.log),'bloques',self.f.transferred,'bytes nuevos',flush=True)
  self.f.close();self.get.cache_clear()
class Reader(apsw.VFS):
 def __init__(self,f):
  self.f=f
  self.vname='pride_document_'+str(id(self))
  super().__init__(self.vname,'')
 def xOpen(self,name,flags):
  if not flags[0]&apsw.SQLITE_OPEN_MAIN_DB:raise apsw.CantOpenError()
  flags[1]=apsw.SQLITE_OPEN_READONLY
  return self.f
 def xAccess(self,p,flags):return False
@contextlib.contextmanager
def opendb(*args,tag='lectura',**kwargs):
 f=Store(*args,**kwargs);v=Reader(f)
 db=None
 try:
  db=apsw.Connection('file:pride.pdResult?immutable=1&mode=ro',flags=apsw.SQLITE_OPEN_READONLY|apsw.SQLITE_OPEN_URI,vfs=v.vname)
  assert db.readonly('main')
  db.config(apsw.SQLITE_DBCONFIG_DEFENSIVE,1)
  db.execute('pragma trusted_schema=off')
  db.execute('pragma query_only=ON')
  db.execute('pragma temp_store=memory')
  db.execute('pragma cache_size=-64000')
  yield db
 finally:
  if db:db.close()
  v.unregister();f.finish(tag)
def schema(spec='Human'):
 with opendb(which=spec,tag='esquema') as db:
  a=list(db.execute("SELECT name, rootpage,sql FROM sqlite_master WHERE type='table'"))
  print('tablas',len(a),list(db.execute("PRAGMA page_size")),flush=True)
  out=[['nombre','raiz','SQL']]+[[n,r,' '.join(t.split())] for n,r,t in a]
  save_rows(C/('xiong_'+spec+'_esquema.tsv'),out)
  print(' '.join(t[0] for t in a if any(w in t[0].lower() for w in ['quan','ratio','protein','study','sample','abund','label']))[:870],flush=True)
if __name__=='__main__':schema(*(sys.argv[1:] or ['Human']))
