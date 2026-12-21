"""Solo para inspección del esquema antes de terminar. Prohibido usar para resultados."""
from r84_origen import *
import h5py
class Peek(io.RawIOBase):
    def __init__(self,home,name):
        self.n=INDEX[name][0]
        self.src=BASE+name+'/content'
        self.at=0;self.blocks={};self.unit=384*1024
        file=home/name
        if not file.exists():file=home/(name+'.descarga')
        self.size=file.stat().st_size
        self.f=file.open('rb')
    def close(self):
        self.f.close()
        super().close()
    def tell(self):return self.at
    def seekable(self):return True
    def readable(self):return True
    def seek(self,offset,whence=0):
        self.at=[0,self.at,self.n][whence]+offset
        require(0<=self.at<=self.n,'seek')
        return self.at
    def readinto(self,b):
        n=min(len(b),self.n-self.at);i=0
        while i<n:
            if self.at<self.size:
                self.f.seek(self.at)
                d=self.f.read(min(n-i,self.size-self.at))
            else:
                start=(self.at//self.unit)*self.unit;end=min(start+self.unit,self.n)-1
                if start not in self.blocks:
                    require(len(self.blocks)<48,'Fin del límite de consulta')
                    req=urllib.request.Request(self.src,headers={'Range':f'bytes={start}-{end}','Accept-Encoding':'identity',
                           'User-Agent':'Python urllib / public H5AD schema check'})
                    for retry in range(3):
                        try:
                            with urllib.request.urlopen(req,timeout=95,context=CTX)as r:
                                require(r.status==206 and r.headers['Content-Range']==f'bytes {start}-{end}/{self.n}','Rango no admitido')
                                value=r.read(self.unit+1)
                            break
                        except (OSError,TimeoutError)as ex:
                            if retry==2 or isinstance(ex,urllib.error.HTTPError)and ex.code not in [502,503,504]:raise
                            time.sleep(20)
                    require(len(value)==end-start+1,'Truncado')
                    self.blocks[start]=value
                k=self.at-start
                d=self.blocks[start][k:k+n-i]
            require(len(d)>0,'Fin prematuro')
            b[i:i+len(d)]=d
            self.at+=len(d);i+=len(d)
        return i
def schema(f):
    print('grupos',list(f),flush=True)
    for k in ['X','obs','var','raw','layers','uns','raw/var','raw/X']:
        if k not in f:continue
        g=f[k]
        if hasattr(g,'shape'):
            print(k,g.shape,g.dtype,g.chunks,flush=True)
        else:
            print(k,g.attrs.get('encoding-type'),g.attrs.get('shape'),g.attrs.get('_index'),list(g)[:90],flush=True)
            if k.endswith('X'):
                for fld in ['data','indices','indptr']:
                    t=g[fld]
                    print(fld,t.shape,t.chunks,t.dtype,flush=True)
for nm in list(INDEX)[5:]:
    print(nm,flush=True)
    with Peek(Path(sys.argv[1]),nm)as stream:
        with h5py.File(stream,'r')as f:schema(f)
        print('bloques',len(stream.blocks),flush=True)
