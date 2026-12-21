"""Lectura validada de fragmentos contiguos BGZF públicos. No supone que el primer byte sea comienzo de bloque."""
from pathlib import Path
import zlib,struct,sys,hashlib
MAGIC=b'\x1f\x8b\x08\x04'
ROOT=Path('genetica88/partes')
def blocks(s,offset=0):
    i=s.find(MAGIC)
    while i>=0 and i+18<=len(s):
        if s[i+10:i+16]!=b'\x06\x00BC\x02\x00':
            i=s.find(MAGIC,i+1)
            continue
        break
    if i<0:return
    while i+18<=len(s):
        assert s[i:i+4]==MAGIC and s[i+10:i+16]==b'\x06\x00BC\x02\x00',(offset,i)
        n=1+int.from_bytes(s[i+16:i+18],'little')
        assert 26<=n<=65536
        if i+n>len(s):break
        # Ventana 31 comprueba CRC y longitud de cada miembro gzip.
        buf=zlib.decompress(s[i:i+n],31)
        assert len(buf)<=65536
        yield offset+i,offset+i+n,buf
        i+=n
def bounds(f):
    a,b=map(int,f.stem.split('_'));assert b-a==f.stat().st_size
    return a,b
def body(path):
    a,b=bounds(path)
    raw=list(blocks(path.read_bytes(),a))
    assert raw and raw[0][0]-a<65536 and b-raw[-1][1]<65536
    s=b''.join(v for _,_,v in raw)
    return raw[0][0],raw[-1][1],s
def rows(s,first):
    a=s.splitlines()
    if first==0:print('Encabezado',a[0][:350].decode())
    return a[1:-1]
def inspect0(k):
    z=ROOT/k
    for p in sorted(z.glob('*.bgzf'),key=bounds):
        a,b,s=body(p)
        buf=rows(s,a)
        print(k,a,b,len(buf),buf[0][:89].decode(),buf[-1][:37].decode(),flush=True)
if __name__=='__main__':
    for k in sys.argv[1:]:inspect0(k)
