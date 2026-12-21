"""Verificación local de repeticiones a partir de las matrices incluidas. Python 3.12."""
from pathlib import Path
import hashlib,csv,os,sys,math,argparse
HERE=Path(__file__).resolve().parent
def sha(f):
    with f.open('rb') as p:return hashlib.file_digest(p,'sha256').hexdigest()
def need(v,why):
    if not v:raise ValueError(why)
def check():
    with (HERE/'INVENTARIO.tsv').open(encoding='UTF8',newline='')as f:rows=list(csv.DictReader(f,delimiter='\t'))
    used=set()
    for r in rows:
        path=r['archivo']
        q=HERE/path
        need(q.resolve().is_relative_to(HERE)and q.resolve().relative_to(HERE).as_posix()==path and path not in used,'Ruta inesperada')
        need(q.stat().st_size==int(r['bytes']) and sha(q)==r['sha256'],'Revisar '+path)
        used.add(path)
    print('Huellas completas',len(used),sum(int(r['bytes'])for r in rows),'bytes',flush=True)
    return used
def compare(ref,q):
    def read(p):
        with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.reader(f,delimiter='\t'))
    a,b=read(ref),read(q)
    need(len(a)==len(b) and a[0]==b[0],'Cambió la tabla '+q.name)
    cnt=0
    for i,(l,r)in enumerate(zip(a[1:],b[1:],strict=True),start=2):
        need(len(l)==len(r)==len(a[0]),'Longitud de fila')
        for col,x,y in zip(a[0],l,r,strict=True):
            if x!=y:
                try:ok=math.isclose(float(x),float(y),abs_tol=2.e-11,rel_tol=1.e-10)
                except (ValueError,TypeError):ok=False
                need(ok,f'Diferencia en {q.name}, fila {i}, columna {col}')
            cnt+=1
    return dict(tabla=q.name,filas=len(a)-1,celdas=cnt,igual_byte=ref.read_bytes()==q.read_bytes(),sha256=sha(q))
def audit(dest,files,expected):
    got={p.name for p in dest.glob('*.tsv')}
    need(got==expected,'Diferencia entre tablas de referencia y salida '+str(got^expected))
    rows=[]
    for p in sorted(got):
        need('res/'+p in files,'Fuera de inventario')
        rows.append(compare(HERE/'res'/p,dest/p))
    print('Tablas cotejadas',len(rows),'celdas',sum(x['celdas']for x in rows),'iguales byte a byte',sum(x['igual_byte']for x in rows),flush=True)
    q=dest/'VERIFICACION.csv'
    with q.open('x',encoding='utf8',newline='')as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def prepare(dest):
    need(dest is not None,'Falta carpeta de salida')
    dest=dest.resolve()
    need(not dest.exists()and not dest.is_relative_to(HERE/'res') and not dest.is_relative_to(HERE/'datos'),'Elegir una carpeta nueva')
    dest.mkdir(parents=True)
    for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_MAX_THREADS']:os.environ[k]='1'
    if os.name=='nt':
        import ctypes
        k=ctypes.WinDLL('kernel32',use_last_error=True)
        k.GetCurrentProcess.restype=ctypes.c_void_p
        k.SetPriorityClass.argtypes=[ctypes.c_void_p,ctypes.c_uint32]
        need(k.SetPriorityClass(k.GetCurrentProcess(),0x4000),'No se pudo bajar la prioridad')
    return dest
if __name__=='__main__':check()
