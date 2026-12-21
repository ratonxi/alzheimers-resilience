"""Segundo lector de registros primarios. Implementación independiente limitada al formato de estas pistas."""
from pathlib import Path
import math,sys,struct,zlib,hashlib,json
import numpy as np
from r75_mapas import Public,get,need,sha,ranges,target,which,put
class Kent:
    def __init__(self,f):
        self.f=f
        # Header, chromosome dictionary and index of unzoomed blocks.
        magic,version,n,chrom,_,index,_,_,_,_,buf,_=self.at(0,'IHHQQQHHQQIQ')
        need((magic,version)==(0x888ffc26,4) and 0<buf<16_777_216,'Formato esperado v4')
        self.buf=buf
        sig,block,k,v,count,_=self.at(chrom,'IIIIQQ')
        need(sig==0x78ca8c91 and v==8 and count<1024,'Árbol de cromosomas')
        self.chrom={}
        def add(offset):
            leaf,_,m=self.at(offset,'BBH');off=offset+4
            need(1<=m<=block and leaf<=1,'Entradas')
            for j in range(m):
                name,x=self.at(off+j*(k+8),str(k)+'s8s')
                if leaf:self.chrom[name.rstrip(b'\x00').decode()]=struct.unpack('<II',x)
                else:add(struct.unpack('<Q',x)[0])
        add(chrom+32)
        need(len(self.chrom)==count and self.chrom['chr7'][1]==159345973,'Diccionario')
        sig,self.m,n,*_=self.at(index,'IIQIIIIQII')
        need(sig==0x2468ace0 and 1<=self.m<=1024,'Índice de secciones')
        self.index=index+48
    def at(self,o,fmt):
        self.f.seek(o);q=struct.Struct('<'+fmt)
        return q.unpack(self.f.read(q.size))
    def blocks(self,c,l,r,offset=None,depth=0):
        if offset is None:offset=self.index
        leaf,_,n=self.at(offset,'BBH')
        need(0<n<=self.m and depth<10 and leaf<=1,'Índice')
        for i in range(n):
            x=self.at(offset+4+(32 if leaf else 24)*i,'IIIIQQ'if leaf else 'IIIIQ')
            if (x[0],x[1])<(c,r)and (x[2],x[3])>(c,l):
                if leaf:yield x[4],x[5]
                else:yield from self.blocks(c,l,r,x[4],depth+1)
    def read(self,chrom,l,r):
        c,length=self.chrom[chrom];need(0<=l<r<=length,'Coordenadas')
        y=np.full(r-l,np.nan,dtype=float);n=0;area=0.;last=l
        for offset,size in self.blocks(c,l,r):
            self.f.seek(offset)
            d=self.f.read(size)
            buf=zlib.decompressobj()
            v=buf.decompress(d,self.buf+1)
            need(buf.eof and len(v)<=self.buf and not buf.unused_data and not buf.unconsumed_tail,'Sección')
            cid,lo,hi,step,span,kind,_,count=struct.unpack_from('<IIIIIBBH',v,0)
            need(cid==c and kind in (1,2,3),'Cromosoma o tipo inesperado')
            q=struct.Struct(['','<IIf','<If','<f'][kind]);need(len(v)==24+q.size*count,'Longitud de sección')
            for i,t in enumerate(q.iter_unpack(v[24:])):
                a=lo+step*i if kind==3 else t[0]
                b=t[1]if kind==1 else a+span
                w=t[-1]
                if a<r and b>l:
                    a=max(a,l);b=min(b,r);need(a>=last and b>a and math.isfinite(w)and w>=0,'Registros')
                    y[a-l:b-l]=w;area+=w*(b-a);n+=1;last=b
        return y,n,area
def combined(folder,root,refs,dest):
    cached=get(root,'mapas_areas')
    ref={(q['zona'],q['clase'],q['etiqueta'],q['gen']):q for q in cached}
    seen=[];values={};masks=[]
    for row in get(folder,'publicos'):
        if not target(row):continue
        with Public(row,root/'trozos',offline=True)as f:
            k=Kent(f)
            for g in get(folder,'genes_bw'):
                if not which(g,row):continue
                chrom,l,r=ranges(g);t=int(g['tss'])
                y,n,area=k.read(chrom,l,r)
                label=(row['zona'],row['clase'],row['etiqueta'],g['gen'])
                a=ref[label]
                need(sha(np.ascontiguousarray(y,dtype='<f8').tobytes())==a['sha256'],'Diferencia entre lectores en '+str(label))
                need(abs(area-float(a['integral']))<1e-8 and n==int(a['registros']),'Área o recuento')
                y0=np.nan_to_num(y,nan=0.);pos=np.arange(l,r)
                stats=describe(y0,pos,t,int(g['a']),int(g['b']))
                if g['gen']=='VGF':masks.extend(sources(y0,pos,t,refs,folder,label))
                values[label]=y
                seen.append(dict(**a,**stats))
    need(len(seen)==len(ref)==128,'Cobertura')
    for key,v in values.items():
        z,c,e,g=key
        if z=='MTG'and e=='0':need(np.array_equal(v,values[z,c,'1',g],equal_nan=True),'Hay dos series diferentes')
    put(dest/'r75_mapas_resumen.tsv',seen)
    put(dest/'r75_mapas_versiones.tsv',masks)
    print('Dos lectores',len(seen),'segmentos',sum(map(len,values.values())),'bases, verificación correcta')

def describe(y,p,t,a,b):
    v=(p>=a)&(p<b);out={'ancho':int(v.sum()),'tss':t}
    for l,r,k in [(a,b,'todo'),(t-6000,t+6001,'seis_mil')]:
        u=y[l-p[0]:r-p[0]]
        w=np.cumsum(np.r_[0.,u]);s=w[200:]-w[:-200]
        j=np.flatnonzero(s==s.max())
        out['maximo_200_'+k]=float(s.max()/200)
        out['centro_'+k]=int(j[0]+l+100-t)if s.max()>0 else ''
        out['empates_'+k]=len(j)
    for k in (500,2000):
        m=np.abs(p-t)<=k
        for opt,u in [('pico',v),('seis_mil',np.abs(p-t)<=6000)]:
            x=m&u;total=float(y[u].sum())
            frac=float(y[x].sum()/total)if total>0 else None
            out[f'fraccion_{k}_{opt}']=frac
            out[f'enriq_{k}_{opt}']=float(frac*u.sum()/x.sum())if total>0 else None
    return out
def sources(y,p,t,refs,folder,label):
    tables={}
    rows=get(folder,'vecinos_bw')
    tables['plataforma']=[(r['gen'],int(r['start']),int(r['end']),int(r['tss']))for r in rows]
    for name in ['ncbiRefSeq','ncbiRefSeqCurated','wgEncodeGencodeCompV50','wgEncodeGencodeCompV47','refGene']:
        f=refs/f'R75_VGF_{name}.json';j=json.loads(f.read_bytes())[name]
        tables[name]=[(r['name2'],r['txStart'],r['txEnd'],r['txEnd']-1 if r['strand']=='-'else r['txStart'])for r in j]
    for name,rows in tables.items():
        g=np.zeros(len(y),bool);extra=g.copy();starts=set();over=set()
        for symbol,a,b,s in rows:
            keep=(p>=a)&(p<b)
            if symbol=='VGF':g|=keep;starts.add(s)
            else:extra|=keep;over.add(symbol)
        need(t in starts,'Sin transcrito central')
        proche=np.min(abs(p[:,None]-np.array(sorted(starts))[None,:]),axis=1)
        masks={'VGF':g,'solo_otros':~g&extra,'solo_VGF':g&~extra,'ambos':g&extra,'ninguno':~(g|extra),
               'otros':extra,'inicio500':proche<=500,'inicio2000':proche<=2000,'resto':~g,'central500':abs(p-t)<=500}
        total=float(y.sum())
        for key,m in masks.items():
            n=int(m.sum())
            frac=float(y[m].sum()/total)if total else None
            yield dict(zona=label[0],clase=label[1],etiqueta=label[2],catalogo=name,anotadas='|'.join(sorted(over)),
                  inicios='|'.join(str(s-t)for s in sorted(starts)),mascara=key,bases=n,longitud=len(y),
                  fraccion=frac,relativo=frac*len(y)/n if total and n else None)
if __name__=='__main__':combined(*map(Path,sys.argv[1:]))
