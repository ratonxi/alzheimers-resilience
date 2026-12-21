from r84_liu_fuentes import *
def reg_comp():
    pre='06_Epigenomic_Compartments/MajorCellClasses_EachBrainRegions_Pathologies/'
    names,_=directory(base+pre)
    assert len(names)==7
    rec=[]
    for group in names:
        assert re.fullmatch('[a-zA-Z0-9_]+/',group)
        files,r=directory(base+pre+group)
        print(group,len(files),files[:3],flush=True)
        for k in files:
            assert k.endswith('.bed')and re.fullmatch('[a-zA-Z0-9+_.-]+[.]bed',k)
            path=LOC/pre/group/k
            get_one(base+pre+group+k,path)
            rec.append(dict(carpeta=pre+group,archivo=k,url=base+pre+group+k,bytes=path.stat().st_size,sha256=sha(path)))
    out=Path('d84/res/r84_liu_fuentes_region.tsv')
    if not out.exists():
        with out.open('x',encoding='utf-8',newline='')as f:
            w=csv.DictWriter(f,fieldnames=list(rec[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rec)
    with out.open()as f:assert list(csv.DictReader(f,delimiter='\t'))==[{k:str(v)for k,v in x.items()}for x in rec]
    print('Totales',len(rec),sum(x['bytes']for x in rec),flush=True)
def schema():
    # Lectura remota limitada a la estructura hdf5 de los dos objetos procesados.
    import io,h5py
    class Remote(io.RawIOBase):
        def __init__(self,url):
            self.url=url;self.off=0;self.pages={};self.unit=1024**2
            r=s.head(url,timeout=18)
            r.raise_for_status()
            self.n=int(r.headers['Content-Length'])
            assert r.headers.get('Accept-Ranges')=='bytes'and self.n>self.unit
        def tell(self):return self.off
        def seek(self,offset,whence=0):
            self.off=(0,self.off,self.n)[whence]+offset
            return self.off
        def seekable(self):return True
        def readable(self):return True
        def readinto(self,b):
            off=self.off;idx=0
            while idx<len(b)and off<self.n:
                first=off//self.unit*self.unit
                if first not in self.pages:
                    assert len(self.pages)<64
                    end=min(self.n,first+self.unit)
                    with s.get(self.url,headers={'Range':f'bytes={first}-{end-1}'},stream=True,timeout=45)as r:
                        assert r.status_code==206 and r.headers['Content-Range']==f'bytes {first}-{end-1}/{self.n}'
                        self.pages[first]=r.content
                        assert len(self.pages[first])==end-first
                buf=self.pages[first];n=min(len(buf)-(off-first),len(b)-idx)
                b[idx:idx+n]=buf[off-first:off-first+n]
                off+=n;idx+=n
            self.off=off
            return idx
    for tag in ('01','02'):
        f=next(LOC.glob(tag+'*.html'))
        d=DirURL();d.feed(f.read_text())
        assert len(d.links)==1
        url=base+f.stem+'/'+d.links[0]
        rf=Remote(url)
        with h5py.File(rf,'r')as h:
            print(tag,'Matriz',list(h),list(h['obs'])[:76],list(h['var'])[:12],flush=True)
            print('Medidas',h['X'].attrs.get('encoding-type'),h['X'].attrs.get('shape'),list(h.get('layers',{}))[:7],len(rf.pages),flush=True)
if __name__=='__main__':
    if 'zonas'in sys.argv:reg_comp()
    if 'estructura'in sys.argv:schema()
