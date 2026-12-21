"""Copia comprobable de resultados intermedios de cultivos. Solo material público, sin códigos de núcleo."""
from r90_cultivo import *
def archive(tag,lim=67<<20):
    assert re.fullmatch('cult90_lote[0-9]+',tag)
    output=Path('/content')
    path=output/(tag+'.zip')
    if path.exists():
        print('Existente',tag,path.stat().st_size,hexdig(path));return
    rows=cohort()
    old={}
    for packet in sorted(output.glob('cult90_lote*.zip')):
        with zipfile.ZipFile(packet)as f:
            for line in f.read('CONTENIDO.sha256').decode().splitlines():
                sha,n=line.split('  ')
                assert n not in old
                old[n]=sha
    total=0;ans={};nrows=0
    prefix0=ROOT90/'multi'
    for k,row in enumerate(rows):
        d=prefix(row)
        s=d/'medido.json'
        if not s.is_file():continue
        w=s.relative_to(ROOT90).as_posix()
        if w in old:
            assert hexdig(s)==old[w]
            continue
        r=json.loads(s.read_bytes())
        assert row['url']==r['referencia']
        names=r['productos']
        assert set(names)=={'recepcion.json','sumas.npz','resumen.npz','tar.json'}
        for name,sha in names.items():assert hexdig(d/name)==sha
        files=[s]+[d/name for name in sorted(names)]
        weight=sum(f.stat().st_size for f in files)
        if total+weight>lim:break
        for f in files:
            assert f.parent.parent==prefix0 and not f.is_symlink()
            if f.suffix=='.npz':
                with np.load(f,allow_pickle=False)as data:
                    assert not set(data.files)&{'barcodes','barcode','id','ids','pid','donor','person','cell_id','subject_id','sample','cell_barcode'}
                    if f.name=='resumen.npz':
                        assert set(data.files)=={'clases','selection','gene','ensg','arn','qc','metrics','sites','atac','cortes'}
            ans[f.relative_to(ROOT90).as_posix()]=f
        nrows+=1;total+=weight
        print('Prepara',k,d.name,weight,flush=True)
    if not ans:
        print('Sin cambios',flush=True)
        return
    tmp=path.with_suffix('.nuevo')
    with zipfile.ZipFile(tmp,'x',zipfile.ZIP_STORED)as z:
        hashes={}
        for name,f in ans.items():
            z.write(f,name)
            hashes[name]=hexdig(f)
        z.writestr('CONTENIDO.sha256',''.join(v+'  '+k+'\n'for k,v in hashes.items()))
    with zipfile.ZipFile(tmp)as z:
        assert z.testzip()is None
        for name,h in hashes.items():assert hashlib.sha256(z.read(name)).hexdigest()==h
    assert tmp.stat().st_size<79<<20
    tmp.rename(path)
    print('FICHERO',tag,nrows,len(ans),path.stat().st_size,hexdig(path),flush=True)
if __name__=='__main__':archive(sys.argv[1])
