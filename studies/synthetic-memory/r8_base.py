import os

def need(ok,message):
    if not ok:raise ValueError(message)

def emit(x,folder,key):
    folder.mkdir(exist_ok=True,parents=True)
    p=folder/('r8_'+key+'.tsv')
    need(not {'canonical_smiles','clean_smiles_v8','v8_clean_smiles','SMILES','sample_id','Donor ID','subject','participant'}.intersection(x.columns),'No exportar')
    buf=x.to_csv(sep='\t',index=False,lineterminator='\n',float_format='%.14g')
    need('G2_'not in buf.replace('ABCG2_','ABCGtwo_'),'Comprobar identificador de diseño')
    for s in ('FORGED_','C:'+'\\Users\\','C:'+'/Users/','AppData/'):need(s not in buf,'Revisar contenido no distribuible')
    if p.exists():need(p.read_bytes()==buf.encode('utf-8'),'Cambió '+p.name)
    else:
        tmp=p.with_suffix('.nuevo');tmp.write_bytes(buf.encode('utf-8'));os.replace(tmp,p)
    print(p.name,len(x),'filas',flush=True)
