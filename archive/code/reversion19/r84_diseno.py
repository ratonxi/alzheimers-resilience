"""Control del diseño de Catching et al. Incluye la tabla publicada y la extensión de subtipos."""
from r84_origen import *
import numpy as np,pandas as pd
TYPES=dict(Astro='Astrocytes',ExN='Excitatory Neurons',InN='Inhibitory Neurons',MG='Microglia',
           Oligo='Oligodendrocytes',OPC='Oligodendrocyte Precursor Cells',VC='Vascular Cells')
PEAK='chr7:101165142-101166235'
INN=['InN SST','InN PVALB','InN LAMP5','InN VIP']
def emit(out,key,rows):
    t=pd.DataFrame(rows)
    require(not set(t.columns).intersection({'SampleID','cell_barcode','id','participant','person','subject','subject_id','donor'}),'Contenido individual')
    data=t.to_csv(sep='\t',index=False,float_format='%.14g',lineterminator='\n').encode()
    file=out/('r84_'+key+'.tsv')
    out.mkdir(exist_ok=True,parents=True)
    if file.exists():require(file.read_bytes()==data,'Cambio en '+key)
    else:
        tmp=file.with_suffix('.nuevo');tmp.write_bytes(data);os.replace(tmp,file)
    print(file.name,len(t),flush=True)
def load_design(folder):
    files=list(INDEX)
    for k in files[:4]:hashes(folder/k)
    demo=pd.read_excel(folder/files[0],engine='calamine')
    annot=pd.read_csv(folder/files[3],low_memory=False)
    require(len(demo)==362 and len(annot)==1501089,'Tamaños')
    require(annot.SampleID.nunique()==357 and not annot.duplicated(['SampleID','cell_barcode']).any(),'Clave doble')
    require(annot.InN_subtype.notna().eq(annot.cell_type=='InN').all()and annot.ExN_subtype.notna().eq(annot.cell_type=='ExN').all(),'Subtipos asignados')
    require(set(annot.InN_subtype.dropna())==set(INN),'Subtipos inhibidores')
    hb=demo.BrainBank.eq('HBCC')
    require(demo.SampleID.map(lambda x:isinstance(x,int)).eq(hb).all(),'Cambio de formato del identificador')
    demo['original']=demo.SampleID
    demo['SampleID']=np.where(hb,'HBCC-'+demo.SampleID.astype(str),demo.SampleID.astype(str))
    demo['cohort']=np.where(hb,'HBCC','NABEC')
    require(demo.SampleID.is_unique and annot.SampleID.isin(demo.SampleID).all(),'Enlace de datos demográficos')
    annot['cohort']=annot.SampleID.map(demo.set_index('SampleID').cohort)
    annot['subtype']=annot.InN_subtype.fillna(annot.ExN_subtype).fillna(annot.cell_type)
    return annot,demo
def run_design(folder,out):
    files=list(INDEX)
    a,d=load_design(folder)
    t=pd.read_excel(folder/files[1],engine='calamine')
    t['tipo']=t['Cell type'].map({v:k for k,v in TYPES.items()})
    require(len(t)==14 and not t.tipo.isna().any(),'Grupos de S2')
    q=a.groupby(['cohort','cell_type']).size().rename('observados').reset_index().rename(columns={'cohort':'Cohort','cell_type':'tipo'})
    z=t.merge(q,on=['Cohort','tipo'],validate='1:1')
    z['diferencia']=z.observados-z.Cells
    require(len(z)==14 and z.diferencia.ne(0).sum()==1 and z.loc[z.tipo.eq('VC')&z.Cohort.eq('NABEC'),'diferencia'].iat[0]==-30,'Tabla S2')
    emit(out,'cobertura',z)
    d['presente']=d.SampleID.isin(a.SampleID)
    stats=[]
    for bank,u in [('todos',d),*d.groupby('BrainBank')]:
        v=u[u.presente]
        stats.append(dict(banco=bank,muestras=len(u),con_nucleos=len(v),edad_min=v.Age.min(),edad_mediana=v.Age.median(),
             edad_max=v.Age.max(),edad_65=v.Age.ge(65).sum(),pmi_disponible=v.PMI.notna().sum(),sexo_disponible=v.Sex.notna().sum()))
    emit(out,'bancos',stats)
    blocks=[]
    for (cohort,ct),g in a.groupby(['cohort','subtype']):
        size=g.groupby('SampleID').size()
        blocks.append(dict(cohorte=cohort,tipo=ct,nucleos=len(g),muestras=len(size),al_menos_30=(size>=30).sum(),minimo=size.min(),
                       mediana=size.median(),maximo=size.max()))
    emit(out,'tipos',blocks)
    emit(out,'claves',[dict(nucleos=len(a),codigo_unico=a.cell_barcode.nunique(),codigo_muestra_unico=len(a.drop_duplicates(['cell_barcode','SampleID'])),
           coincidencia_literal=a.SampleID.isin(d.original).sum(),con_prefijo_banco=a.SampleID.isin(d.SampleID).sum())])
    book=pd.read_excel(folder/files[2],sheet_name=None,engine='calamine')
    rows=[]
    for sheet,q in book.items():
        name=q.columns[1]
        q=q[q.cell_type.eq('InN')&q[name].isin(['VGF','SST','RUNX2',PEAK])]
        for _,r in q.iterrows():
            rows.append(dict(tabla=sheet,clase=r.cell_type,origen='S3',rasgo=r[name],pendiente=r.slope,error=r.standard_error,
                                  p=r.p_value,fdr=r.p_value_bh,r2=r.r_squared))
    require(len(rows)==4,'S3')
    emit(out,'referencias',rows)
if __name__=='__main__':
    root=Path(sys.argv[1])
    run_design(root,root/'res')
