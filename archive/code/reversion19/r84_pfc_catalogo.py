"""Comparación de la resolución de todos los picos de S3 con el catálogo distribuido."""
from r84_captura import *
def main(root):
    t=pd.read_excel(root/list(INDEX)[2],sheet_name='Significant Peaks',engine='calamine')
    x=coordinates(pd.Index(t.peak))
    x['tipo']=t.cell_type
    require(len(x)==555 and ((x.pico==PEAK)&(x.tipo=='InN')).sum()==1,'Tabla S3')
    hfile=root/ATAC
    check=pd.read_csv(root/'res/r84_pfc_ejes_atac.tsv',sep='\t')
    with h5py.File(hfile,'r')as h:
        f=coordinates(pd.Index(getstr(h['var/_index'])))
        require(len(f)==check.rasgos.iat[0] and f.bp.eq(500).all(),'Catálogo')
    ch={k:a.sort_values('lo')for k,a in f.groupby('chr')}
    rows=[]
    for r in x.itertuples():
        y=ch[r.chr]
        a=y.lo.to_numpy()
        left=np.searchsorted(a,r.lo-500,side='right');right=np.searchsorted(a,r.hi,side='left')
        z=y.iloc[left:right]
        require(((z.hi>r.lo)&(z.lo<r.hi)).all(),'Intersección')
        u=combined_width(z.assign(lo=lambda q:q.lo.clip(lower=r.lo),hi=lambda q:q.hi.clip(upper=r.hi)))
        w=combined_width(z)
        require(0<=u<=r.bp and w>=u,'Cobertura')
        rows.append(dict(tipo=r.tipo,original=r.pico,longitud=r.bp,exacto=int(z.pico.eq(r.pico).any()),
           solapamientos=len(z),misma_region=int((r.pico==PEAK)),medido=u,fraccion=u/r.bp,sin_medir=r.bp-u,
           adicionales=w-u,alternativas=','.join(z.pico)))
    table=pd.DataFrame(rows)
    summary=[]
    for key,v in [('todas',table),*table.groupby('tipo')]:
        summary.append(dict(tipo=key,publicados=len(v),exactos=v.exacto.sum(),sin_zona=v.solapamientos.eq(0).sum(),sin_restos=v.adicionales.eq(0).sum(),
          completos=v.sin_medir.eq(0).sum(),anchura_mediana=v.longitud.median(),cobertura_mediana=v.fraccion.median(),
          bases=v.longitud.sum(),cubiertas=v.medido.sum(),extras=v.adicionales.sum()))
    info=table[table.misma_region.eq(1)]
    require(len(info)==1 and info.medido.iat[0]==500 and info.sin_medir.iat[0]==593,'Intervalo VGF')
    emit(root/'res','pfc_resolucion_s3',table)
    emit(root/'res','pfc_resolucion',summary)
    print(pd.DataFrame(summary).round(5).to_string(index=False),flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
