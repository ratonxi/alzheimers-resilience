"""Comparar dos genes con genes de referencia a idéntica resolución del atlas."""
from r84_sea_nucleos import *
ZONES=[('MTG','10Xv3.1'),('DFC','10Xv3.1'),('ITG','10xV3.1_HT'),('STG','10xV3.1_HT')]
def compare(root,cl):
    t=controls(root,cl)
    raw=retrieve(root,cl)
    checked=pd.read_csv(root/f'res/r84_sea_dentro_{cl}.tsv',sep='\t')
    pool=[];summary=[];expo=[]
    for r,tech in ZONES:
        h=raw.loc[(raw.r==r)&(raw.assay==tech)&~raw.failure].reset_index(drop=True)
        if not len(h):continue
        cd=codes(h)
        key=dict(tipo=cl,region=r,metodo=tech)
        z0,aa=process(h,'principal',cd)
        ref=checked.loc[(checked.region==r)&checked.metodo.eq(tech)&checked.modelo.eq('principal')&checked.seleccion.eq('todos')].iloc[0]
        np.testing.assert_allclose(z0['diferencia'],ref.diferencia,rtol=1.e-10,atol=1.e-14)
        print(cl,r,len(h),'control de abundancia',flush=True)
        for goal in ['RUNX2','VGF']:
            q=t.loc[t.region.eq(r)&t.objetivo.eq(goal)].sort_values('posicion')
            if not len(q):continue
            require(len(q)==100 and q.posicion.tolist()==list(range(1,101)),'Panel')
            entries=[]
            for row in q.itertuples():
                x,y=('RUNX2',row.gen)if goal=='VGF'else(row.gen,'VGF')
                z,a=process(h,'principal',cd,x,y)
                entries.append(dict(**key,reemplazado=goal,gen=row.gen,posicion=row.posicion,
                  total_x=h[x].gt(0).sum(),total_y=h[y].gt(0).sum(),**z))
            pool.extend(entries)
            table=pd.DataFrame(entries)
            for tag,v in [('todos',table),('soporte',table.loc[table.positivos_utiles.ge(50)&table.personas.ge(15)])]:
                if not len(v):continue
                for metric in ['diferencia','dif_umi','razon','odds_MH']:
                    vals=v[metric].dropna()
                    if not len(vals):continue
                    value=z0[metric]
                    summary.append(dict(**key,reemplazado=goal,filtro=tag,metrica=metric,observado=value,
                         validos=len(vals),menor_igual=int(np.sum(vals<=value))if np.isfinite(value)else np.nan,
                         p05=vals.quantile(.05),mediana=vals.median(),p95=vals.quantile(.95)))
        for mark in ['FOS','FOSB','EGR1','ARC','NPAS4','JUNB','NR4A3','CREB1','BACH1','HSPA1A','HSPA1B',
                   'MALAT1','RPH3A','RAB3B','NRN1','SCG2','SCG3','SST','SYT1','SYP','GAD1','GAD2','SLC32A1']:
            for x,y in [('RUNX2',mark),(mark,'VGF')]:
                z,a=process(h,'principal',cd,x,y)
                expo.append(dict(**key,respuesta=x,marcador=y,total_x=h[x].gt(0).sum(),total_y=h[y].gt(0).sum(),**z))
    for k,v in [('comparadores',pool),('referencias',summary),('actividad',expo)]:emit(root/'res','sea_dentro_'+k+'_'+cl,v)
    u=pd.DataFrame(summary)
    print(u[(u.filtro=='todos')&(u.metrica=='diferencia')][['region','tipo','reemplazado','observado','validos','menor_igual','p05','mediana','p95']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':
    for cl in sys.argv[2:]:compare(Path(sys.argv[1]),cl)
