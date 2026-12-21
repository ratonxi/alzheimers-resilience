"""Comprobaciones posteriores sobre valores extremos y solapamiento con la cartera histórica."""
from r8_distribucion_cortes import *
def extra(home,base,out):
    d=prepare(base)
    a=d[d.cuerpo.eq('BPR')&d.fuera].copy()
    old=pd.read_parquet(base/'r2/total.parquet')
    selected=pd.read_parquet(base/'identidad/reglas.parquet')
    z0=combine(a)
    links=[]
    for src,t in [('R2',old),('R8_moleculas',selected)]:
        # Aquí la clave de la molécula puntuada tiene que coincidir, nunca un centro quiral distinto.
        q=t[['inchikey_27','HISTORICA'if src=='R2'else 'v8_gate_pass_no_ddi_veto','pasa_recorte']].merge(z0[['p','y','cruza']],left_on='inchikey_27',right_index=True,how='inner',validate='m:1')
        for k,r in [('todas',q),('historia_si',q[q.HISTORICA]) if src=='R2'else ('equipo_si',q[q.v8_gate_pass_no_ddi_veto]),
             ('recorte_si',q[q.pasa_recorte]),('recorte_no',q[~q.pasa_recorte])]:
            u=r.drop_duplicates('inchikey_27')
            links.append(dict(panel=src,seleccion=k,filas=len(r),estructuras=len(u),
              mayor_igual=int((u.y>=-1).sum()),bajo=int((u.y< -1).sum()),varia=int(u.cruza.sum()),
              puntuacion_baja=int((u.p<.2).sum()),positiva_baja=int(((u.p<.2)&(u.y>=-1)).sum())))
        links[-4]['panel_total']=len(t)
    joined=set(old.inchikey_27.str[:14])|set(selected.inchikey_27.str[:14])
    rows=[]
    def estimate(mask,label):
        z=combine(mask)
        for t in (.20,.25,.5):
            vals=stats_for_cut(z,t)
            rows.append(dict(escenario=label,actividades=len(mask),documentos=mask.doc.nunique(),corte=t,**vals))
    estimate(a,'todos')
    estimate(a[~a.ik.str[:14].isin(joined)],'fuera_R2_y_R8')
    for maxv in (10,100):
        doc=a.loc[a.standard_value>maxv,'doc'].unique()
        estimate(a[~a.doc.isin(doc)],f'sin_documentos_con_mas_de_{maxv}')
        # Adverso hipotético, no afirmar que fueran porcentajes.
        b=a.copy()
        b.loc[b.doc.isin(doc),'y']-=2.
        estimate(b,f'dividir_por_100_documentos_con_mas_de_{maxv}')
    emit(pd.DataFrame(rows),out,'BPR_extremos')
    emit(pd.DataFrame(links),out,'BPR_enlace')
if __name__=='__main__':extra(*map(Path,sys.argv[1:4]))
