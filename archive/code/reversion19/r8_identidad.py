from r8_datos import *
import re
def cached(base,k,name='datos'):
    return pd.read_parquet(base/name/(k+'.parquet'))
def unique(table,key,col,reverse=False):
    a=table.iloc[::-1]if reverse else table
    return a.drop_duplicates(key).set_index(key)[col]
def assign_measured(d,kp,ko):
    out=d.copy()
    for k,t,name in [('WT',kp,'kpuu'),('KO',ko,'kpuu_ko')]:
        need(t.ik27.notna().all() and t.ik27.is_unique and t.ik27.str[:14].eq(t.ik14).all(),'Evidencia no unívoca')
        out[k+'_R8']=out['kpuu_measured_'+k.lower()]
        out[k+'_posibles']=out.inchikey_14.map(t.groupby('ik14').size()).fillna(0).astype(int)
        for tag,col,rev in [('primera','ik14',False),('ultima','ik14',True),('clave','ik27',False),('inversa','ik27',True)]:
            v=out['inchikey_'+col[2:]].map(unique(t,col,name,rev))
            if tag=='primera':need(np.allclose(out[k+'_R8'],v,equal_nan=True,rtol=1.e-6),'No se reproduce la primera coincidencia')
            elif tag=='inversa':need(v.equals(out[k+'_clave']),'Dependencia del orden con claves completas')
            else:out[k+'_'+tag]=v
        out[k+'_asignacion']=np.select([out[k+'_clave'].notna(),out[k+'_posibles']>0],['MISMA_CLAVE','SOLO_CONECTIVIDAD'],'SIN_REGISTRO')
    return out
def source_records(home,base):
    # All positive or negative labels remain separate. "S1" does not name a species.
    assay1,assay2=[cached(base,'Daood_'+k)for k in ('1','2')]
    w=cached(base,'watanabe')
    need(w.ik.is_unique and len(w)==50 and w.ik.eq(w.InChI.map(Chem.InchiToInchiKey)).all(),'Watanabe')
    trials=[];summ=[]
    for s,src in [(1,assay1),(2,assay2)]:
        for trans,kind,old,nn in [('ABCB1','Pgp_substrate','abcb1_substrate_s2',[197,607]),('ABCG2','BCRP_substrate','bcrp_substrate_s2',[94,507])]:
            u=src[src[kind].notna()].copy()
            need(len(u)==nn[s-1]and u[kind].isin([0,1]).all(),'Cobertura de '+kind)
            m=get(home,old,DATA) if s==2 else None
            if s==2:need(m.ik27.is_unique and len(m)==len(u),'Entradas de S2')
            num=restr=0
            keys=[]
            for row in u.itertuples():
                raw=row.ik;target=raw
                ptype='DIRECTA'
                if row.n_parts!=1:
                    need(s==2,'Separación inesperada en S1')
                    parts=Chem.GetMolFrags(Chem.MolFromSmiles(row.SMILES),asMols=True)
                    ids=[Chem.MolToInchiKey(UNC.uncharge(a)) for a in parts]
                    ids=[k for k in ids if k in set(m.ik27)]
                    need(len(ids)==1,'Registro sin componente seleccionado único')
                    target=ids[0];num+=1
                    # Retain trace of the historical model. No automatic transfer of mixture labels.
                    ptype='COMPONENTE_REVISAR';restr+=1
                keys.append(target)
                if s==2:
                    y=m.loc[m.ik27==target,'y']
                    need(len(y)==1 and int(y.iloc[0])==int(getattr(row,kind)),'Clase S2')
                need(len(target)==27,'Falta estructura base')
                trials.append(dict(fuente='S'+str(s),especie='NO_SEPARADA',bomba=trans,ik=target,clave_fuente=raw,
                        id_fuente=str(row.PID),tipo=ptype,clase=int(getattr(row,kind)),ratio=np.nan))
            if s==2:need(set(keys)==set(m.ik27),'Cobertura S2')
            summ.append(dict(fuente='S'+str(s),bomba=trans,n=len(u),si=int(u[kind].sum()),no=int((u[kind]==0).sum()),
                            mas_de_un_componente=num,solo_exactas=len(u)-restr,sin_segunda_capa=u.ik.str.contains('UHFFFAOYSA').sum(),
                            claves_tras_modelo=len(set(keys))))
    for sp in ('human','rat'):
        field=f'P-gp NFR_{sp} (sub or non-sub)'
        label=w[field].map({'sub':1,'non-sub':0})
        need(label.notna().all(),'Etiqueta de Watanabe')
        for i,k in enumerate(w.ik):
            trials.append(dict(fuente='Watanabe',especie=sp,bomba='ABCB1',ik=k,clave_fuente=k,
                  id_fuente=str(w.loc[i,'Compound_name']),tipo='DIRECTA',clase=int(label.iat[i]),ratio=w.loc[i,'P-gp NER_'+sp]))
    t=pd.DataFrame(trials)
    t['con']=t.ik.str[:14]
    return t,pd.DataFrame(summ)
def collapse(t):
    k=set(t)
    need(k.issubset({0,1}),'Clase inesperada')
    return {(): 'UNKNOWN',(0,):'NON_SUBSTRATE',(1,):'SUBSTRATE',(0,1):'CONFLICT(NON_SUBSTRATE/SUBSTRATE)'}[tuple(sorted(k))]
def paired_lookup(x,src):
    h=src[src.fuente.eq('Watanabe')].pivot(index='ik',columns='especie',values='clase')
    need(h.notna().all().all(),'Medición no emparejada')
    merged=src[~src.fuente.eq('Watanabe')][['bomba','con','clase']]
    a=pd.DataFrame(dict(bomba='ABCB1',con=h.index.str[:14],clase=h.max(axis=1).to_numpy()))
    merged=pd.concat([merged,a],ignore_index=True)
    wt=[]
    for abc,raw in [('ABCB1','abcb1_substrate_measured'),('ABCG2','bcrp_substrate_measured')]:
        old=merged[merged.bomba.eq(abc)].groupby('con').clase.agg(collapse)
        z=x.inchikey_14.map(old).fillna('UNKNOWN')
        need((x[raw]==z).all(),'Diferencia en '+abc+' combinado')
        x[abc+'_R8']=x[raw]
        s=src[src.bomba.eq(abc)]
        clauses=['S1','S2']+(['human','rat']if abc=='ABCB1'else[])
        for origin in clauses:
            q=s[s.fuente.eq(origin)|s.especie.eq(origin)]
            direct=q[q.tipo.eq('DIRECTA')]
            direct_table=direct.groupby('ik').clase.agg(collapse)
            asis=x.inchikey_27.map(direct_table).fillna('UNKNOWN')
            back=x.inchikey_27.map(direct.iloc[::-1].groupby('ik').clase.agg(collapse)).fillna('UNKNOWN')
            need(asis.equals(back),'El orden modifica '+abc)
            same=x.inchikey_27.isin(q.ik)
            possible=x.inchikey_14.isin(q.con)
            x[f'{abc}_{origin}']=asis
            x[f'{abc}_{origin}_tipo']=np.select([asis.ne('UNKNOWN'),same,possible],['MISMA_CLAVE','COMPONENTE_REVISAR','SOLO_CONECTIVIDAD'],'SIN_REGISTRO')
            wt.append(dict(bomba=abc,fuente=origin,n=len(x),conectividad=possible.sum(),misma_clave=asis.ne('UNKNOWN').sum(),
                        revisar_componente=(same&asis.eq('UNKNOWN')).sum(),solo_conectividad=(possible&~same).sum(),
                        sin_registro=(~possible).sum()))
        q=s[s.tipo.eq('DIRECTA')]
        x[abc+'_registro']=x.inchikey_27.map(q.groupby('ik').clase.agg(collapse)).fillna('UNKNOWN')
        x[abc+'_claves']=x.inchikey_14.map(s.groupby('con').ik.nunique()).fillna(0).astype(int)
    return x,pd.DataFrame(wt),h
def columns():
    return ['row','round_source','record_category','item_id','compound_name','inchikey_27','inchikey_14']
def clean_public(df):
    return df[df.item_id.str.fullmatch(r'CHEMBL\d+(?:_SSTR[24])?',na=False)&~internal(df)].copy()
def compare(home,base,out):
    d,kp,ko,ab,br=panels(home)
    x=d.reset_index(names='row').loc[~d.record_category.str.contains('ANNOTATION')].copy()
    need(x.inchikey_27.str.len().eq(27).all() and len(x)==520,'Filas')
    t,ss=source_records(home,base)
    a=assign_measured(x,kp,ko)
    a,summary,wt=paired_lookup(a,t)
    store_private(t,base/'identidad/enlaces_fuente.parquet')
    store_private(a,base/'identidad/auditoria.parquet')
    emit(ss,out,'procedencia')
    emit(summary,out,'bomba_origen')
    cross=[]
    for label,idx in [('todos',np.ones(len(wt),bool)),('disjuntos_S2',~wt.index.str[:14].isin(ab.ik14))]:
        for hum in (0,1):
            for rat in (0,1):
                cross.append(dict(muestra=label,n=sum(idx),humana=hum,rata=rat,filas=int((idx&wt.human.eq(hum)&wt.rat.eq(rat)).sum())))
    emit(pd.DataFrame(cross),out,'Watanabe_especie')
    keys=columns()+[k for k in a if k.startswith(('WT_','KO_','ABCB1_','ABCG2_'))]
    public=clean_public(a)[keys]
    emit(public,out,'claves_publicas')
    results=[]
    for cell,g in [('total',a),('por_clave',a.drop_duplicates('inchikey_27'))]+list(a.groupby('round_source')):
        for k in ('WT','KO','ABCB1','ABCG2'):
            old=g[k+'_R8']
            if k in ('WT','KO'):
                new=g[k+'_clave'];known=new.notna();equal=np.isclose(new,old,equal_nan=True)
                first=old.notna();order=int((~np.isclose(old,g[k+'_ultima'],equal_nan=True)).sum())
                uncertain=0
            else:
                new=g[k+'_registro'];known=new.ne('UNKNOWN');equal=new.eq(old)
                first=old.ne('UNKNOWN');order=np.nan
                uncertain=g.filter(regex='^'+k+'_.+_tipo$').eq('COMPONENTE_REVISAR').any(axis=1).sum()
            results.append(dict(bloque=cell,variable=k,n=len(g),consignadas=first.sum(),misma_clave=known.sum(),
                 mismo_valor=(known&equal).sum(),valor_distinto=(known&~equal).sum(),sin_exacta=(first&~known).sum(),
                 solo_nueva=(~first&known).sum(),revisar_componentes=uncertain,cambio_al_invertir_R8=order))
    e=pd.DataFrame(results);emit(e,out,'concordancia')
    print(e.head(8).to_string(index=False),flush=True)
    links=[]
    for h in a.itertuples():
        for j in t[t.con.eq(h.inchikey_14)].itertuples():
            form='EXACTA'if h.inchikey_27==j.ik and j.tipo=='DIRECTA'else ('COMPONENTE_REVISAR'if h.inchikey_27==j.ik else 'SOLO_CONECTIVIDAD')
            links.append(dict(row=h.row,round_source=h.round_source,record_category=h.record_category,item_id=h.item_id,compound_name=h.compound_name,
                  ik_destino=h.inchikey_27,bomba=j.bomba,fuente=j.fuente,entidad=str(j.id_fuente),especie=j.especie,
                  clase_en_fuente=j.clase,ratio_si_consta=j.ratio,ik_comparada=j.ik,ik_original=j.clave_fuente,comparacion=form))
    lt=pd.DataFrame(links)
    emit(lt[~internal(lt)],out,'mediciones_separadas')
    recs=[]
    m=get(home,'oof_kpuu_brain_v8')
    for key,v in kp.groupby('ik14'):
        if len(v)<2:continue
        for r in v.sort_values('ik27').itertuples():
            recs.append(dict(ik14=key,ik27=r.ik27,fuente=r.source_assay_v8,tipo_especie=r.species_v8,
                 valor=r.kpuu,razon_max_min=v.kpuu.max()/v.kpuu.min(),grupo=r.scaffold_fold,valor_fuera=10**float(m.loc[m.ik27.eq(r.ik27),'pred_ensemble'].iloc[0]),
                 asignado_anterior=kp.loc[kp.ik14.eq(key),'kpuu'].iat[0],ultimo=kp.loc[kp.ik14.eq(key),'kpuu'].iat[-1],
                 n_coinciden=(a.inchikey_27==r.ik27).sum()))
    emit(pd.DataFrame(recs),out,'orden_WT')
    print('Mediciones de bombas en otras claves o compuestos múltiples',flush=True)
    z=lt[lt.comparacion!='EXACTA']
    print(z[~internal(z)][['row','compound_name','bomba','fuente','comparacion']].to_string(index=False),flush=True)
if __name__=='__main__':compare(*[Path(t)for t in sys.argv[1:]])
