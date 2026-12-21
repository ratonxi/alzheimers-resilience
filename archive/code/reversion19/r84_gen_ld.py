"""Alineación de marcadores de referencia para completar el panel de 39 genes."""
from r84_gen_ld_fuente import *
from r84_gen_cruce import join,holm
import collections
def reference(name,d):
    if not d:return dict(rs=name,motivo='sin_referencia')
    pos=[m for m in d.get('mappings',[]) if m.get('assembly_name')=='GRCh38'and m.get('coord_system')=='chromosome'and 'chr'+m['seq_region_name']in autos and m['start']==m['end']]
    if len(pos)!=1:return dict(rs=name,motivo='no_univoco')
    z=pos[0]
    dat=dict(rs=name,chr='chr'+z['seq_region_name'],pos=z['start'],ens=d['name'],alelos=z.get('allele_string',''))
    pair=dat['alelos'].split('/')
    if d['name']!=name:return dict(**dat,motivo='id_cambiado')
    if z['strand']!=1:return dict(**dat,motivo='hebra')
    if len(set(pair))!=2 or len(pair)!=2 or not set(pair).issubset(set('ACGT')):return dict(**dat,motivo='no_bialelico')
    return dict(**dat,ref=pair[0],alt=pair[1],Allele=pair[1],motivo='valido')
def sources(labels):
    entries=[];info={};potential={};inventory=[]
    for f in sorted(root.glob('*.json')):
        key=f.stem
        if key.startswith(('tabla_','ld_'))and key.split('_')[1]not in labels:continue
        row=json.loads(f.read_bytes())
        q=row['result']
        inventory.append(dict(fichero=f.name,url=row['url'],http=row['http'],fecha=row['fecha'],sha256=hash0(f,'sha256'),sha_respuesta=row['sha_cuerpo'],items=len(q)))
        if key.startswith('tabla_'):
            for who in row['ids']:
                t=reference(who,q.get(who))
                if who in info:assert t==info[who]
                info[who]=t
        if key.startswith('ld_'):
            who=key.split('_')[-1]
            if isinstance(q,list):
                potential[who]=q
                for v in q:
                    a=v['variation2'] if v['variation1']==who else v['variation1']
                    if a!=who and re.fullmatch(r'rs\d+',a):
                        entries.append(dict(origen=who,candidato=a,r2=float(v['r2']),dprima=float(v['d_prime'])))
            else:potential[who]=None
    assert all(x in potential and x in info for k in labels for x in select(k))
    edge=pd.DataFrame(entries).drop_duplicates()
    assert not edge.duplicated(['origen','candidato']).any()
    assert set(edge.candidato).issubset(set(info))
    return pd.DataFrame(list(info.values())),edge,potential,pd.DataFrame(inventory)
def cross(ref):
    u=ref[ref.motivo=='valido'].reset_index(drop=True).copy()
    u['duplicado']=False;u['qval']=1.;u['ENSG']='otro'
    a=join(u)
    return ref.merge(a[['rs','mapeo','chr37','b37','hebra','cotejo','recuperado','par_gwas','palindromo',*GW]],how='left',on='rs',validate='one_to_one')
def annotation(s,meta):
    r=meta.loc[s.variant_id]
    if r.motivo!='valido':return r.motivo
    if r.chr!=s.chr or r.pos!=s.pos:return 'posicion_distinta'
    if set([s.ref,s.alt])!=set([r.ref,r.alt]):return 'alelos_distintos'
    return 'valido'
def pick(s,meta,possible,edges,thr):
    t=dict(serie=s.serie,gen=s.gen,ENSG=s.ENSG,rs=s.variant_id,trio=s.trio,estado_original=s.cotejo,qval=s.qval,umbral=thr)
    if pd.notna(s.p):
        return dict(**t,elegido=s.variant_id,r2=1.,distancia=0,via='directa',palindromo=s.palindromo)
    if pd.isna(s.feature):return dict(**t,via='sin_fila_cis')
    tag=annotation(s,meta)
    values=possible[s.variant_id]
    if values is None:return dict(**t,via='fallo_servicio')
    t.update(total=len(values),referencia=tag)
    if tag!='valido':return dict(**t,via=tag)
    if len(values)==0:return dict(**t,via='respuesta_vacia')
    e=edges[edges.origen.eq(s.variant_id)&edges.r2.ge(thr)].copy()
    if not len(e):return dict(**t,via='sin_candidato_umbral')
    e=e.merge(meta.reset_index(),left_on='candidato',right_on='rs',how='left',validate='many_to_one')
    e['distancia']=abs(e.pos-s.pos)
    hit=e[e.motivo.eq('valido')&e.chr.eq(s.chr)&e.distancia.le(500000)&e.cotejo.isin(['alineado','complementario'])].copy()
    # Orden independiente de cualquier valor p. Se consulta el GWAS solo para comprobar presencia y alelos.
    t.update(superan=len(e),disponibles=len(hit))
    if not len(hit):return dict(**t,via='ninguno_emparejado')
    hit['numero']=hit.candidato.str[2:].astype(int)
    a=hit.sort_values(['r2','distancia','numero'],ascending=[False,True,True]).iloc[0]
    return dict(**t,via='aproximada',elegido=a.candidato,r2=a.r2,distancia=a.distancia,palindromo=a.palindromo)
def check_second(edges):
    # Repetir por el otro sentido algunas de las parejas sin usar la selección basada en el GWAS.
    out=[]
    subset=edges[edges.r2>=.8].sort_values(['origen','r2','candidato'],ascending=[True,False,True]).drop_duplicates('origen').head(4)
    for r in subset.itertuples():
        pairs=ask('vuelta_'+r.candidato,'ld/human/'+r.candidato+'/'+pop+'?r2=0.5;window_size=500')
        ok=[v for v in pairs if r.origen in [v['variation1'],v['variation2']]]if isinstance(pairs,list)else[]
        out.append(dict(original=r.origen,alternativa=r.candidato,r2_ida=r.r2,r2_vuelta=float(ok[0]['r2'])if ok else np.nan,coincide=bool(ok)and abs(float(ok[0]['r2'])-r.r2)<.00001))
    assert len(out)>=2
    return out
def execute(mode):
    labels=['trio']if mode=='trio'else['trio','resto']
    t=tabla(OUT/'r84_gen_panel_cis.tsv')
    sel=t.prioritario&(t.trio if mode=='trio'else True)
    q=t[sel & t.prueba.eq('COGRES')].copy()
    assert len(q)==(24 if mode=='trio'else 312)
    before=q.p.notna().sum()
    print(mode,len(q),before,flush=True)
    ref,edge,potential,inventory=sources(labels)
    refs=cross(ref)
    if mode=='trio':
        checks=check_second(edge)
        emit(OUT,'gen_ld_vuelta',checks)
        ref,edge,potential,inventory=sources(labels)
    indexed=refs.set_index('rs')
    records=[]
    for s in q.itertuples():
        for thr in ([.8,.95,.5]if s.trio else [.8]):
            row=pick(s,indexed,potential,edge,thr)
            records.append(row)
    u=pd.DataFrame(records)
    assert (u.via.eq('directa')&u.umbral.eq(.8)).sum()==before
    # Vincular con p después de decidir el sustituto.
    direct=t[sel].set_index(['serie','gen','prueba']).p
    tests=[]
    for r in u.to_dict('records'):
        for key in GW:
            if r['via']=='directa':p=direct[r['serie'],r['gen'],key]
            elif r['via']=='aproximada':p=indexed.loc[r['elegido'],key]
            else:p=np.nan
            assert np.isfinite(p)==(r['via']in ('directa','aproximada'))
            tests.append(dict(**r,prueba=key,p=p))
    x=pd.DataFrame(tests)
    res=[]
    for label,flag in [('trio',x.trio),('panel',x.umbral.eq(.8)&(mode=='panel'))]:
        if not flag.any():continue
        for th,qt in x[flag].groupby('umbral'):
            for group,f in [('principal',qt.prueba.eq('COGRES')),('cuatro',qt.serie.notna())]:
                ids=qt.index[f];a=x.loc[ids]
                k='holm_'+label+'_'+group
                x.loc[ids,k]=holm(a.p.fillna(1))
                x.loc[ids[~a.p.notna()],k]=np.nan
                if label=='trio':x.loc[ids,k+'_3']=(3*x.loc[ids,k]).clip(upper=1.)
                res.append(dict(grupo=label,contraste=group,umbral=th,n=len(a),observadas=a.p.notna().sum(),directas=a.via.eq('directa').sum(),por_referencia=a.via.eq('aproximada').sum(),
                    marcadores=a.elegido.nunique(),minimo=a.p.min(),holm_min=x.loc[ids,k].min(),minimo_estimado=a.p[a.via.eq('aproximada')].min()))
    cols=[m for m in refs.columns if m not in GW+('recuperado',)]
    emit(OUT,'gen_ld_variantes_'+mode,refs[cols].sort_values('rs'))
    emit(OUT,'gen_ld_pares_'+mode,edge.sort_values(['origen','candidato']))
    emit(OUT,'gen_ld_pruebas_'+mode,x.sort_values(['serie','gen','prueba','umbral']))
    emit(OUT,'gen_ld_resumen_'+mode,res)
    emit(OUT,'gen_ld_inventario_'+mode,inventory)
    print(x[x.trio&x.prueba.eq('COGRES')&x.umbral.eq(.8)].via.value_counts().to_dict(),flush=True)
if __name__=='__main__':execute(sys.argv[1])
