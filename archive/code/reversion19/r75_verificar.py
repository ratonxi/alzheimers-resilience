"""Guía en R75_INSTRUCCIONES.md. Sin opciones, solo usa la biblioteca estándar."""
from pathlib import Path
import tempfile,hashlib,sys,csv,os,math,re,argparse
ROOT=Path(__file__).resolve().parent
RES=ROOT/'res';F=ROOT/'fuentes';BOX=ROOT/'calculo'
def need(ok,msg):
    if not ok: raise ValueError(msg)
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def table(name):
    with (RES/f'r75_{name}.tsv').open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f,delimiter='\t'))
def check_all():
    u=(ROOT/'SHA256.txt').read_text(encoding='ascii').splitlines()
    seen=set()
    for line in u:
        c,name=line.split('  ',1)
        p=ROOT/name
        need(p.resolve().is_relative_to(ROOT) and not p.is_symlink() and p.is_file()and name not in seen,'Falta archivo o ruta duplicada '+name)
        need(digest(p)==c,'Ha cambiado '+name)
        seen.add(name)
    for f in (ROOT/'plataforma75').rglob('*.py'):
        need(f.relative_to(ROOT).as_posix()in seen,'Módulo ajeno al paquete')
    print('Huellas verificadas',len(seen),flush=True)
    for f in ROOT.glob('*.md'):
        for link in re.findall(r'\]\(([^)]+)\)',f.read_text(encoding='utf-8-sig')):
            if not link.startswith(('https://','http://')):
                name=link.split('#')[0]
                need(not name or name in seen,'Falta el enlace '+link)
    test=table('reglas')
    need(len(test)==24 and all(int(t['cambios'])==int(t['cambios_inhibicion'])==0 for t in test),'Reproducción de reglas')
    m=table('revision')
    need(sum(int(a['filas']) for a in m)==13972 and len(m)==6,'Tamaño')
    need({int(a['ronda']):int(a['reapertura'])for a in m}=={1:18,2:194,3:240,4:23,5:1,7:3},'Decisiones')
    d=table('fichas_documentadas')
    need(len(d)==len(set(t['clave_entrada']for t in d))==452,'Cómputo de estructuras')
    rows=[r for t in d for r in t['fila_nueva'].split('|')]
    need(len(rows)==len(set(rows))==461 and 'UNKNOWN'not in rows,'Referencias a filas')
    need(sum(t['estado_transporte']=='UNKNOWN'for t in d)==430 and
        sum(t['clase_sustrato_positiva']=='True'for t in d)==13,'Estados de sustrato')
    need(all(t['exposicion_humana_validada_en_esta_revision']=='UNKNOWN' and t['uso_para_seleccion_automatica']=='NO'for t in d),'Límites de uso')
    need(len(table('evidencia_contextual'))==52 and len(table('registros_abc'))==134,'Correspondencias')
    t=table('control_tres')
    need(len(t)==3 and all(i['coincidencia_local_y_web']=='True'for i in t)and sum(i['incluido_en_las_452']=='True'for i in t)==1,'Fichas externas')
    print('Revisión de 13.972 filas, 461 cambios de R2 a R7 y 452 estructuras. Sin indicación clínica.',flush=True)
    m=table('elmkvist')
    need(len(m)==29 and all(i['fraccion'].startswith('sinaptosomas')==(i['tabla']in ('S5','S6'))for i in m),'Fracciones')
    for t in m:
        need(abs(100*math.expm1(math.log(2)*float(t['log2']))-float(t['porcentaje']))<1e-8,'Cambio relativo')
    need(len(table('multioma'))==384 and len(table('interaccion'))==192 and len(table('actividad'))==28,'Multioma')
    need(all(r['sobre_1e_8']=='0'for r in table('pruebas_seattle')),'Cotejo de Seattle')
    w=table('ventanas')
    need(len(w)==704 and len(table('seleccion'))==180 and len(table('anchura'))==288,'Familias y localización')
    m=[i for i in w if i['gen']=='VGF'and i['estrato']=='IntHigh_ADNC'and i['region']=='solo_fuera_del_gen']
    need(len(m)==1 and (m[0]['observados_cero'],m[0]['observados_ambos'])==('27','12'),'Intervalos vecinos')
    j=table('rangos')
    need(sum(int(r['rangos_distintos_X']) for r in j)==462 and sum(int(r['rangos_distintos_log_directo'])for r in j)==0,'Desempates de rango')
    need(len(table('distractores'))==24 and sum(int(t['aciertos']) for t in table('distractores'))==1536,'Cobertura de tareas')
    for t in table('distractores'):
        need(int(t['senuelo_unico'])==int(t['un_solo_grupo'])+int(t['varios_con_maximo_unico']),'Definición de ganador')
    need(sum(int(x['empates_rotos'])for x in table('distractores'))==16043,'Desempates de fracción')
    print('Verificados los controles de escalas, fracciones, cobertura, silencios y máximos.',flush=True)
def compare(folder,name):
    import pandas as pd
    fn='r75_'+name+'.tsv'
    kw=dict(sep='\t',low_memory=False)
    a=pd.read_csv(folder/fn,**kw);b=pd.read_csv(RES/fn,**kw)
    pd.testing.assert_frame_equal(a,b,check_dtype=False,check_exact=False,atol=1.e-9,rtol=1.e-9,obj=fn)
    return int(a.size)
def calculate(tmp):
    import pandas as pd,numpy as np,unittest
    import test_plataforma75 as first,test_control75 as second
    from plataforma75.bbb.contrato import PUBLIC,PRED,read_evidence,attach,composite
    from plataforma75.evidence import consolidar,contexto,documentos
    from plataforma75.vcell.round7_granin_dcv_vs_ssv_dissection import dissect
    from plataforma75.vcell import cotejo
    from plataforma75.circuit.contraste import tally
    from plataforma75.evidence.inventario import live
    live(ROOT/'plataforma75')
    suite=unittest.TestSuite([unittest.defaultTestLoader.loadTestsFromModule(w)for w in (first,second)])
    tr=unittest.TextTestRunner(verbosity=1).run(suite)
    need(tr.wasSuccessful() and not tr.skipped and tr.testsRun>=40,'Errores u omisiones')
    checks={}
    def match(folder,*labels):
        for label in labels:checks[label]=compare(folder,label)
    # Unknowns and key-specific evidence from the two worksheets.
    a=pd.read_parquet(BOX/'revision_sin_disenos.parquet')
    b=pd.read_parquet(BOX/'siete_exclusiones.parquet')
    need(len(a)==13965 and not a.virtual.any() and b.virtual.all()and len(b)==7,'Exclusiones')
    need(not b.revisar_por_cambio.any()and b.clave_entrada.str.startswith('PRIVADO_').all(),'Separación de los diseños')
    ev=read_evidence(F/PUBLIC)
    need(len(ev)==8396,'Claves del artículo')
    e=attach(a[['clave_entrada']].copy(),ev)
    for k in e:
        if k in a:need(a[k].eq(e[k]).all(),'Discrepancia en '+k)
    for val in (0.,1.,np.nan):
        changed=a.assign(**{PRED:val,PRED+'_raw':val})
        pd.testing.assert_series_equal(composite(changed),a.bbb_composite_score,check_names=False,check_exact=True)
    x=pd.concat([a,b],ignore_index=True).sort_values(['ronda','fila']).reset_index(drop=True)
    for k in ('sin_veto_aislado','sin_excepciones','sin_kp','sin_prediccion'):
        need(x[k].eq(x['archivada_'+k]).all(),'Divergencia '+k)
    y=consolidar.aligned(x)
    rows=[]
    for name,q in [('R2_R7',y[y.ronda>=2]),('R1_R7',y)]:
        row,z,warnings=consolidar.summarize(name,q)
        rows.append(row)
        cols=['ronda','fila','id_chembl',consolidar.KEY,'revision_75','fila_aviso_en_otra','filtro_geriatrico_anterior','advertencia_destacada_anterior']
        contexto.emit(warnings[cols],tmp,'avisos_'+name)
        if name=='R2_R7':contexto.emit(z[z.revisar_por_cambio],tmp,'reabiertas')
    contexto.emit(pd.DataFrame(rows),tmp,'cruce')
    match(tmp,'reabiertas','cruce','avisos_R1_R7','avisos_R2_R7')
    ctx=tmp/'contexto';doc=tmp/'documentacion'
    contexto.main(BOX/'ensayos',F,ctx)
    match(ctx,'control_tres','registros_abc','permeabilidad_abc','objetivos_abc','cobertura_abc')
    documentos.main(ctx,RES/'r71_watanabe_comparacion.tsv',doc)
    match(doc,'fichas_documentadas','evidencia_contextual','origen_ratios')
    v=dissect(F/'pr5c01160_si_002.zip')
    v.to_csv(tmp/'r75_elmkvist.tsv',sep='\t',index=False,lineterminator='\n')
    match(tmp,'elmkvist')
    cotejo.run(RES,RES,tmp)
    match(tmp,'pruebas_seattle','actividad_cambios','escala_cambios')
    from plataforma75.vcell.localizacion import correct
    from plataforma75.vcell.multioma import exported
    exported(correct(pd.read_csv(RES/'r75_multioma.tsv',sep='\t')),tmp,'seleccion')
    match(tmp,'seleccion')
    tally(BOX/'anteriores',RES/'r7_auc_entera.tsv',tmp/'sin_simular',tmp)
    match(tmp,'control_secuencia','distractores')
    pd.DataFrame([dict(tabla=k,celdas=v) for k,v in checks.items()]).to_csv(tmp/'cotejos.tsv',index=False,sep='\t',lineterminator='\n')
    print('Reproducidas y comparadas',len(checks),'tablas y',sum(checks.values()),'celdas.',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--calcular',action='store_true')
    p.add_argument('--salida',type=Path,help='Directorio nuevo. Si se omite, usa una carpeta temporal.')
    args=p.parse_args()
    check_all()
    if args.calcular:
        os.environ['R75_CAJA']=str(BOX)
        if args.salida is None:
            with tempfile.TemporaryDirectory(prefix='r75_')as d:calculate(Path(d))
        else:
            args.salida.mkdir(parents=True,exist_ok=False)
            calculate(args.salida)
