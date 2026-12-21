"""Recalcular desde el laboratorio en una carpeta nueva. Sin red, acciones externas ni cambios del código de origen."""
from pathlib import Path
import argparse,sys,subprocess,os,csv,time,hashlib
from r75_verificar import check_all,compare,need,ROOT,RES,F,BOX
def tasks(a):
    home=a.lab;cache=home/'data/reversion_20261219';sea=a.seattle or home/'data/resistencia_20261219'
    prev=a.anterior or cache/'r71/verificada_72/revision_72_final.parquet'
    ch=a.base_chembl or cache/'r71/chembl37'
    out=a.salida;pr=out/'predicciones';rev=out/'revision';fichas=out/'fichas'
    assays=out/'ensayos';ctx=out/'contexto';doc=out/'documentacion'
    tri=out/'trayectorias';tmp=out/'privado';multi=out/'multioma'
    c=out/'circuito';m=out/'medidas'
    if a.proteinas:yield 'vcell.round7_granin_dcv_vs_ssv_dissection',F/'pr5c01160_si_002.zip',out/'r75_elmkvist.tsv'
    if a.modelos:
        yield 'recalcular','--lab',home,'--fuentes',F,'--salida',pr
        yield 'comparar','--lab',home,'--predicciones',pr,'--anterior',prev,'--salida',rev
        yield 'evidence.consolidar',home,rev/'revision_75.parquet',fichas
    if a.inventario:yield 'evidence.inventario',home,out/'inventario'
    if a.chembl:
        yield 'evidence.actividades',ch,(fichas if a.modelos else RES)/'r75_reabiertas.tsv',assays
        yield 'evidence.contexto',assays,F,ctx
        yield 'evidence.documentos',ctx,RES/'r71_watanabe_comparacion.tsv',doc
    if a.multioma:
        from plataforma75.vcell.multioma import RNA,ATAC
        yield 'vcell.seattle',sea/RNA,out/'r75_escala.tsv'
        yield 'vcell.ver_atac',sea/ATAC,out/'r75_atac_estructura.tsv'
        yield 'vcell.multioma',sea,multi
        yield 'vcell.cotejo',multi,RES,out/'cotejo'
    if a.regiones:
        ar=out/'r75_archivos_regionales.tsv'
        yield 'vcell.archivos',sea,ar
        yield 'vcell.regionales',sea,tmp,tri,ar
        yield 'vcell.trayectorias',tmp,RES/'r75_referencia_seattle.tsv',tri
    if a.ventanas or a.regiones:
        yield 'vcell.localizacion',sea,tmp if a.regiones else a.ventanas,multi if a.multioma else RES,out/'ventanas'
    if a.circuito:
        for plan,seeds in [('referencia',[80000]),('control',[80000,81000]),('cruce',[80000,81000])]:
            for seed in seeds:
                yield 'circuit.simular',c,seed,plan,'--hilos',a.hilos
        yield 'circuit.round7_fast_gaba_vs_peptidergic_dcv_circuit',c,m
        yield 'circuit.round7_fast_gaba_vs_peptidergic_dcv_circuit',c,out/'controles','--semillas',80000,81000,'--grupos','sana','cambio','pam','dcv','completa','s11_28','--modos','par','unica'
        yield 'circuit.cruce',c,out/'cruce'
    if a.circuito or a.archivo:
        yield 'circuit.contraste',BOX/'anteriores',RES/'r7_auc_entera.tsv',c,m
def program():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--lab',required=True,type=Path)
    p.add_argument('--salida',required=True,type=Path)
    p.add_argument('--anterior',type=Path,help='Ruta de revision_72_final.parquet')
    p.add_argument('--seattle',type=Path,help='Carpeta con h5ad y hg38.parquet')
    p.add_argument('--base-chembl',type=Path,help='Carpeta con la copia 37')
    p.add_argument('--ventanas',type=Path,help='Caché local Sst ya verificada por vcell.regionales')
    for k in ('proteinas','modelos','inventario','chembl','multioma','regiones','archivo','circuito','plan'):
        p.add_argument('--'+k,action='store_true')
    p.add_argument('--hilos',type=int,default=2,choices=range(1,17))
    a=p.parse_args()
    for k,v in vars(a).items():
        if isinstance(v,Path):setattr(a,k,v.resolve())
    need(not(a.ventanas and a.regiones),'Con --regiones ya se calcula la caché de --ventanas.')
    need(not a.salida.exists(),'La salida debe ser una carpeta nueva.')
    need(not a.salida.is_relative_to(ROOT),'Seleccione una salida fuera del kit.')
    for folder in ('src','results','models','data/bbb','audit'):
        need(not a.salida.is_relative_to(a.lab/folder),'No use los originales como salida.')
    check_all()
    cmds=list(tasks(a));need(cmds,'Indique qué módulos recalcular.')
    print('Módulos seleccionados',len(cmds))
    for module,*args in cmds:print(' ·',module,*args)
    if a.plan:return
    need(a.lab.is_dir(),'Carpeta del laboratorio')
    a.salida.mkdir(parents=True,exist_ok=False)
    env=os.environ.copy()
    for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_MAX_THREADS','OMP_NUM_THREADS'):
        env[k]=str(a.hilos)
    flags=subprocess.CREATE_NO_WINDOW if os.name=='nt' else 0
    with (a.salida/'ejecucion.tsv').open('x',encoding='utf-8',newline='')as f:
        out=csv.writer(f,delimiter='\t',lineterminator='\n');out.writerow(['orden','modulo','estado','segundos'])
        for i,(module,*args)in enumerate(cmds,1):
            t=time.monotonic();print('Inicio',i,module,flush=True)
            cp=subprocess.run([sys.executable,'-u','-W','error','-m','plataforma75.'+module,*[str(x)for x in args]],
                env=env,cwd=ROOT,creationflags=flags,check=False)
            out.writerow([i,module,cp.returncode,round(time.monotonic()-t,3)]);f.flush()
            cp.check_returncode()
    # Only distributed, unmasked numerical reference products are compared.
    matched=[]
    for path in sorted(a.salida.rglob('r75_*.tsv')):
        if path.name=='r75_R6_identidad.tsv' or path.parent.name in ('inventario','privado'):continue
        if not (RES/path.name).exists():continue
        n=compare(path.parent,path.stem[4:])
        matched.append((path.relative_to(a.salida).as_posix(),n))
    need(matched or a.inventario,'Ningún producto cotejable')
    with (a.salida/'cotejos.tsv').open('x',encoding='utf8',newline='')as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['tabla','celdas']);w.writerows(matched)
    print('Tablas coincidentes',len(matched),'celdas',sum(n for _,n in matched))
if __name__=='__main__':program()
