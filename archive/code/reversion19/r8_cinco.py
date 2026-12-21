"""R8. Cruce factorial de cinco bloques de constantes del simulador, en dos diseños."""
from r8_experimentos import *
from r8_reserva import loadjob
import itertools,time
COHORTS={'origen':(88000,89000),'exigente':(98000,99000)}
KNOWN={'origen':{0:'alterada',8:'solo_llenado',16:'solo_plasticidad',24:'ambos',31:'referencia'},
       'exigente':{31:'prueba_dura'}}
KEYS=[('atp_rate',),('ssv_scale',),('dcv_scale','rph3a_girk_mult'),Q,POST_TAGS]
FACTOR=['ATP','vesiculas_pequenas','vesiculas_densas','llenado','plasticidad']
EXPECTED='r8_calc_d5586930519a6275'
def target(series,mask):
    return KNOWN[series].get(mask,'cruce_'+series+'_'+str(mask).zfill(2))
def options(c,series,mask):
    a=c['alterada'][0];b=c['referencia'][0]
    flat=sum(KEYS,())
    need(set(a)==set(b) and len(flat)==len(set(flat)) and set(flat)=={k for k in a if a[k]!=b[k]},'Un cambio no previsto')
    need(0<=mask<32 and series in COHORTS,'Diseño incorrecto')
    v=dict(a)
    for j,key in enumerate(KEYS):
        if mask&(1<<j):
            for x in key:v[x]=b[x]
    if series=='exigente':
        v['ibd_post_frac']=0.
        return v,1,'margen'
    return v,0,'equipo'
def schedule(group):
    items=[]
    for z in [24,25,26,28,30,29,27,31,16,20,17,18,19,21,22,23,0,1,2,4,3,5,6,7,8,9,10,12,11,13,14,15]:
        for series in COHORTS:
            if z in KNOWN[series]:continue
            if (group=='resto'and z>=24)or(group=='tres'and z<24):continue
            items.append((series,z))
    need(len(items)==dict(tres=13,resto=45,todos=58)[group]==len(set(items)),'Distribución')
    return items
def validate(root,m,c):
    need(m.__name__==EXPECTED,'Motor')
    for s,known in KNOWN.items():
        for j,key in known.items():
            prm,op,mode=options(c,s,j)
            need((prm,op,mode)==c[key],'No reproduce '+key)
            v,p,r,q=loadjob(root,key,COHORTS[s],keys=['inputs','seeds'])
            need((p,r,q)==(prm,op,mode),'Referencias')
            np.testing.assert_array_equal(v['inputs'],patterns(m,v['seeds'],mode))
def start(root,group,first,end):
    keep_low()
    m=engine(root/'fijado',root/'ecuaciones')
    settings=conditions(m)
    validate(root,m,settings)
    dest=root/'simulacion'
    items=schedule(group)
    print('Diseño',group,first,end,len(items),m.__name__,flush=True)
    for series,z in items[first:end]:
        job=target(series,z)
        prm,op,mode=options(settings,series,z)
        stamp=json.dumps([prm,op,mode,m.__name__],sort_keys=True)
        for sb in COHORTS[series]:
            for lo in range(0,64,16):
                hi=lo+16
                path=dest/f'{job}_{sb}_{lo}_{hi}.npz'
                seeds=np.arange(sb+lo,sb+hi)
                pt=patterns(m,seeds,mode)
                checks(pt,mode)
                if path.exists():
                    with np.load(path,allow_pickle=False)as v:
                        need(v['meta'].item()==stamp,'Parámetros')
                        np.testing.assert_array_equal(v['seeds'],seeds)
                        np.testing.assert_array_equal(v['inputs'],pt)
                    continue
                print('Inicio',path.name,flush=True)
                ts=time.monotonic()
                result=m.run_numba_batch(m.build_architectures(seeds.tolist()),prm,sb,False,pt,op)
                need(all(np.isfinite(v).all() for v in result.values()),'Salida incompleta')
                need(result['sp_late'].shape==(16,4,32),'Forma de lectura')
                np.testing.assert_array_equal(result['inputs'],pt)
                if op:need(not np.any(result['audit'][:,:,:3]),'Signo')
                tmp=path.with_suffix('.nuevo.npz')
                np.savez_compressed(tmp,meta=stamp,seeds=seeds,**result)
                os.replace(tmp,path)
                print('OK',job,int(seeds[0]),round(time.monotonic()-ts,1),flush=True)
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('root',type=Path)
    parser.add_argument('grupo',choices=['tres','resto','todos'])
    parser.add_argument('--tramo',nargs=2,type=int,default=(0,None))
    args=parser.parse_args()
    start(args.root,args.grupo,*args.tramo)
