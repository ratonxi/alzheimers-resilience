"""Certificado y contraprueba de parámetros no identificables por construcción en R8."""
from r8_experimentos import *
def prove(text):
    tree=ast.parse(text)
    names=['dcv_scale','rph3a_girk_mult']
    found=[n for n in ast.walk(tree)if isinstance(n,ast.FunctionDef) and all(k in {arg.arg for arg in n.args.args}for k in names)]
    need(len(found)==1,'Motor único')
    body=found[0]
    eq=[n for n in ast.walk(body)if isinstance(n,ast.Assign)and any(isinstance(t,ast.Name)and t.id=='dcv_eff' for t in n.targets)]
    need(len(eq)==1,'Variable única')
    e=eq[0]
    need(ast.unparse(e.value)=='dcv_scale * rph3a_girk_mult','Producto')
    uses=[v for v in ast.walk(body)if isinstance(v,ast.Name)and v.id in names]
    need(len(uses)==2 and all(u.lineno==e.lineno for u in uses),'Algún uso independiente')
    core=[n for n in ast.walk(tree)if isinstance(n,ast.FunctionDef)and 'dcv_eff'in {arg.arg for arg in n.args.args}]
    need(len(core)==1,'Función con dcv_eff')
    z=core[0]
    eff=[n for n in ast.walk(z)if isinstance(n,ast.Name)and n.id=='dcv_eff']
    need(len(eff)==2,'Cantidad de efectos distinta')
    return ','.join(str(v.lineno)for v in sorted(eff,key=lambda n:n.lineno))
def main(root,out):
    keep_low()
    acts=prove(modified8(root/'fijado'))
    m=engine(root/'fijado',root/'ecuaciones')
    need(m.__name__=='r8_calc_d5586930519a6275','Motor')
    k='alterada'
    prm,op,mode=conditions(m)[k]
    product=prm['dcv_scale']*prm['rph3a_girk_mult']
    need(product==0.42 and prm['dcv_scale']==.6 and prm['rph3a_girk_mult']==.7,'Referencia')
    rows=[]
    for sb,a,b in [(88000,1.,product),(89000,product,1.)]:
        seeds=np.arange(sb,sb+16)
        p=root/'simulacion'/f'{k}_{sb}_0_16.npz'
        with np.load(p,allow_pickle=False)as v:
            need(json.loads(v['meta'].item())==[prm,op,mode,m.__name__],'Estado de referencia')
            pt=patterns(m,seeds,mode)
            np.testing.assert_array_equal(v['inputs'],pt)
            np.testing.assert_array_equal(v['seeds'],seeds)
            test=dict(prm,dcv_scale=a,rph3a_girk_mult=b)
            need(a*b==product,'Cambio del producto')
            print('Inicio',a,b,flush=True)
            result=m.run_numba_batch(m.build_architectures(seeds.tolist()),test,sb,False,pt,op)
            need(set(result)==set(v.files)-{'meta','seeds'},'Comparación incompleta')
            for key,x in result.items():
                ref=v[key]
                np.testing.assert_array_equal(ref,x)
                need(x.dtype==ref.dtype and x.tobytes()==ref.tobytes(),'Diferencia a nivel de bit')
                rows.append(dict(lote=sb,redes=len(seeds),origen_escala=prm['dcv_scale'],origen_factor=prm['rph3a_girk_mult'],
                       escala=a,factor=b,producto=product,usos=acts,variable=key,elementos=x.size,discrepancias=0,sha256=hashlib.sha256(x.tobytes()).hexdigest()))
    emit(pd.DataFrame(rows),out,'no_identificable')
    print('Iguales',len(rows),sum(i['elementos']for i in rows),flush=True)
if __name__=='__main__':main(*map(Path,sys.argv[1:3]))
