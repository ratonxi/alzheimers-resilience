from vf_paquete import args0,finish,ROOT
import verificar_morgan
import vf_tablas, vf_proyeccion, vf_pares, vf_comprobar, vf_maximos, vf_localizar, vf_lcr
if __name__=='__main__':
 src,out=args0()
 s=[src]
 verificar_morgan.test(src)
 vf_tablas.run_table(src,out)
 vf_proyeccion.run_project(s,out)
 print('Modelos reconstruidos',flush=True)
 vf_comprobar.run_rob(s,ROOT,out)
 vf_pares.run_pairs(s,out)
 vf_lcr.run_csf(src,out)
 vf_localizar.projections(s,out)
 print('Comparando lotes y parejas',flush=True)
 vf_maximos.runc(s,ROOT,out)
 import vf_ejes,vf_dentro,vf_tecnica
 vf_ejes.axes(s,out)
 vf_dentro.inside(s,out)
 print('Reconstrucción de la variación dentro de cada grupo',flush=True)
 vf_tecnica.main(s,out)
 finish(out,num=69)
