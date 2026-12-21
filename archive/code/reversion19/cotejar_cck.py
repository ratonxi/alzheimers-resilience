"""Reproduce las tablas del modelo experimental 3xTg-AD. No usar para inferencias clínicas."""
from vf_paquete import args0,finish,ROOT,Path
import verificar_curvas as direct
import ck_secundarias,ck_funcion,ck_regiones,ck_cotas,ck_diseno,ck_trazas,ck_cruces
import numpy as np
def main():
 src,out=args0()
 v=direct.obtener(src/ck_funcion.B)
 direct.diagnostico(v)
 if (src/('ck_springer_'+direct.NOMBRE)).read_bytes()!=v:raise ValueError('Diferencia entre los dos originales.')
 # Comprobar simultáneamente los leídos con y sin Calamine.
 m,y,z=ck_cruces.input0(src)
 a,t=ck_trazas.inventory(src)
 prior=np.where(a.fig.isin(['6','7']))[0]
 key=lambda d: (d.fig,d.area,d.edad,d.brazo,d.col)
 lookup={key(a.iloc[i]):t[i,15:]for i in prior}
 for j,row in m.iterrows():
  label={'VEH':'veh90'if row.hoja=='Fig.7'else'veh','CCK-4':'CCK4','HT-267':'HT'}[row.brazo]
  num=int((m.iloc[:j].etiqueta==row.etiqueta).sum())+1
  q=(row.hoja[-1],row.area,row.mes,label,num)
  assert np.max(abs(y[j]-lookup[q]))<1e-10
 print('Doble lectura de',y.size,'valores posestímulo.',flush=True)
 ck_funcion.behavior(src,out)
 ck_regiones.gene_story(src,out)
 ck_cotas.run_curve(src,out)
 ck_diseno.run_design(src,out)
 ck_trazas.run_traces(src,out)
 ck_cruces.run_screen(src,out)
 ck_secundarias.aux(src,out)
 finish(out,num=31)
if __name__=='__main__':main()
