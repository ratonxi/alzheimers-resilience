from construir import *
def main():
 d={}
 for k in ('calibrar_memoria calibrar_pesos calibrar_rango calibrar_tejido contraste_ajustes contraste_interaccion contraste_muestra contraste_submuestras imagen_acuerdo imagen_delta imagen_diez imagen_partes imagen_quitar imagen_recuento imagen_repite imagen_suma marcador_comparacion marcador_imagen marcador_memoria xy_acuerdo xy_campos xy_cobertura xy_cuartiles xy_delta xy_etiquetas xy_global xy_memoria xy_parejas xy_pares xy_perfiles xy_tau xy_validacion').split():
  f=res(k)
  assert not (set(f.columns)&{'id','individualID','Donor ID','projid','subject','participant','codigo'})
  d[k]=records(f)
 return d
if __name__=='__main__':print(len(js(main())))
