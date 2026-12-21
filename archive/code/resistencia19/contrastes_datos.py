from construir import *
def main():
 t={}
 for k in ('mri_principal mri_eleccion mri_regiones mri_bloques mri_ajustes mri_tau mri_histologia mri_cobertura conjunto_grupos conjunto_opciones conjunto_repartos mathys_clinica mathys_seis mathys_cobertura mathys_exacta mathys_edad mathys_cruce tejido_externo tejido_externo_control').split():
  f=res(k)
  assert not (set(f.columns)&{'id','individualID','Donor ID','projid','subject','participant','codigo'})
  if k=='conjunto_repartos':f=f[f.referencia.eq('volumen')].drop(columns=['referencia','rmse0','rmse'])
  t[k]=records(f)
 return t
if __name__=='__main__':print(len(js(main())))
