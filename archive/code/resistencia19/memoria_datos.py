from construir import *
def main():
 d={}
 for k in ('rosmap_cobertura rosmap_modelos rosmap_concordancia rosmap_conjuncion rosmap_puente rosmap_pares rosmap_recorte rosmap_recorte_r rosmap_interna_dos regional_sst regional_tipos regional_trio regional_pareado regional_excluir4 regional_muestra subsst_repartos subsst_asignacion subsst_cobertura subsst_asociacion subsst_excluir subsst_trios subsst_complemento capas_referencia capas_memoria capas_pareado capas_diez capas_simulacion lamp5_diferencia lamp5_seleccion lamp5_lotes lamp5_multi lamp5_ajustes').split():
  f=res(k)
  assert not (set(f.columns)&{'id','individualID','Donor ID','projid','subject','participant','codigo'})
  d[k]=records(f)
 return d
if __name__=='__main__':print(len(js(main())))
