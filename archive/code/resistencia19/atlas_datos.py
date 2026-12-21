from construir import *
def main():
 d={}
 def collect(var,file,q='',cols=None):
  x=res(file)
  if q:x=x.query(q)
  assert len(x)>0,(file,q)
  d[var]=records(x,cols)
 coeff='n r inf sup p_perm'
 collect('tau','diez_regiones',"familia=='SST' and contraste in ['tau','tau_calidad','casi']", 'tipo region contraste q_regiones '+coeff)
 collect('acceso','abierto_resultados',"tipo=='SST' and origen=='red' and clase=='Sst'",'modalidad contraste p_max '+coeff)
 collect('vgf','vgf_areas',"tipo=='vgf'",'region contraste q_contraste '+coeff)
 collect('propias','diez_pares',"control=='base' and ((y=='deteccion' and origen in ['main','31','HT','multi']) or y=='atac')",'origen x y n observaciones completos r_dentro b li ls p pmax')
 collect('dos','vgf_pares',"grupo=='todo' and gen=='vgf'",'control n obs completos r b li ls p pmax')
 collect('celdas','vgf_rarefaccion')
 if (R/'par_independiente.tsv').exists():collect('externa','par_independiente',"tipo=='Sst' and geneA=='VGF' and geneB=='SST'")
 else:d['externa']=[]
 collect('fam','vgf_familias',cols='tipo control n r inf sup p_max orden')
 collect('rob','vgf_robusto',"control=='grupo'",'grupo n r p_lote')
 collect('grupos','vgf_grupos',"variable in ['VGF','SST14','VGF32','VGF_80'] and contraste in ['patologia','sin_patologia','interaccion','AD-Resilient_AD_DEM','AD-Resilient_AD_MCI','AD-Resilient_HC','HC_AD_DEM']")
 collect('validacion','vgf_validacion',"excluir=='lote' and penalizacion==1 and grupo=='patologia'")
 collect('local','nl_bloques',"gen=='SST' and metodo in ['tercios','tercios_ajuste','tercios_entorno','100_300um_600_perfil','100_300um_600_pos'] and escala in ['presencia','GAD']")
 collect('posicion','nl_local',"filtro=='sin_AD012' and medida in ['SST_pos','SST_por_gad'] and metodo=='tercios'")
 collect('electro','patch_electrica',"grupo=='revisada' and ajuste in ['cruda','subtipo','persona','rangos','extenso']")
 collect('evgf','electrica_vgf',"gen=='VGF'")
 collect('rend','patch_prediccion',"grupo=='revisada' and modelo in ['base_canales','base_ambos']")
 collect('pred','electrica_pred')
 collect('azar','patch_azar25')
 collect('orden','secrecion_orden')
 collect('sc','secrecion_controles',"gen=='VGF'")
 collect('sg','secrecion_grupos',"variable in ['VGF','SST14'] and ajuste in ['base','base_mutuo','sinapsis_mutuo']")
 collect('fragmentos','secrecion_cruce')
 collect('gwas','vgf_genetica',"gen in ['SST','VGF']")
 collect('cli','clinica_ajustes',"respuesta in ['cogn_global_lv','cts_mmse30_lv'] and ajuste in ['original','completos','otras','sinapsis','graninas','ambas','todo','global','rangos','sin_patologia','tmt']")
 collect('pares','clinica_parejas',"variable in ['promedio','amyloid','nft']")
 collect('nuevas','parejas_nuevas',"variable in ['promedio','amyloid','nft']")
 collect('pesos','solapamiento')
 collect('predic','control_pred',"division in ['lote','estudio']")
 collect('boot','chicago_reajuste')
 collect('trans','traslado',"poblacion=='neuronas' and forma=='cond' and ajuste=='original' and senal=='promedio' and region!='MTGsolo'")
 z=pd.read_parquet(DATA/'firma_completa.parquet')
 res0=res('firma_resumen')
 d['barrido']=[]
 for i,rec in res0.iterrows():
  b=z[(z.regiones==rec.regiones)&(z.ajuste==rec.ajuste)&(z.formula==rec.formula)].copy()
  assert len(b)==rec.genes and (b.simbolo=='SST').sum()==1
  b=b.loc[b.simbolo!='SST'].sort_values('p',kind='stable')
  b['lugar']=b.p.rank(ascending=True,method='min').astype(int)
  b1=b.iloc[:8]
  if not (b1.simbolo=='VGF').any():b1=pd.concat([b1,b[b.simbolo=='VGF']])
  d['barrido'].append({'areas':rec.regiones,'n':int(rec.n),'formula':rec.formula,'ajuste':rec.ajuste,'otros':len(b),'pasan':int(rec.pasan),'lista':records(b1,'simbolo lugar min_r max_r q MTG_DFC DFC_MTG MTG_MEC DFC_MEC MEC_MTG MEC_DFC')})
 return d
if __name__=='__main__':print({k:len(v) for k,v in main().items()})
