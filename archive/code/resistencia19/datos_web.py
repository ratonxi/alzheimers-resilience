from construir import *
def main():
 d={'neuronas':INH+EXC,'panel':PANEL}
 a=pd.concat([res('anatomia').assign(variante='tau'),res('anatomia_sens')])
 a=a[a.tipo.isin(INH+EXC)]
 d['anatomia']=records(a,'tipo metodo variante n r inf sup p_perm p_max q')
 d['partes']=records(pd.concat([res('partes_ARN'),res('partes_ATAC')]),'tipo grupo ajuste medida parte n cambio li ls min_sin max_sin')
 d['cruce']=records(res('cruce'))
 d['ocultos']=records(res('ocultos_tipos').query("grupo in ['sin_etiqueta','ATAC_excluido','ambas']"),'grupo regla tipo n pred dn ref llamadas aciertos vpp sens')
 d['ceros']=records(res('cero_marcador'))
 d['reserva']=records(res('segunda_lectura').query("grupo in ['ninguna','sin_ATAC']"))
 d['filtros']=records(res('filtro_estratos'))
 d['mezcla']=records(res('mezcla').query("ancla=='modelo'"))
 d['traslado']=records(res('replicacion').query("primaria==True and seleccion=='umbral'"))
 d['externa']=records(res('L4_resultados').query("metodo in ['modelo','atlas','estricto','drop','v3'] and control in ['principal','calidad'] and tipo in ['fraccion','log_counts','deteccion4000','log_spliced','log_unspliced','fraccion_procesada']"),'region metodo control tipo n r inf sup p_perm q_familia')
 d['geototal']=records(res('replica_totales'))
 d['cog']=records(res('fragilidad'),'variante dominio senal n r li ls p_perm p_hc3 q')
 d['tiempo']=records(res('tiempo').query("x in ['fraccion','deteccion','A']"),'grupo x y n r li ls q p_perm')
 d['pred']=records(res('prediccion'))
 d['programas']=records(res('compensacion').query("fijado==True and variante in ['principal','por_gen','calidad','composicion','lesiones','tau_local','sin_graves','ATAC','DFC','GABA']"),'variante tipo programa n cobertura r_escasez r_cognicion p_union q')
 d['sim']=records(res('sim_ia'))
 d['confusion']=records(res('sim_ia_confusion'))
 d['circuito']=records(res('circuito'),'deficit modelo estable factible igual_ganancia igual_y_matriz5 factor_p50 ganancia_p50 dif_total_p50 dif_10hz_p50')
 d['protegidas']=records(res('reservas_ajuste').query("grupo=='ninguna' and marca=='SST'"))
 # Datos de distribución agregados. No se incrustan filas de los donantes ni datos privados.
 a=res('partes_valores_ARN')
 bars=[]
 for typ,z in a[a.grupo=='RNA_pred'].groupby('tipo'):
  f=z.set_index('id').join(P[['tau_MTG']])
  j=pd.qcut(f.tau_MTG.rank(method='first'),4,labels=False)
  for col in ['f','detection','raw','relative']:
   for i,x in f.groupby(j):
    u=x[col].to_numpy()*(1 if col=='relative' else 100)
    bars.append([typ,col,int(i),len(x),*np.round(np.quantile(u,[.25,.5,.75]),6).tolist()])
 d['quart']=bars
 d['regiones']=records(res('zona_regiones')) if (R/'zona_regiones.tsv').exists() else []
 d['regpares']=records(res('zona_pares')) if (R/'zona_pares.tsv').exists() else []
 d['fijos']=records(res('zona_efectos_fijos')) if (R/'zona_efectos_fijos.tsv').exists() else []
 for name in ['cotas','cotas_curva','filtro_ciego','filtro_efecto','filtro_brecha']:d[name]=records(res(name))
 for name in ['memoria_seleccion','memoria_estabilidad','precision_recuento','precision_pares','precision_pares_dif']:d[name]=records(res(name))
 return d
if __name__=='__main__':
 t=main()
 print({k:len(v) for k,v in t.items()})
 print(len(js(t)))
