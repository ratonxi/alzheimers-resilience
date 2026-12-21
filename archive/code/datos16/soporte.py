"""Control del número de observaciones comparables. No realiza ningún contraste molecular."""
from integrar_sea import *
read=lambda name:pd.read_csv(name,sep='\t')
summary=[];details=[]
def compara(etiqueta,df,marca1,marca2,grupo_a,grupo_b,claves,criterio):
 assert (marca1&marca2).sum()==0
 x=df.loc[marca1|marca2,claves].copy()
 x['grupo']=np.where(marca1.loc[x.index],'A','B')
 z=x.dropna().groupby(claves+['grupo']).size().unstack('grupo',fill_value=0).reindex(columns=['A','B'],fill_value=0)
 z['pares']=z.min(axis=1)
 shared=z.pares>0
 suma=lambda m:int(m.sum())
 summary.append([etiqueta,criterio,' × '.join(claves),grupo_a,grupo_b,suma(marca1),suma(marca2),len(x)-len(x.dropna()),suma(shared),suma(z.loc[shared,'A']),suma(z.loc[shared,'B']),suma(z.pares)])
 for idx,row in z.iterrows():details.append([etiqueta,' × '.join(claves),' × '.join(map(str,idx if isinstance(idx,tuple) else (idx,))),row.A,row.B,row.pares])
for p in sorted(Path('ndan/tablas').glob('S[12][0-9]_*.tsv')):
 if p.name.startswith('S13'):continue
 df=read(p)
 assert df['Sample ID'].is_unique
 compara(p.stem,df,df.Group=='AsymAD',df.Group=='ADD','AsymAD','ADD',['Braak','CERAD'],'Códigos publicados, controles fuera')
 if p.name.startswith(('S21','S22')):
  t=df[(df.Braak>=4)&(df.CERAD>=2)]
  compara(p.stem+'_estricto',t,t.Group=='AsymAD',t.Group=='ADD','AsymAD','ADD',['Braak','CERAD'],'Braak ≥4, CERAD ≥2')
s=read(out/'personas.tsv')
for name,a in [('SEA-AD',s),('ACT_ADNC',s[s.casi.notna()&(s.adnc>=2)])]:
 for k in [['braak','cerad'],['braak','cerad','late','lewy']]:
  compara(name,a,a.demencia==0,a.demencia==1,'Sin demencia','Demencia',k,'Todas las personas' if name=='SEA-AD' else 'ACT con pendiente e intermedia/alta')
a=read('replica/tablas/Allen_ACT_donantes.tsv')
for name,b in [('Allen',a),('Allen_estricto',a[(a.braak>=4)&(a.cerad>=2)])]:
 compara(name,b,b.act_demented=='No Dementia',b.act_demented=='Dementia','Sin demencia','Demencia',['braak','cerad'],'Todas las personas' if name=='Allen' else 'Braak ≥4, CERAD ≥2')
a=read(out/'VIB_donantes.tsv')
for name,g1,g2 in [('VIB_oct','AD-non-demented','AD-demented'),('VIB_cen','CEN_resiliente_titulo','CEN_AD_titulo')]:
 compara(name,a,a.etiqueta_auxiliar==g1,a.etiqueta_auxiliar==g2,g1,g2,['Braak Stage','Thal Abeta'],'Sin controles, CEN según título')
m=read(out/'mount_personas.tsv')
m=m[m.elegible_anterior]
compara('GSE84422',m,m['clinical dementia rating']==0,m['clinical dementia rating']>=1,'CDR 0','CDR ≥1',['braak neurofibrillary tangle score'],'Braak ≥3, placas >0, CDR 0,5 fuera. Solo mismo Braak')
tab=pd.DataFrame(summary,columns=['fuente','filtro','codigos_identicos','grupo_A','grupo_B','n_A','n_B','sin_codigo','estratos_compartidos','A_con_contraparte','B_con_contraparte','maximo_pares_1a1'])
write(tab,'solapamiento.tsv')
write(pd.DataFrame(details,columns=['fuente','campos','valores','A','B','maximo_pares_1a1']),'estratos.tsv')
print(tab[['fuente','n_A','n_B','A_con_contraparte','B_con_contraparte','maximo_pares_1a1']].to_string(index=False))
# Sensibilidad descriptiva añadida tras la revisión de las tablas, sin contrastar asociaciones.
summary.clear();details.clear()
for p in sorted(Path('ndan/tablas').glob('S[12][0-9]_*.tsv')):
 if p.name.startswith('S13'):continue
 df=read(p)
 age=pd.to_numeric(df.Age.replace({'90+':'90','>=90':'90'}))
 assert age.notna().all()
 df['edad_5']=((age.clip(upper=90)//5)*5).astype(int).map(lambda k:str(k)+'–'+str(k+4) if k<90 else '90+')
 for fields in [['Braak','CERAD'],['Braak','CERAD','Gender'],['Braak','CERAD','Gender','edad_5']]:
  compara(p.stem,df,df.Group=='AsymAD',df.Group=='ADD','AsymAD','ADD',fields,'Todas las edades, grupos publicados. Edad por quinquenios y 90+')
aj=pd.DataFrame(summary,columns=tab.columns)
write(aj,'soporte_edad_sexo.tsv')
print(aj.pivot(index='fuente',columns='codigos_identicos',values='maximo_pares_1a1').to_string())
