from integrar_sea import *
s=pd.read_csv(out/'personas.tsv',sep='\t')
genes=sorted(pd.read_csv(out/'panel.tsv',sep='\t').preferido.unique())
q=[]
for name in ['panel','sensibilidad']:
 m=pd.read_csv(out/('expresion_'+name+'.tsv.gz'),sep='\t').merge(s[['id','adnc','casi']],on='id',validate='m:1')
 a=m[m.casi.notna()&(m.adnc>=2)]
 u=a.loc[(a['Brain Region']=='MTG')&(a.Subclass=='L2/3 IT')]
 h=a.loc[(a['Brain Region']=='HIP')&(a.Subclass=='Sub-CA1')]
 print(name,len(u),len(h),'mismos donantes',len(set(u.id)&set(h.id)))
 for t in (u,h):
  assert t.id.is_unique
  for k in genes:
   v=t[k]
   q.append([name,t['Brain Region'].iloc[0],t.Subclass.iloc[0],k,len(t),v.ge(1).sum(),v.ge(10).sum(),v.ge(50).sum(),v.median(),v.quantile(.1),v.max(),t.nucleos.median()])
df=pd.DataFrame(q,columns=['version','region','subclase','gen','personas','al_menos_1_UMI','al_menos_10_UMI','al_menos_50_UMI','mediana_UMI','percentil_10','maximo','mediana_nucleos'])
write(df,'profundidad_panel.tsv')
print(df[(df.version=='panel')&df.gen.isin(['NRN1','SYP','NMNAT2','SARM1','NAMPT','WWC1'])].iloc[:,1:10].to_string(index=False))
