from base import *
t,y,i,F,f=principal()
assert len(t)==49 and np.isfinite(f['r']).all()
s=g.copy()
s['donantes_10_umi']=(y>=10).sum(axis=0)
s['donantes_05_cpm']=(cpm(y)>=.5).sum(axis=0)
s['incluido']=gene_filter(y)
save(s,'universo.tsv.gz')
a=g.iloc[i].copy()
a['n']=len(t);a['r']=f['r'];a['p']=f['p'];a['q']=bh(f['p'])
Z=perm(f)
em,adj,mx,n05=perm_test(f,Z)
a['p_perm']=em;a['p_maxT']=adj
a['donantes_10_umi']=s.loc[i,'donantes_10_umi']
a['mediana_cpm']=np.median(F,axis=0)
a=a.sort_values(['p','Ensembl']).reset_index(drop=True)
a['puesto']=np.arange(len(a))+1
save(a,'principal.tsv')
save(a.head(50),'top50.tsv')
save(a[a.gen.isin(six)],'seis.tsv')
su=globalstats(f,mx,n05,'L2/3 IT MTG')
save(pd.DataFrame([su]),'balance.tsv')
save(pd.DataFrame(dict(maximo=mx,nominales=n05)),'perm_principal.tsv.gz')
save(t[['id','nuc','UMI','bibliotecas','fallo','casi']+co[:9]],'incluidos.tsv')
print(su)
for table in (a.head(10),a[a.gen.isin(six)]):
 print(table[['puesto','gen','r','p','q','p_perm','p_maxT']].round(6).to_string(index=False))
