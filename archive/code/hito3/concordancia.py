from analisis import *
def prepare():
 prefix=['HA_SNp_BA20_Better_vs_Worse','BA20_SNp_HA_vs_ML','BA20_SNp_HA_vs_AD','BA20_SNp_AD_vs_ML']
 suffix=['.l2fc','.padj','_ratio','_p.adj']
 ids=['gene','gene_name','protein_id']
 var=[p+s for p in prefix for s in suffix]
 t=pd.read_csv(P/'fuentes'/'File_King_et_al_All_omic_data.csv',usecols=ids+var,encoding='latin1',low_memory=False)
 t[var]=t[var].apply(pd.to_numeric,errors='coerce')
 z=t.loc[t.protein_id.notna() & t[[p+'_p.adj' for p in prefix]].notna().any(axis=1)].copy()
 z.to_csv(data/'contrastes.csv',index=False)
 print('filas y q en ARN',t[prefix[0]+'.padj'].count(),t.loc[t[prefix[0]+'.padj']<.05,'gene'].nunique())
def concordance():
 t=read('contrastes')
 prefix=['HA_SNp_BA20_Better_vs_Worse','BA20_SNp_HA_vs_ML','BA20_SNp_HA_vs_AD','BA20_SNp_AD_vs_ML']
 # Filas con identificadores Ensembl y proteína uno a uno. Misma selección para cuatro contrastes.
 u=t.dropna(subset=['gene','protein_id']).copy()
 ok=~u.duplicated('gene',keep=False)&~u.duplicated('protein_id',keep=False)
 z=u.loc[ok].dropna(subset=[p+s for p in prefix for s in ['.l2fc','_ratio']])
 assert z.gene.is_unique and z.protein_id.is_unique
 outrows=[];fits=[]
 for j,p in enumerate(prefix):
  x=z[p+'.l2fc'];y=z[p+'_ratio'];elig=t[t[p+'_p.adj'].notna()]
  sig=z[p+'.padj']<.05
  rows=dict(contraste=p,n=len(z),prot_total=elig.protein_id.nunique(),prot_q05=elig.loc[elig[p+'_p.adj']<.05,'protein_id'].nunique(),
    rho=x.corr(y,method='spearman'),rho_abs=x.abs().corr(y.abs(),method='spearman'),r=x.corr(y),
    signos=(np.sign(x)==np.sign(y)).mean(),arn_sig=sig.sum(),ambas_sig=(sig&(z[p+'_p.adj']<.05)).sum(),
    mediana_efecto_y_si=y[sig].abs().median(),mediana_efecto_y_no=y[~sig].abs().median())
  outrows.append(rows)
  fits.append(pd.DataFrame(dict(contraste=j,gen=z.gene_name,proteina=z.protein_id,x=x,y=y,arn_q=z[p+'.padj'],prot_q=z[p+'_p.adj'])))
 print(pd.DataFrame(outrows).round(3).to_string(index=False))
 write(outrows,'concordancia');write(pd.concat(fits),'concordancia_puntos')
if __name__=='__main__':concordance()
