"""Transcripción de identificadores del cuadro original, contrastada con las dos tablas de GEO."""
from pathlib import Path
import pandas as pd,numpy as np
from scipy import stats
from r6_pv import write,D,R
IDS='37428 50711 68220 22893 21680 26193 28971 30111 39252 62960 54204 3545 21250 24190 29135 29816 214 26822 26628 23034 74001 16458 43091 37771 20061 78249 42485 730 24427 20268 29177 44258 68859 50505 37646 97348 26023 20599 106993 19303 35649 50075 34889 49252 56673 60924 16624 37679 42369 5611 40811'
LFC=[.69,.78,1.,.62,1.04,.74,1.35,1.26,.70,.87,1.61,2.13,2.07,1.28,.86,1.44,1.89,2.20,2.02,.67,.82,1.33,-3.76,.72,.93,2.95,1.68,2.,.72,1.23,.77,1.70,.74,-.70,-.65,-1.18,1.06,-.72,-1.46,-1.74,-.94,-1.51,-.72,-.93,-.74,-.71,-1.24,-.88,1.11,.86,.78]
def read(n):
 return pd.read_csv(D/'fuentes'/('GSE223038_Selten_gene_'+n+'.tsv.gz'),sep='\t',index_col='gene_id')
def murine():
 c=read('counts');t=read('normalised_TpM');g=read('id_names').gene_name
 assert c.index.equals(t.index) and c.columns.equals(t.columns) and g.index.is_unique
 i=['ENSMUSG%011d'%int(y)for y in IDS.split()]
 assert len(i)==len(set(i))==len(LFC)==51 and all(k.startswith('CN_')for k in c.columns[:4]) and all(k.startswith('VEH_')for k in c.columns[4:])
 s=t.loc[i]
 table=pd.DataFrame(dict(ens=i,gen=g.loc[i].to_numpy(),sentido=np.sign(LFC).astype(int),tpm_cno=s.iloc[:,:4].mean(axis=1).to_numpy(),tpm_veh=s.iloc[:,4:].mean(axis=1).to_numpy()))
 # La dirección principal procede de la columna de cambio en la tabla de los autores.
 table['humano']=table.gen.str.upper().replace({'FAM150B':'ALKAL2'})
 table.loc[table.gen.isin(['Hmga1-rs1','CH25-194I22.2','Ctla2a','Kdm5d','Rmst']),'humano']=''
 table['coincide']=(table.tpm_cno-table.tpm_veh)*table.sentido>0
 ref=c[(c>0).all(axis=1)]
 norm=np.exp(np.log(ref).sub(np.log(ref).mean(axis=1),axis=0).median())
 cn=c.div(norm,axis=1)
 genes=cn[(c.sum(axis=1)>=40)&(c.gt(0).sum(axis=1)>=4)]
 v=np.log2(genes+.5).to_numpy()
 f=v[:,:4].mean(1)-v[:,4:].mean(1)
 dg=pd.DataFrame(dict(gen=g.loc[genes.index],log2=f,p=stats.ttest_ind(v[:,:4],v[:,4:],equal_var=False,axis=1).pvalue))
 dg['q']=stats.false_discovery_control(dg.p)
 dg['humano']=dg.gen.str.upper()
 dg.loc[dg.humano.duplicated(keep=False),'humano']=''
 table=table.join(dg[['log2','p','q']],on='ens')
 write(table,'r6_pv_tabla')
 write(dg.reset_index().rename(columns={'gene_id':'ens'}),'r6_pv_perfil')
 print('Marcadores de origen',len(table),int(table.coincide.sum()),'aumentan',sum(table.sentido>0),'RNA con cobertura',len(dg),int((dg.q<.05).sum()),flush=True)
 if not table.coincide.all():print(table[~table.coincide].to_string(index=False))
 return table,dg
if __name__=='__main__':murine()
