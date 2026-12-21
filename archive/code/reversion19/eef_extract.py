from gvb_matriz import *
CANDIDATES='EEF1A1 EEF1A2 EEF1A1P5 SLC7A5 SLC3A2 ICAM5 NFASC NRCAM NOP56 SQSTM1 SUGP2 MAPT TUBAL3 EMC1'.split()
PEPC=C/'eef_pep_raton.parquet'
def getpep():
 if PEPC.exists():return pd.read_parquet(PEPC)
 p=tabla();pieces=[]
 cols=KEY+['Modified.Sequence','Stripped.Sequence','Precursor.Id','Precursor.Charge','Precursor.Quantity','Precursor.Normalised','Q.Value','PG.Q.Value','Global.Q.Value','Global.PG.Q.Value','Proteotypic']
 for d in pd.read_csv(p,sep='\t',usecols=cols,dtype={'Genes':'str'},chunksize=100000):
  keep=d['Genes'].str.contains(r'(?:^|;)(?:'+'|'.join(CANDIDATES)+r')(?:$|;)',case=False,na=False)
  pieces.append(d.loc[keep])
 v=pd.concat(pieces,ignore_index=True);v.to_parquet(PEPC,index=False)
 return v
if __name__=='__main__':
 d=getpep();print(d.shape);print(d[d.Genes.str.contains('Eef1a')].groupby(['Genes'])['Stripped.Sequence'].nunique())
