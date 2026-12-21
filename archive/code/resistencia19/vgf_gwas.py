from estadistica import *
gdir=D.parent/'neuronas17/genetica'
def run():
 keys=['VGF','SST','NPTX2','GRIA4','FGF1','INSYN2B','SSTR1','SSTR2','RBFOX1','KIF26B','MEF2C','NRN1','CHGA','CHGB','SCG2','SCG3']
 anchors=read(gdir/'COGRES.tsv')
 a=anchors[anchors.gen.isin(keys)].copy()
 assert a.gen.is_unique
 result=[]
 for tr in ['COGRES','COGRES_NC','GLOBALRES','GLOBALRES_NC']:
  p=B/'genetica'/f'Meta_autopsy_pet.{tr}_b37_p-valueonly.txt'
  v=pd.read_csv(p,sep=' ',usecols=['CHR','BP','P'],dtype={'CHR':np.int16,'BP':np.int32,'P':np.float64})
  assert len(v)==4840740 and v.P.notna().all()
  current=read(gdir/(tr+'.tsv')).set_index('ENSG')
  for g in a.itertuples():
   near=v[v.CHR==int(g.chr)]
   for margin in [0,50000,250000]:
    part=near[near.BP.between(g.inicio-margin,g.fin+margin)];u=part.P.min()
    if margin==0:
     assert current.loc[g.ENSG,'n_variantes']==len(part)
     if len(part):assert np.isclose(current.loc[g.ENSG,'p_min'],u)
    result.append([tr,g.gen,g.ENSG,margin,int(g.chr),len(part),u,min(1,u*len(part)) if len(part) else np.nan,min(1,u*len(v)) if len(part) else np.nan])
  print(tr,len(v),flush=True)
 f=pd.DataFrame(result,columns=['rasgo','gen','ens','margen','chr','variantes','min_p','p_intervalo','p_genoma']);f['q']=bh(f.p_intervalo)
 save(f,'vgf_genetica')
 print(f[(f.gen.isin(['SST','VGF']))&f.rasgo.eq('COGRES')].to_string(index=False),flush=True)
if __name__=='__main__':run()
