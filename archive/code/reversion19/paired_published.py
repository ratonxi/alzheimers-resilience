from deep_lee import *
LITERATURE=['NRN1','VGF','NPTX2','BDNF','APP','MAPT','APOE','SNCA','WWC1','GAP43','GATM','TMEM97','CD47','NPTX1','SPARCL1','SARM1','NAMPT','NMNAT2']+sum(REFC.values(),[])
def match_n(r,p,upper):
 n=np.arange(4,upper+1)
 calc=2*stats.t.sf(abs(r)*np.sqrt((n-2)/(1.-r*r)),n-2)
 ok=(np.abs(np.log(calc/p))<1.e-6)
 return n[ok][0] if ok.sum()==1 else np.nan
def clei2():
 w=CalamineWorkbook.from_path(str(F/'41467_2022_28280_MOESM5_ESM.xlsx'))
 u=CalamineWorkbook.from_path(str(F/'41467_2022_28280_MOESM8_ESM.xlsx'))
 rows=[]
 for i,area,limit in [(0,'ROSMAP',384),(2,'MSBB',196)]:
  cor=pd.DataFrame(w.get_sheet_by_index(i).to_python()[2:],columns=['ens','proteina','r_mod','p_mod','q_mod','r_arn','p_arn','q_arn'])
  diff=pd.DataFrame(u.get_sheet_by_index(i).to_python()[2:],columns=['proteina','ens','t_prot','t_mod','t_arn'])
  assert cor.proteina.is_unique and diff.proteina.is_unique
  # The same gene may be mapped to several quantified products.
  t=cor.merge(diff,on=['proteina','ens'],how='left',validate='one_to_one')
  for col in t.columns[2:]:t[col]=pd.to_numeric(t[col],errors='coerce')
  t['gen']=t.proteina.str.split('|',regex=False).str[0]
  t['cohorte']=area;t['n_maximo']=limit
  t['dif_r']=t.r_mod-t.r_arn
  for s in ['r_arn','r_mod','t_arn','t_prot','t_mod','dif_r']:
   t['lugar_'+s]=t[s].rank(ascending=s.startswith('t_'),method='min')
   t['m_'+s]=t[s].count()
  v=t.gen.isin(LITERATURE)
  for s in ['arn','mod']:
   for j,r in t[v&np.isfinite(t['r_'+s])].iterrows():
    t.loc[j,'n_compatible_'+s]=match_n(r['r_'+s],r['p_'+s],limit)
  rows.append(t)
 return pd.concat(rows,ignore_index=True)
def traits():
 t=deep_book(6)
 assert np.array_equal(t[3][1:],['p','q','bicor','Z']*9)
 g=['MMSE','Braak','CERAD','SNCA','TARDBP','AB','MTBR','noMTBR','razonMTBR']
 df=pd.DataFrame(t[4:],columns=['proteina']+[j+'_'+n for n in g for j in ['p','q','r','Z']])
 df['gen']=df.proteina.str.split('|',regex=False).str[0]
 for col in df.columns[1:-1]:df[col]=pd.to_numeric(df[col],errors='coerce')
 for name in g:
  x=df['r_'+name]
  df['m_'+name]=x.count()
  df['orden_'+name]=x.rank(ascending=(name!='MMSE'),method='min')
 assert df.loc[df.proteina.eq('SNCA|P37840'),'r_SNCA'].item()>.8
 assert df.loc[df.proteina.eq('TARDBP|Q13148'),'r_TARDBP'].item()>.8
 short=[]
 for name in g:
  nr=df.loc[df.gen.eq('NRN1')].iloc[0]
  short.append(dict(analito=name,rotulo=t[2][1+4*g.index(name)],**{k:nr[k+'_'+name] for k in ['r','p','q','m','orden']}))
 return df,pd.DataFrame(short)
def main():
 t=clei2();v,u=traits()
 t.to_parquet(C/'paired_clei.parquet',index=False)
 v.to_parquet(C/'deep_traits.parquet',index=False)
 save(t[t.gen.isin(LITERATURE)],'paired_clei')
 save(v[v.gen.isin(LITERATURE)],'deep_traits')
 save(u,'deep_nr_traits')
 print(report(t[t.gen.eq('NRN1')],'cohorte n_maximo n_compatible_arn r_arn r_mod t_prot t_arn lugar_r_arn m_r_arn lugar_t_prot m_t_prot lugar_t_arn m_t_arn',4))
 print(report(u,'analito r p q m orden',6))
if __name__=='__main__':main()
