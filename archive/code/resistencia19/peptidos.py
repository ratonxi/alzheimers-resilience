from estadistica import *
def process():
 reports=[];sub=[];checks=[]
 for code,col in [(4,'contrasts'),(5,'term')]:
  path=D/'literatura'/f'41598_2024_57104_MOESM{code}_ESM.csv'
  raw=pd.read_csv(path);raw['tipo']=raw[col].str.replace('class1','',regex=False);raw['gen']=raw.FullPeptideID.str.rsplit('_',n=2).str[0]
  raw['p']=raw['p.value'];assert raw.FullPeptide.nunique()==3696 and not raw.duplicated(['FullPeptide','tipo']).any()
  # Dos familias diferentes. Una controla los términos para cada péptido. Otra todos los péptidos para cada contraste.
  raw['q_dentro']=raw.groupby('FullPeptide').p.transform(bh)
  raw['q_contraste']=raw.groupby('tipo').p.transform(bh)
  raw['q_total']=bh(raw.p)
  raw['puesto']=raw.groupby('tipo').p.rank(method='min').astype(int)
  raw['id_analito']=raw.FullPeptide.map(lambda x:hashlib.sha256(x.encode('utf8')).hexdigest()[:16])
  cols=['gen','FullPeptideID','id_analito','tipo','estimate','std.error','p','padjBH','q_dentro','q_contraste','q_total','puesto']
  rr=raw[cols]
  for t,g in rr.groupby('tipo'):
   reports.append([t,len(g),g.gen.nunique(),int((g.padjBH<.05).sum()),int((g.q_contraste<.05).sum()),int((g.q_total<.05).sum()),int((abs(g.padjBH-g.q_dentro)<1e-10).sum()),int((abs(g.padjBH-g.q_contraste)<1e-10).sum())])
  if code==4:
   k=raw.pivot(index='FullPeptide',columns='tipo',values='estimate')
   for term,a,b in [('Resilient_Dementia','Resilient_Control','Dementia_Control'),('Frail_Dementia','Frail_Control','Dementia_Control'),('Frail_Resilient','Frail_Control','Resilient_Control')]:
    res=abs(k[term]-k[a]+k[b])
    checks.append([term,len(k),int((res<1.e-6).sum()),int((abs(k[term]-k.Frail_Dementia)<1e-12).sum()),res.max()])
  sub.append(rr)
 t=pd.concat(sub);assert t.id_analito.nunique()==3696
 a=pd.DataFrame(reports,columns=['contraste','peptidos','genes','n_padj_publ','n_q_contraste','n_q_todos','iguales_dentro','iguales_entre'])
 b=pd.DataFrame(checks,columns=['contraste','n','coherentes','igual_a_fragil_demencia','error_max'])
 save(t,'peptidos');save(a,'peptidos_resumen');save(b,'peptidos_control')
 print(a.to_string(index=False));print(b.to_string(index=False))
 z=t[t.tipo.isin(['Resilient_Dementia','cogn_global_lv','gpath'])].copy()
 print(z[z.gen=='SST'][['FullPeptideID','tipo','estimate','p','padjBH','q_contraste','q_total','puesto']].round(6).to_string(index=False))
 sel=z[z.tipo=='cogn_global_lv'].nsmallest(10,'p')
 print(sel[['FullPeptideID','estimate','p','q_contraste']].round(6).to_string(index=False))
if __name__=='__main__':process()
