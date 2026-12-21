from base import *
from panorama import ROOT,public
from receptores import mat
from functools import lru_cache
from html.parser import HTMLParser
class Panels(HTMLParser):
 def __init__(self):
  super().__init__(convert_charrefs=True)
  self.tables=[];self.row=[];self.cell='';self.incell=False
 def handle_starttag(self,k,attrs):
  if k=='table':self.tables.append([])
  elif k=='tr':self.row=[]
  elif k in ['th','td']:self.incell=True;self.cell=''
 def handle_endtag(self,k):
  if k in ['td','th']:
   self.row.append(' '.join(self.cell.split()));self.incell=False
  if k=='tr' and self.row and self.tables:self.tables[-1].append(self.row)
 def handle_data(self,d):
  if self.incell:self.cell+=d
def book():
 p=Panels();p.feed((T/'panorama_supp.html').read_text(encoding='UTF8'))
 return [i for i in p.tables if len(i)>25 and len(i[1])>=5]

REGIONS={'SMTG':'SMTG','HIPP':'Hipp','IPL':'IPL','CAUD':'Caudate'}
DIAG={'HCF/Low ADNC':'HC','HCF/High ADNC':'RAD','Sporadic ADD':'ADD','Autosomal Dominant ADD':'ADAD'}
def tab0(region):
 fn=C/('uw_'+REGIONS[region]+'-protGrp.batchadj.csv')
 ref=(fn.with_name(fn.name+'.origen.tsv')).read_text(encoding='UTF8').splitlines()[1].split('\t')
 assert ref[2]==digest(fn)
 if not (T/'panorama_supp.html').exists():public('panorama_supp.html',ROOT+'Supplementary%20Data/project-start.view',root=T)
 tbl=book()[list(REGIONS.keys()).index(region)]
 m=pd.DataFrame(tbl[1:],columns=tbl[0]).drop(columns=['Mutation Status','APOE Alleles'])
 h=pd.read_csv(fn,index_col=0)
 assert m['Sample Label'].is_unique and set(m['Sample Label']).issubset(h.columns)
 v=h[m['Sample Label']].to_numpy(dtype=float)
 meta=[t.split(' @ ')[-1].split(', ') for t in h.index]
 genes=pd.DataFrame([dict(nombre=i[-1].split('|')[-1],uniprot=i[-1].split('|')[1] if i[-1].count('|')==2 else '',n=len(i),
                    series=' '.join(k.split('|')[-1] for k in i)) for i in meta])
 d=pd.DataFrame({'grupo':m.Condition.map(DIAG),'edad':m.Age.astype(float),'mujer':(m.Sex=='Female').astype(float),'lote':m.Batch,
     'pmi':pd.to_numeric(m['PMI (hrs)'],errors='coerce'),'origen':m['Study Name'],'bcat':m['Braak Stage'].astype(float),'cerad':m['CERAD Score'].astype(float)})
 assert d.grupo.notna().all()
 d['rad']=d.grupo.eq('RAD').astype(float)
 d['alta']=d.grupo.isin(['RAD','ADD'])
 d['cohorte']=(d.origen=='ACT').astype(float)
 d['total']=np.nanmedian(np.where(v>0,v,np.nan),axis=0)
 return d,pd.DataFrame(v.T).replace(0,np.nan),genes
def single(region):
 d,x,g=tab0(region)
 w=g.loc[g.n.eq(1)&g.uniprot.ne('')].copy()
 w=w.loc[~w.nombre.duplicated(keep=False)]
 q=x.loc[:,w.index].copy()
 q.columns=w.nombre
 return d,q,w
@lru_cache(maxsize=1)
def s2():
 raw=mat(3,13,'10182086')
 ix=np.array([i[0] for i in raw[4:]])
 assert len(ix)==7115 and len(set(ix))==len(ix)
 out=[]
 for j in range(1,len(raw[0]),12):
  reg=raw[0][j]
  for k in range(3):
   a=pd.DataFrame([i[j:j+12] for i in raw[4:]],index=ix)
   t=a.iloc[:,[k,3+k*3,4+k*3,5+k*3]].copy().apply(pd.to_numeric,errors='coerce')
   t.columns=['fc','p','q','t']
   out.append(t.assign(region=reg,contraste=raw[2][j+k],nombre=ix))
 return pd.concat(out,ignore_index=True)
def audit(region):
 d,x,g=single(region)
 spec=[]
 for grp,z in d.groupby('grupo'):
  spec.append(dict(region=region,grupo=grp,n=len(z),edad=z.edad.mean(),mujeres=z.mujer.sum(),categoría_alta=z.bcat.eq(3).sum(),
    cerad_3=z.cerad.eq(3).sum(),pmi_datos=z.pmi.notna().sum(),cohortes=z.origen.nunique(),act=z.cohorte.sum(),
    lotes=z.lote.nunique(),completas=x.loc[z.index].notna().all(axis=0).sum()))
 info=s2().query("region==@region and contraste=='RAD vs ADD'").set_index('nombre')
 k=x.columns.intersection(info.dropna().index)
 orig=info.loc[k]
 use=d.alta
 k=k[x.loc[use,k].notna().all().values]
 orig=orig.loc[k]
 a=x.loc[d.grupo=='RAD',k].values;b=x.loc[d.grupo=='ADD',k].values
 tests=[]
 for meth,u,w in [('nivel3B',a,b),('log2_nuevo',np.log2(a),np.log2(b)),('exp2',np.exp2(a),np.exp2(b))]:
  for fc,ev in [('dif',u.mean(0)-w.mean(0)),('logmedias',np.log2(u.mean(0)/w.mean(0)))]:
   for eq in [True,False]:
    r=stats.ttest_ind(u,w,axis=0,equal_var=eq)
    err=abs(orig.fc-ev)
    err2=abs(orig.t-r.statistic)
    vals=dict(region=region,escala=meth,formula=fc,varianzas='iguales' if eq else 'Welch',n=len(k),coinside_fc=(err<1.e-6).sum(),coincide_t=(err2<1.e-5).sum(),
      err_fc=err.median(),err_t=err2.median(),err_p=np.median(abs(orig.p-r.pvalue)),coincide_p=np.sum(abs(orig.p-r.pvalue)<1.e-5))
    tests.append(vals)
 return tests,spec
def main():
 rows=[];cohort=[]
 for reg in REGIONS:
  a,x=audit(reg);rows+=a;cohort+=x
 t=pd.DataFrame(rows).rename(columns={'coinside_fc':'coincide_fc'})
 save(t,'uw_coherencia');save(cohort,'uw_muestra')
 print(report(t.sort_values(['err_p','err_fc']).groupby('region').head(2),'region escala formula varianzas n coincide_fc coincide_p coincide_t err_fc err_t err_p',8))
 print(report(pd.DataFrame(cohort).query("grupo in ['RAD','ADD']"),'region grupo n edad mujeres categoría_alta cerad_3 pmi_datos cohortes act'))
if __name__=='__main__':main()
