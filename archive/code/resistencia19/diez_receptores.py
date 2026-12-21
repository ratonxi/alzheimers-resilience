from respuesta import *
def process():
 keys=['SSTR1','SSTR2','SST','MEF2C','RBFOX1','KIF26B']
 cols=np.array([np.flatnonzero(GD.simbolo==x)[0] for x in keys])
 rows=[]
 for reg in ['MEC','LEC','DFC','MTG','HIP']:
  for typ in INH+EXC:
   if not ((inter.Subclass==typ)&(inter['Brain Region']==reg)).any():continue
   dn,X,n=load(typ,reg)
   v=pd.DataFrame(X[:,cols],index=dn,columns=keys)
   v['total']=X.sum(axis=1);v['clase']=typ;v['grupo']='inh' if typ in INH else 'exc';v['region']=reg;v['n']=n
   rows.append(v.reset_index())
 z=pd.concat(rows)
 z=z[z.id.isin(S)]
 big=z.groupby(['id','region','grupo'])[['total','n']+keys].sum().reset_index()
 big['clase']='todas_'+big.grupo
 z=pd.concat([z,big],ignore_index=True)
 rows=[]
 for (reg,typ),a in z.groupby(['region','clase']):
  t=a[a.n>=20].set_index('id')
  for k in keys:
   if len(t)<12:continue
   count=t[k];x=np.log2((count+.5)/t.total*1.e6)
   # Solo se evalúa la correlación cuando se observan al menos cinco lecturas en la mitad de las personas.
   ready=(count>=5).mean()>=.5
   est=pr(x,P.loc[x.index,'casi'],P.loc[x.index,BASE],True) if ready else [np.nan]*6
   rows.append([reg,typ,k,len(x),int((count>0).sum()),int((count>=5).sum()),count.median(),*est[1:5]])
 v=pd.DataFrame(rows,columns=['region','clase','gen','n','detectados','cinco','mediana','r','p','inf','sup'])
 v['q_total']=bh(v.p)
 att=v.clase.str.startswith('todas')&v.region.isin(['LEC','MEC'])&v.gen.str.startswith('SSTR')
 v.loc[att,'q_ec']=bh(v.loc[att,'p'])
 save(v,'diez_receptores')
 print(v[att].round(5).to_string(index=False))
if __name__=='__main__':process()
