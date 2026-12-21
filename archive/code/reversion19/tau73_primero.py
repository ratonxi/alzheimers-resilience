"""Verify trial classifications with two independent .xls readers. No source raw traces available here."""
from tau73_curvas import *
from collections import Counter,defaultdict
import re
sets=['5B','5E','S7A','S6','S7C']
prefix=['NumberOfSingleSpikeEvents','NumberOfBurstEvents','FirstEventType']
amps=[-50,100,200,300,400]
def xl(tag,z):
 import xlrd
 fn=next(F.glob('tau73_15044305_Figure'+tag+'*.xls'))
 f=xlrd.open_workbook(str(fn),on_demand=True)
 assert f.sheet_names()==prefix
 for j,key in enumerate(prefix):
  m=f.sheet_by_name(key)
  assert m.nrows==len(z[key])+1 and m.ncols==36
  assert m.row_values(0)==list(z[key].columns)
  for k in range(1,m.nrows):assert m.row_values(k)==z[key].iloc[k-1,:].to_list()
 f.release_resources()
def load_5(fig,check=False):
 z=get(fig,None)
 assert list(z)==prefix
 s,b,t=z.values()
 assert s.Condition.equals(b.Condition)and t.Condition.equals(b.Condition)
 tags=s.Condition.to_numpy()
 for name,y in z.items():
  assert y.columns[-1]=='Condition'
  assert all(f'Series_{j+1}_{u}pA' in y.columns[j*5+i] for i,u in enumerate(amps)for j in range(7))
 u=np.stack([q.iloc[:,:35].to_numpy(dtype=float)for q in (s,b,t)],axis=1)
 assert np.isfinite(u).all()and np.all(u==np.rint(u))and np.min(u)>=0
 u=u.astype(int).reshape(len(s),3,7,5)
 keys=[hashlib.sha256(x.astype('<i4').tobytes()).hexdigest()for x in u]
 if check:xl(fig,z)
 return tags,u,keys
def read_all(check=False):
 seen=defaultdict(list);rows=[];comp=[];total=[]
 for code in sets:
  tags,u,k=load_5(code,check)
  assert len(k)==len(set(k))
  repeated=0
  for i,key in enumerate(k):
   prior=len(seen[key])>0
   seen[key].append((code,tags[i]))
   if prior:repeated+=1
   for j,axis in enumerate(amps):
    for h in range(7):
     s,b,e=u[i,:,h,j]
     rows.append(dict(figura=code,grupo=tags[i],posicion=i,ya_incluida=prior,entrada=axis,serie=h+1,s=s,b=b,e=e))
  total.append(dict(figura=code,celdas=len(k),coinciden_previas=repeated,nuevas=len(k)-repeated,tablas=3,enteros=len(k)*3*35))
 counter=Counter(tuple(y)for y in seen.values()if len(y)>1)
 for names,v in counter.items():
  assert len(set(m for c,m in names))==1
  comp.append(dict(paneles=' '.join(c for c,m in names),grupo=names[0][1],coincidencias=v))
 t=pd.DataFrame(rows)
 assert set(t.e)=={0,1,2}
 t['tipo']=np.where(t.b>0,2,np.where(t.s>0,1,0))
 t['discordante']=t.tipo!=t.e
 t['uno_posible']=(t.s==0)&(t.b==0)&(t.e==1)
 t['rafaga_posible']=(t.s==0)&(t.b==0)&(t.e==2)
 assert not(t.discordante&~t.uno_posible&~t.rafaga_posible).any()
 return t,total,comp
def run():
 a,rowsets,over=read_all(True)
 out(rowsets,'celdas5');out(over,'coincidencias5')
 t=a[~a.ya_incluida].copy()
 assert len(t)==137*35 and len(a)==159*35
 t['solo_uno']=(t.s==1)&(t.b==0)
 # Independence of row alignment: a lower bound from marginal counts, using only total positive vs label.
 t['primer_positivo']=t.e>0;t['conteo_positivo']=t.tipo>0
 s=t.groupby(['figura','grupo','entrada','serie']).agg(registros=('s','size'),solo_uno=('solo_uno','sum'),disp_sueltos=('s','sum'),estallidos=('b','sum'),primer_positivo=('primer_positivo','sum'),conteo_positivo=('conteo_positivo','sum'),
   discordantes=('discordante','sum'),unica=('uno_posible','sum'),rafaga=('rafaga_posible','sum')).reset_index()
 s['minimo_margenes']=(s.primer_positivo-s.conteo_positivo).abs()
 assert s.minimo_margenes.eq(s.discordantes).all()
 out(s,'discordancias5')
 tab=t.groupby(['figura','grupo','entrada','tipo','e','s','b']).size().rename('veces').reset_index()
 out(tab,'conteos5')
 print(rowsets,over)
 print(s.groupby('entrada').sum(numeric_only=True)[['registros','solo_uno','unica','rafaga','discordantes','minimo_margenes']].to_string())
 print(tab[(tab.grupo.isin(['Control','HMW Tau 10nM','LMW Tau 10nM','HMW HT7 10nM','LMW HT7 10nM']))&tab.entrada.eq(400)].groupby(['grupo','e']).veces.sum())
 print('Observaciones fuera de la tabla de conteos',s.discordantes.sum(),s.discordantes.sum()/len(t))
 assert ((t.s==1)&(t.b==0)).sum()==0
 # Verify 2F with xlrd and scalar Python arithmetic too.
 import xlrd,math
 g=xlrd.open_workbook(str(next(F.glob('tau73_15044305_Figure2F_*.xls')))).sheet_by_index(0)
 dat=[g.row_values(j)for j in range(1,g.nrows)]
 v=[]
 for tag in ['WT','APP_PS1_rTg4510']:
  group=[r for r in dat if r[0]==tag]
  v.append([sum(math.exp(r[j])for r in group)/len(group)for j in [1,2]])
 a0=(v[0][1]-v[1][1])/(sum(v[0])-sum(v[1]))
 f=pd.read_csv(R/'tau73_aportaciones.tsv',sep='\t').set_index('medida')
 assert abs(a0-f.at['parte_rafagas','valor'])<1.e-12
 print('Aportación aritmética de las ráfagas a la brecha de 2F',a0)
if __name__=='__main__':run()
