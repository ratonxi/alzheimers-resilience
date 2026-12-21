from validar import *
def preparar():
 p=P/'fuentes'/'Episodica_120.xlsx'
 entries=[]
 ids=json.loads((P/'cohorte.json').read_text())+json.loads((P/'validacion.json').read_text())
 for v in [2,3]:
  a=pd.read_excel(p,sheet_name=v-1,na_values=['xx','XX','NA','na','N/A']).set_index('S#')
  for sub in ids:
   t=a.loc[int(sub[4:])]
   if pd.notna(t.LmStoryDelay18) and pd.isna(t.LmStoryADelay18+t.LmStoryBDelay18):
    entries.append(dict(id=sub,visita=v))
 pd.DataFrame(entries).to_csv(data/'historias_parciales.csv',index=False)
def analiza():
 omit=read('historias_parciales').id
 a=sample();d=a[(a.grupo==1)&~a.id.isin(omit)]
 v=result('personas_validacion')
 v=v[(v.grupo==1)&~v.id.isin(omit)]
 pack=locked();rows=[]
 for y in ['mem3','his3']:
  c=[i if i!='mem2' or y=='mem3' else 'his2' for i in base]
  r,p=score(d,y,'auc',c,y)
  rows.append(dict(serie='con_PET',prueba=y,n=len(d),r=r['r'],p=r['p'],ahorro=r['ahorro']))
  r,p=eval_new(v,pack,y,y,np.random.default_rng(41322))
  rows.append(dict(serie='sin_PET',prueba=y,n=len(v),r=r['r'],p=r['p'],ahorro=r['mejora']))
 write(rows,'sin_parciales')
 print(pd.DataFrame(rows).round(3))
if __name__=='__main__':
 import sys
 if 'preparar' in sys.argv:preparar()
 else:analiza()
