from obtener import *
from collections import Counter
import glob
def tab(f,sh):
 t=pd.read_excel(b/f,sheet_name=sh,na_values=['xx','XX','NA','na','N/A']).dropna(subset=['S#']).set_index('S#')
 assert t.index.is_unique
 return t
def memories(val=False):
 F=(b/'Episodica_120.xlsx')
 assert hashlib.sha256(F.read_bytes()).hexdigest()=='55c5ed9a82b56c2184b3117cc9f9f60de763473c7b86aa29fe977c5cf44715e2'
 assert (b/'Construct4_EpisodicMemory.xlsx').read_bytes()==(b/'Construct2_WorkingMemory.xlsx').read_bytes()
 d=pd.read_csv(b/'ds004856_participants.tsv',sep='\t',na_values=['xx','XX'])
 d.index=d.participant_id.str[4:].astype(int)
 df=pd.DataFrame(index=d.index)
 df['id']=d.participant_id
 df['edad']=d.AgeMRI_W2;df['mujer']=(d.Sex=='f').astype(int);df['estudios']=d.EduYrsEstCap
 df['intervalo']=d.CogW2toW3;df['intervalo_irm']=d.MRIW2toW3;df['mmse2']=d.MMSE_W2
 for j in [2,3]:
  ep=tab(F.name,j-1)
  assert len(d.index.difference(ep.index))==0
  # Comprobar alineación de las dos versiones por sexo y MMSE cuando se midieron.
  ids=ep.index.intersection(d.index)
  same=ep.loc[ids,'Sex'].notna()&d.loc[ids,'Sex'].notna()
  key=ids[same.to_numpy()]
  assert (ep.loc[key,'Sex'].str.lower()==d.loc[key,'Sex'].str.lower()).all()
  delta=ep.loc[ids].MMSE-d.loc[ids,'MMSE_W'+str(j)]
  assert np.allclose(delta.dropna(),0)
  for key,src in [('pal','HopDelayRcll15'),('nom','WjDelay17'),('his','LmStoryDelay18'),('inm_pal','HopImmRcll15'),('inm_nom','WjImm17'),('inm_his','LmStoryImm18'),('aciertos','HopRcgHit15'),('falsas','HopRcgFaTotal15')]:
   df[key+str(j)]=pd.to_numeric(ep[src],errors='coerce')
  df['mem'+str(j)]=((df['pal'+str(j)]-5.5)/2.5+(df['nom'+str(j)]-22)/9+(df['his'+str(j)]-26)/8)/3
 ab=tab('Template17_Amyloid.xlsx','Wave2')
 tau=tab('Template18_Tau.xlsx','wave2')
 hip=tab('Template_Structural_MRI.xlsx','SubcorticalVolume-W2')
 icv=tab('Template_Structural_MRI.xlsx','GlobalVariables-W2')
 speed=tab('Construct1_SpeedOfProcessing.xlsx',1)
 num=lambda s:pd.to_numeric(s,errors='coerce')
 df['amiloide']=num(ab.GlobalSUVR);df['tau']=num(tau.TemporalMetaSUVR)
 df['tau_ec']=num(tau.EntorhinalSUVR)
 df['dtau']=num(tau.MRItoTau);df['damiloide']=num(ab.MRItoAmyloid)
 df['vol_hip']=num(hip.LhHippocampusVol)+num(hip.RhHippocampusVol)
 df['intracraneal']=num(icv.TotalIntracranialVol);df['hip']=df.vol_hip*1000/df.intracraneal
 df['velocidad']=num(speed.DigSymTotal2)
 df['lista']=df.id.isin(json.loads((P/('validacion.json' if val else 'cohorte.json')).read_text('utf8'))).astype(int)
 df['mri3']=d.AgeMRI_W3.notna().astype(int)
 df['frecuencia3']=np.nan
 for s in df.loc[df.lista==1,'id']:
  labels=np.concatenate([pd.read_csv(x,sep='\t').trial_type.to_numpy() for x in sorted((b/'eventos').glob(s+'_ses-wave3*.tsv'))])
  assert len(labels)==96
  df.loc[df.id==s,'frecuencia3']=(labels==1).sum()/(labels!=4).sum()
 z=df.query('lista==1').copy()
 print('inicial',len(df),'V2 con PET',df.amiloide.notna().sum(),'lista',len(z),flush=True)
 print(z.isna().sum().loc[lambda s:s>0].to_dict(),flush=True)
 # De quienes no entran en la lista, solo se conservan campos para comparar disponibilidad.
 aux=df.loc[df.amiloide.notna(),['lista','mri3','edad','mujer','estudios','amiloide','mem2','mmse2','hip','tau']].copy()
 if not val:aux.to_csv(data/'disponibilidad.csv',index=False)
 z.to_csv(data/('visitas_validacion.csv' if val else 'visitas.csv'),index=False)
def collect(lote=''):
 ids=json.loads((P/('validacion.json' if lote=='validacion' else 'cohorte.json')).read_text())
 suf='_'+lote if lote else ''
 records=[];banks=[];labels=[];md=[];raw=[];n=[]
 for sub in ids:
  f=P/('matrices'+suf)/(sub+'.npz')
  u=np.load(f)
  s=pd.DataFrame(u['qc'],columns=u['cols']);s.insert(0,'id',sub);records.append(s)
  banks.append(u['Q']);raw.append(u['K']);labels.append(u['y']);md.append(u['efdm']);n.append(u['n'])
 pd.concat(records).to_csv(data/('calidad_series'+suf+'.csv'),index=False)
 np.savez_compressed(data/('similitudes'+suf+'.npz'),id=np.array(ids,str),Q=np.stack(banks),K=np.stack(raw),y=np.stack(labels),md=np.stack(md),n=np.array(n))
if __name__=='__main__':
 group=sys.argv[1] if len(sys.argv)>1 else ''
 if group!='tercera':memories(group=='validacion')
 collect(group)
