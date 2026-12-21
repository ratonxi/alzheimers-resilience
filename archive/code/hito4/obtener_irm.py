from obtener import *
from collections import Counter
def getraw():
 idx=list_s3()
 d=pd.read_csv(b/'ds004856_participants.tsv',sep='\t',na_values=['xx'])
 d.index=d.participant_id.str[4:].astype(int)
 ab=pd.read_excel(b/'Template17_Amyloid.xlsx',sheet_name='Wave2').set_index('S#')
 d['ab']=pd.to_numeric(ab.GlobalSUVR,errors='coerce')
 z=d.dropna(subset=['ab','AgeMRI_W2','AgeMRI_W3'])
 n2=Counter(x.split('/')[1] for x,n,t in idx if 'wave2' in x and x.endswith('events.tsv'))
 n3=Counter(x.split('/')[1] for x,n,t in idx if 'wave3' in x and x.endswith('events.tsv'))
 keep=[u for u in z.participant_id if n2[u]==3 and n3[u]==3]
 print(len(z),len(keep),flush=True)
 (P/'cohorte.json').write_text(json.dumps(keep))
 batch([t for t in idx if t[0].split('/')[1] in keep and '/ses-wave2/' in t[0] and t[0].endswith(('_bold.json','_bold.nii.gz'))],7)
if __name__=='__main__':getraw()
