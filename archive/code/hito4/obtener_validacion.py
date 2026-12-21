from obtener import *
from collections import Counter
if __name__=='__main__':
 orig=set(json.loads((P/'cohorte.json').read_text()))
 idx=list_s3()
 n2=Counter(x.split('/')[1] for x,n,t in idx if 'wave2' in x and x.endswith('events.tsv'))
 n3=Counter(x.split('/')[1] for x,n,t in idx if 'wave3' in x and x.endswith('events.tsv'))
 keep=sorted(s for s in n2 if n2[s]==3 and n3[s]==3 and s not in orig)
 assert len(keep)==76 and orig.isdisjoint(keep)
 (P/'validacion.json').write_text(json.dumps(keep))
 batch([t for t in idx if t[0].split('/')[1] in keep and '/ses-wave2/' in t[0] and t[0].endswith(('_bold.json','_bold.nii.gz'))],6)
