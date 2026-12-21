from r6_pan_completo import *
from r6_nuevas_identidad import ref,ABSENCE
from r6_somas import NUEVO
import r6_nuevas_identidad as ident
REFCLS=('Sst','Pvalb','Vip','Lamp5','L23-IT','L4-IT','L5-IT','L6-IT')
def runref():
 for cl in REFCLS:
  source_all(cl)
 names=np.load(NUEVO/'genes.npy')
 x=tab('r6_somas_externo')
 ident.ABSENCE=list(set(ABSENCE)|set(x[x.q_global.le(.05)].gen)|set('HES4 RPH3A MID1IP1 MAP1B NTRK2 MAPT SYT1 SNAP25 RAB3A SYP STXBP1 NRXN3 NRXN2 NRXN1'.split()))
 v=ref(REFCLS,names)
 save(v,'r6_somas_ref')
 print(v.groupby('tipo').size())
if __name__=='__main__':runref()
