from r6_pan import *
def without():
 hs=[h for h in SERIES if h!='GSE129308']
 out=[]
 for c in LEX:
  z=wide(hs,c)
  m=meta(z,hs).reset_index(names='gen')
  out.append(m.assign(clase=c))
 b=correct(pd.concat(out,ignore_index=True))
 save(b,'r6_somas_externo')
 print('otras 4',len(b),b[b.q_global.le(.05)].groupby('clase').size().to_dict(),flush=True)
 f=b[b.clase.eq('L23-IT')&b.gen.isin(['HES4','MID1IP1','RPH3A'])]
 print(report(f,'gen acuerdan z p q_global clasificadores',6))
if __name__=='__main__':without()
