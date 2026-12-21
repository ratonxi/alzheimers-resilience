from vf_hip_clase import *
from vf_neuropeptidos import tbl,materials,save0,NPP
from itertools import product,combinations
CLUE={
 'GABA':'DLX1 DLX2 DLX5 DLX6 DLX6OS1 BTBD11 GRIK1 CACNA2D2 NPAS1 HTR3A FREM1',
 'DG':'PROX1 C1QL2 C1QL3 STXBP6 DSP TRPC6 CAPN3',
 'piramidal1':'WFS1 FIBCD1 POU3F1 MAN1A EGFL6 LPAR3',
 'piramidal2':'GRIK4 RGS14 VWC2L CUX2 PRKCD BGLAP3 NAA11 NR3C2',
 'neuronas':'GRIN2B RBFOX3 RBFOX1 SYT4 STMN2 SLC30A3 NEUROD6 KCNH7',
 'astrocitos':'GFAP SLC1A2 SLC1A3 AQP4 ALDH1L1 GJA1 SLC7A10 TNC ETNPPL SOX9',
 'microglia':'CSF1R CX3CR1 INPP5D TREM2 HMHA1 MYO1F P2RY12 C1QA LY86',
 'oligo':'PLP1 MOG MAG MBP CNP MOBP ASPA',
 'OPC':'PDGFRA VCAN LHFPL3 CACNG4 CSPG4 SOX10',
 'vasos':'CLDN5 FLT1 VTN FLT4 SLC6A13 SLCO1A4 RGS5 NOSTRIN ITM2A',
 'ependimo':'FOXJ1 DNAH12 DNAAF3 TTC21A CCDC170 RARRES2 DYNLRB2 FRMPD2'}
CLUE={k:v.split()for k,v in CLUE.items()}
MARKERS=set(sum(CLUE.values(),[]))
MGE='LHX6 SOX6 SATB1 RBP4 CHODL ETV1 NPY1R PTHLH TAC1 PVALB SST'.split()
def group_labels(t,g,x,idx):
 q,b=combine(x,idx)
 # Ponderación igual por gen. El denominador de enriquecimiento es el promedio de todos los núcleos del mismo fichero.
 def mean1(y):
  return (y+.5)/(y.sum(axis=0)+.5*len(g))*1.e6
 a=mean1(q);z=np.log2((a+1.)/(mean1(q.sum(1,keepdims=True))+1.))
 I=~g.duplicated(keep=False)
 z=pd.DataFrame(z[I],index=g[I],columns=b)
 markers=pd.DataFrame({k:z.reindex(z.index.intersection(v)).clip(-2,6).mean(axis=0) for k,v in CLUE.items()})
 lab=markers.idxmax(axis=1)
 weak=markers.max(axis=1)<.45
 lab.loc[weak]='otros'
 def main(a):
  if a in ['DG','piramidal1','piramidal2','neuronas']:return 'excitadora'
  if a in ['oligo','OPC']:return 'oligodendroglia'
  if a in ['ependimo','vasos','otros']:return 'otros'
  return a
 cell=lab.reindex(idx).reset_index(drop=True)
 det=markers.copy()
 det['ganadora']=lab
 det['tamanio']=np.bincount(idx)
 det['fuerza']=markers.max(axis=1)
 det['margen']=np.sort(markers.values)[:,-1]-np.sort(markers.values)[:,-2]
 for gen in ['GAD1','GAD2','SLC32A1','ERBB4','SST','PVALB','VGF','SLC17A7','CAMK2A']:
  det[gen]=z.loc[gen]
 return cell,cell.map(main),det
def getlab(t,g,x,cache,src,rebuild=False):
 gr={}
 tab=[]
 r=None
 for lab in ['principal','menos','lote','abundante']:
  path=cache/'habib_vf'/('grupo_'+lab+'.npy')
  if not rebuild and path.exists():idx=np.load(path)
  else:
   if r is None:r,_=axes(t,g,x,src,cache)
   idx=labels(t,r,lab)
  f,m,o=group_labels(t,g,x,idx)
  gr[lab]=pd.DataFrame(dict(detalle=f,grupo=m,k=idx))
  q=o.rename_axis('clase').reset_index().assign(modelo=lab)
  tab.append(q)
 return gr,pd.concat(tab)
def agg(t,g,x,cat):
 s=t.animal.astype(str)+'@'+cat.astype(str)
 a,k=combine(x,s)
 names=[u.split('@')for u in k]
 d=pd.DataFrame(dict(animal=[int(p[0])for p in names],grupo=[p[1]for p in names],nuc=s.value_counts().reindex(k).values,total=a.sum(axis=0)))
 d=d.join(t.groupby('animal')[['metodo','estado']].first(),on='animal',validate='m:1')
 d['ad']=d.estado.eq('5xFAD').astype(int)
 d['equipo']=d.metodo.eq('EZ').astype(int)
 ok=~g.duplicated(keep=False)
 return d,pd.DataFrame(a[ok].T,columns=g[ok])
def emread(cache,src,rebuild=False):
 t,g,x=raw(src,cache)
 gr,details=getlab(t,g,x,cache,src,rebuild=rebuild)
 a=gr['principal']
 q=a.groupby('grupo').size()
 print('clases',q.to_dict(),flush=True)
 return (t,g,x),gr,details
if __name__=='__main__':
 from origenes import C,F,R
 (t,g,x),gr,b=emread(C,F)
 save0(b,R,'hip_grupos')
 print(b.pivot_table(index='ganadora',columns='modelo',values='tamanio',aggfunc='sum').to_string())
 print(b[b.modelo=='principal'][['clase','ganadora','margen','GAD1','GAD2','SLC32A1','SLC17A7']].round(1).to_string(index=False))
