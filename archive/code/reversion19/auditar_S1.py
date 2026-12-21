"""Read aggregate Tables S1/S7 only. Check direction of contrasts without using individual protein selections."""
import numpy as np
from pathlib import Path
from auditar_S10 import fetch,openpyxl,csv,argparse
def measure(book,k):
 tab=book['Table S'+str(k)]
 it=tab.iter_rows(min_row=6,values_only=True)
 h=next(it);t=list(it)
 assert len(t)==7814
 assert len(set(m[1] for m in t))==len(t)
 sel=[11,12,13] if k==1 else [5,6,7,8,18,19,20,21,22,23]
 if k==1:
  assert list(h[11:14])==['Fold Change log2(NCI/AD)','Fold Change log2(NCI/MCI)','Fold Change log2(AD/MCI)']
 else:
  assert list(h[5:9])==['NCI','Class A','Class B','Class C']
 data={row[1]:[row[i] for i in sel] for row in t}
 keys=sorted(data)
 return keys,np.asarray([data[k] for k in keys],float).T
def test(book):
 ka,x=measure(book,1);kb,y=measure(book,7)
 assert ka==kb and np.isfinite(x).all() and np.isfinite(y).all()
 u,v,w=x
 # Literal log-ratio headers require u-v+w=0. Inverting first two requires u-v-w=0.
 ok=np.abs(u-v+w);alt=np.abs(u-v-w)
 a,b,c,d,ba,ca,da,cb,db,dc=y
 f=(u*204+v*173)/377
 g=(b*128+c*71+d*158)/357-a
 h=(ba*128+ca*71+da*158)/357
 out=[]
 for label,z in [('S1_literal',ok),('S1_otro_signo',alt),('S7_AB',np.abs(ba-ca+cb)),('S7_AC',np.abs(ba-da+db)),('S7_BC',np.abs(ca-da+dc))]:
  out.append([label,len(z),int(np.sum(z<1.e-10)),f'{np.median(z):.4g}',f'{np.max(z):.4g}','',''])
 for name,g0 in [('medias',g),('contrastes',h)]:
  for way,p in [('literal',-f),('inversa',f)]:
   out.append([name+'_'+way,len(p),'',f'{np.median(abs(g0-p)):.8g}',f'{max(abs(g0-p)):.8g}',f'{np.corrcoef(g0,p)[0,1]:.9f}',int(sum(g0*p>0))])
 assert np.all(alt<2e-15) and np.corrcoef(f,g)[0,1]>.976 and np.corrcoef(f,h)[0,1]>.961
 return out
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('carpeta',type=Path);p.add_argument('--download',action='store_true');p.add_argument('--salida',default='sentido_s1.tsv')
 args=p.parse_args()
 f=fetch(args.carpeta,args.download)
 book=openpyxl.load_workbook(f,read_only=True,data_only=True)
 try:rows=test(book)
 finally:book.close()
 with open(args.salida,'w',encoding='utf-8',newline='') as h:
  w=csv.writer(h,delimiter='\t',lineterminator='\n')
  w.writerow(['contraste','n','cierre_error_menor_1e_10','mediana_error','max_error','r','signos_coinciden'])
  w.writerows(rows)
 for row in rows:print(*row)
