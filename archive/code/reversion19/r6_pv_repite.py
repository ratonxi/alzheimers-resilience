from pathlib import Path
import subprocess as sp,sys,hashlib
D=Path(__file__).parent.resolve()
files=['r6_pv_independiente.py','r6_pv.py','r6_pv_dir.py','r6_pv_genes.py']
def main():
 assert __debug__ and sys.version_info>=(3,11)
 for k in files:
  cmd=[sys.executable]+(['-S'] if k==files[0]else [])+[str(D/k)]
  if '--download' in sys.argv and k==files[0]:cmd+=['--download']
  row=sp.run(cmd,cwd=D,stdout=sp.PIPE,stderr=sp.STDOUT,creationflags=sp.CREATE_NO_WINDOW if sys.platform=='win32' else 0)
  print(row.stdout.decode('utf-8','replace'),flush=True);row.check_returncode()
 import pandas as pd
 allout=sorted((D/'replica').glob('r6_pv_*.tsv'));exact=0
 for p in allout:
  q=D/'tablas'/p.name
  if hashlib.sha256(p.read_bytes()).digest()==hashlib.sha256(q.read_bytes()).digest():exact+=1
  else:pd.testing.assert_frame_equal(pd.read_csv(p,sep='\t'),pd.read_csv(q,sep='\t'),check_exact=False,atol=1.e-9,rtol=1.e-8)
 assert len(allout)==11,len(allout)
 print('Tablas coincidentes',len(allout),'idénticas byte por byte',exact)
if __name__=='__main__':main()
