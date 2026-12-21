"""Solo suplementos públicos y atlas de acceso abierto. Sin identidades ni metadatos de acceso controlado."""
from pathlib import Path
import hashlib,sys,os,csv
import requests
D=Path(__file__).parent.resolve()
F=D/'fuentes_aux';F.mkdir(exist_ok=True)
URL='https://personal.broadinstitute.org/cboix/multiregion/'
UC='https://cells.ucsc.edu/ad-multi-region/'
sources={'Mathys_T1.tsv':URL+'supplement/Supplementary_Table_1_sample_metadata.tsv','Mathys_UCSC.tsv':UC+'meta.tsv','Mathys_T2.xlsx':URL+'supplement/Supplementary_Table_2_Gene_expression_marker_lists.xlsx'}
locked={'Mathys_T1.tsv': '906d2a8cad5f8e201c860ec2810b4666b0a3502ddaf1f0521e876753501e6664', 'Mathys_UCSC.tsv': 'b0c5fead11f09481cbbb54d42df108ff1ba06bea957c36944d4907f5d00212ba', 'Mathys_T2.xlsx': '56bd8e6c56015f346acc34d99cc0d378069263babb65931aa8cca0fd2a37c664'}
def public(name,url,expected_hash=None):
 p=F/name
 if not p.exists():
  tmp=p.with_suffix(p.suffix+'.tmp')
  with requests.get(url,timeout=(12,60),stream=True) as resp:
   resp.raise_for_status()
   with tmp.open('wb') as f:
    for block in resp.iter_content(2**19):
     f.write(block)
     if f.tell()>200e6:raise ValueError('Tamaño inesperado')
  if expected_hash:assert hashlib.sha256(tmp.read_bytes()).hexdigest()==expected_hash
  tmp.replace(p)
 h=hashlib.sha256(p.read_bytes()).hexdigest()
 if expected_hash:assert h==expected_hash
 return [name,url,p.stat().st_size,h]
def main():
 rows=[]
 for name,url in sources.items():
  t=public(name,url,locked[name]);print(name,t[2],t[3],flush=True);rows.append(t)
 with (D/'res'/'mathys_fuentes.tsv').open('w',encoding='utf8',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['archivo','url','bytes','sha256']);w.writerows(rows)
if __name__=='__main__':main()
