"""Cotejar identificadores de adquisiciones de PRIDE, sin reasignar personas."""
import hashlib,sys,re
from pathlib import Path
import numpy as np,pandas as pd
from vf_msf import ROOT
def names(src):
 table=(src/'PXD037367_checksum.txt').read_text(encoding='UTF8')
 hashes={k:h for k,h in re.findall(r'(21323-\d{3}\.raw)\s+([0-9a-f]{40})',table)}
 assert len(hashes)==36
 return hashes
def download(src,root,ids):
 from origenes import public,digest
 hashes=names(src)
 folder=root/'raw'
 folder.mkdir(exist_ok=True,parents=True)
 for i in ids:
  k=f'21323-{i:03d}.raw'
  assert k in hashes
  u=public(k,ROOT+k,limit=900_000_000,root=folder,wait=170)
  assert digest(u,'sha1')==hashes[k]
  print(k,u.stat().st_size,'coincide con la lista de PRIDE',flush=True)
if __name__=='__main__':
 from origenes import C,F
 download(F,C/'msf_21323',map(int,sys.argv[1:]))
