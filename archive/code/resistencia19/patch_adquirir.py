from estadistica import *
PDIR=DATA/'patchseq'
PDIR.mkdir(exist_ok=True)
files=[["DataS1_Donor_table.csv",5918,"1376bc70f59f36dc025dda7a8b8366a835d17865","https://raw.githubusercontent.com/AllenInstitute/human_patchseq_gaba/5eb357a1cea246c7c847b5608a8fc7e87ea95b58/data/DataS1_Donor_table.csv"],["LeeDalley_ephys_fx.csv",651645,"adb69da1e27b3b798c7b9b4065f817a3b519ae34","https://raw.githubusercontent.com/AllenInstitute/human_patchseq_gaba/5eb357a1cea246c7c847b5608a8fc7e87ea95b58/data/LeeDalley_ephys_fx.csv"],["LeeDalley_manuscript_metadata.csv",145956,"92d1ec49b10b9e41ad21b34e01b0fda4f4eb2dfc","https://raw.githubusercontent.com/AllenInstitute/human_patchseq_gaba/5eb357a1cea246c7c847b5608a8fc7e87ea95b58/data/LeeDalley_manuscript_metadata.csv"],["LeeDalley_manuscript_metadata_v2.csv",153816,"521e675d85df3626101455898e90628bf58175c7","https://raw.githubusercontent.com/AllenInstitute/human_patchseq_gaba/5eb357a1cea246c7c847b5608a8fc7e87ea95b58/data/LeeDalley_manuscript_metadata_v2.csv"],["LeeDalley_morpho_features.csv",75423,"c3ed405fba8d5626729f875fdc56182473834b3f","https://raw.githubusercontent.com/AllenInstitute/human_patchseq_gaba/5eb357a1cea246c7c847b5608a8fc7e87ea95b58/data/LeeDalley_morpho_features.csv"],["acute.culture.locked_sstcalb1.ephys.csv",60307,"35720ca8787b0794cc3d1ea8cc1c5b1bcbdf4579","https://raw.githubusercontent.com/AllenInstitute/human_patchseq_gaba/5eb357a1cea246c7c847b5608a8fc7e87ea95b58/data/acute.culture.locked_sstcalb1.ephys.csv"],["complete_patchseq_data_sets1.RData",15959568,"526519a7d75a11938af4085945589d7d49226cfb","https://raw.githubusercontent.com/AllenInstitute/human_patchseq_gaba/5eb357a1cea246c7c847b5608a8fc7e87ea95b58/data/complete_patchseq_data_sets1.RData"],["complete_patchseq_data_sets2.RData",13740005,"ae3bd3acc55dfa987a0d1aef2a914d1ea82f9696","https://raw.githubusercontent.com/AllenInstitute/human_patchseq_gaba/5eb357a1cea246c7c847b5608a8fc7e87ea95b58/data/complete_patchseq_data_sets2.RData"],["vgic_genes.csv",11036,"122cab7c7eacdc615e8f83dfdc9ed6e876a9112b","https://raw.githubusercontent.com/AllenInstitute/human_patchseq_gaba/5eb357a1cea246c7c847b5608a8fc7e87ea95b58/data/vgic_genes.csv"]]
def getdata():
 out=[]
 for nm,n,sha,url in files:
  f=PDIR/nm
  if not f.exists():
   r=requests.get(url,timeout=(20,160));r.raise_for_status()
   assert len(r.content)==n
   f.write_bytes(r.content)
  b=f.read_bytes();assert len(b)==n
  assert hashlib.sha1(b'blob '+str(n).encode()+b'\0'+b).hexdigest()==sha
  out.append([nm,n,url,sha,hashlib.sha256(b).hexdigest()]);print(nm,n,flush=True)
 save(pd.DataFrame(out,columns=['archivo','bytes','url','sha_git','sha256']),'patch_archivos')
if __name__=='__main__':getdata()
