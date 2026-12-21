from panorama import *
def download_area():
 ls=[u for u in catalogue() if 'Level%202/' in u and '-B1-B' in u]
 assert len(ls)==4
 for url in sorted(ls,key=lambda x:('Hipp' not in x,'SMTG' not in x,'IPL' not in x)):
  name='uw_'+url.split('/')[-1]
  assert name.endswith('.csv') and url.startswith(('SMTG/','Caudate/','IPL/','Hippocampus/'))
  p=public(name,ROOT+url,root=C,limit=250000000,wait=95)
  print(p.name,p.stat().st_size,flush=True)
  time.sleep(2.)
if __name__=='__main__':download_area()
