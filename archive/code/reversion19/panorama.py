from origenes import *
import html
REF='https://panoramaweb.org/ADBrainCleanDiagDIA.url'
ROOT='https://panoramaweb.org/Panorama%20Public/2022/MacCoss%20-%20Human%20AD%20Clean%20Diagnosis%20DIA%20Data/'
def catalogue():
 p=T/'panorama0.html'
 if not p.exists():public(p.name,REF,root=T)
 h=p.read_text(encoding='UTF8')
 ls=sorted(set(html.unescape(t) for t in re.findall(r'href="([^"]+)"',h) if 'filecontent-sendFile.view' in t))
 return ls
def obtain(level='3B'):
 ls=[u for u in catalogue() if 'Level%20'+level+'/' in u]
 assert len(ls)==4
 for url in ls:
  name='uw_'+url.split('/')[-1]
  assert name.endswith('.csv') and url.startswith(('SMTG/','Caudate/','IPL/','Hippocampus/'))
  try:
   p=public(name,ROOT+url,root=C,limit=250000000,wait=95)
   print(p.name,p.stat().st_size,flush=True)
  except requests.HTTPError as e:
   print(e.response.status_code,e.response.headers.get('Retry-After','-'),flush=True)
   if e.response.status_code in (403,429):break
  time.sleep(2.)
if __name__=='__main__':obtain(sys.argv[1] if len(sys.argv)>1 else '3B')
