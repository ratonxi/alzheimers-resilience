"""Control para cuatro alternativas. Igualar los 24 estados previos y conservar las cuatro trayectorias de ruido."""
import sys
import r73_nuevas as a
def equalize(cache,n):
 ref,seed,ci=cache.stem.rsplit('_',2)
 seed=int(seed);ci=int(ci)
 assert ref.endswith('-cuatro')
 first=80+(seed-82000)//100
 assert 0<=ci-first<=3
 prior=cache.with_name(f'{ref}_{seed}_{first+(ci-first)%2}.npz')
 src=ordinary(prior,n)
 assert len(src)==25
 if prior!=cache:
  dst=ordinary(cache,n)
  assert not a.torch.equal(src[-1],dst[-1])
  src[-1]=dst[-1]
 a.mutate(src,'copiaSuelo')
 assert all(a.torch.equal(u[:,:,0],u[:,:,1])for u in src[:-1])
 return src
ordinary=a.state
def main(args):
 assert all(s.split('-')[2] in ('cuatro','cuatro8')and s.endswith('-copia4Suelo')for s in args)
 normal=a.settings
 a.state=equalize
 a.settings=lambda k:('suelo','nada')if k=='copia4Suelo'else normal(k)
 try:a.main(args)
 finally:a.state=ordinary;a.settings=normal
if __name__=='__main__':main(sys.argv[1:])
