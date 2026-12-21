"""Repetición local del cálculo de pares sin acceso a la red."""
import os,sys
from r8_gpu import *
def local(folder):
    folder.mkdir(exist_ok=True,parents=True)
    if os.name=='nt':
        import ctypes
        k=ctypes.WinDLL('kernel32',use_last_error=True)
        k.GetCurrentProcess.restype=ctypes.c_void_p
        k.SetPriorityClass.argtypes=[ctypes.c_void_p,ctypes.c_uint32]
        require(k.SetPriorityClass(k.GetCurrentProcess(),0x4000),'No se pudo bajar la prioridad')
    torch.set_num_threads(1)
    with torch.inference_mode():
        if not (folder/'g1.npz').exists():
            run_part(folder/'g1.npz',121000,512,'cpu',list(range(21)),2,True)
        choices=select(folder/'g1.npz')
        print('Elección prefijada',choices,hashlib.sha256((folder/'g1.npz').read_bytes()+(' '.join(map(str,choices))+'\n').encode()).hexdigest(),flush=True)
        if not (folder/'g2.npz').exists():
            run_part(folder/'g2.npz',131000,2048,'cpu',[0,*choices],4,True)
if __name__=='__main__':local(Path(sys.argv[1]))
