import subprocess, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
def canon(name, T):
    """T: (M,81) int8 word triples -> (M,3) uint64 canonical forms"""
    fi = os.path.join(HERE, 'c_in_%s.bin' % name); fo = os.path.join(HERE, 'c_out_%s.bin' % name)
    np.ascontiguousarray(T, dtype=np.int8).tofile(fi)
    exe = os.path.join(HERE, 'canon.exe' if os.name == 'nt' else 'canon')  # build: gcc -O2 -o canon canon.c
    subprocess.run([exe, 'Z9' if name == 'Z9' else 'Z3', fi, fo], check=True)
    out = np.fromfile(fo, dtype=np.uint64).reshape(-1, 3)
    os.remove(fi); os.remove(fo)
    return out
