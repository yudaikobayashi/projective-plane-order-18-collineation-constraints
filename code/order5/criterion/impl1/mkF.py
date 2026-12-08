# positive control: random F with (F1) and nonsingular A (a<=5 not required by the method)
import numpy as np, sys
rng = np.random.default_rng(int(sys.argv[1]))
while True:
    F = np.array([rng.permutation(np.repeat([0,1,2], 9)) for _ in range(13)]).T
    A = (F[:, None, :] == F[None, :, :]).sum(2)
    if abs(np.linalg.det(A.astype(float))) > 0.5: break
np.save(f'ctrlF{sys.argv[1]}.npy', F); print('ok')
