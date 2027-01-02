import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

N_LIST = [4, 5, 6, 7, 8, 9]   # change N here
S, K = 2, 6                   # death window size, depth (keep K = 6)

def grids(N):
    x = np.arange(N**K, dtype=np.int64)
    c, tau = x.copy(), np.full(x.size, K)
    d = []
    for t in range(K):
        r = c % N
        d.append(r)
        tau[(tau == K) & (r < S)] = t
        c = r + (N + 1) * (c // N)
    side = N**3
    a = tau.reshape(side, side)
    b = np.empty_like(a)
    b[d[1]*N*N + d[3]*N + d[5], d[0]*N*N + d[2]*N + d[4]] = tau
    return a, b

cmap = ListedColormap(['#d73027','#fc8d59','#fee090','#e0f3f8','#91bfdb','#4575b4','#000000'])
fig, axes = plt.subplots(2, len(N_LIST), figsize=(3.4*len(N_LIST), 7.4), layout='constrained')
for j, N in enumerate(N_LIST):
    for i, g in enumerate(grids(N)):
        ax = axes[i, j]
        im = ax.imshow(g, origin='lower', cmap=cmap, vmin=-0.5, vmax=K+0.5, interpolation='nearest')
        ax.set_xticks([]); ax.set_yticks([])
    axes[0, j].set_title(f'N = {N}   (alive: {((N-S)/N)**K:.1%})')
axes[0, 0].set_ylabel('(a) residue order')
axes[1, 0].set_ylabel('(b) digit-interleaved')
cb = fig.colorbar(im, ax=axes, ticks=range(K+1), fraction=0.015, pad=0.01)
cb.ax.set_yticklabels([f'τ={t}' for t in range(K)] + [f'τ≥{K}'])
fig.savefig('fig_N_row.png', dpi=300)
