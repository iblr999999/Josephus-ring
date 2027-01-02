import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm

N, K, D8 = 6, 6, 8

def survivors(depth):
    x = np.arange(N**depth, dtype=np.int64)
    c, tau = x.copy(), np.full(x.size, depth)
    digits = np.zeros((x.size, depth), dtype=np.int64)
    for t in range(depth):
        r = c % N
        digits[:, t] = r
        tau[(tau == depth) & (r < 2)] = t
        c = r + (N + 1) * (c // N)
    return x, tau, digits

x, tau, d = survivors(K)
grid_a = tau.reshape(216, 216)
grid_b = np.zeros((216, 216), dtype=np.int64)
grid_b[d[:,1]*36 + d[:,3]*6 + d[:,5], d[:,0]*36 + d[:,2]*6 + d[:,4]] = tau

def monna(a, p):
    out, a = np.zeros(a.size), a.copy()
    for j in range(K):
        out += (a % p) / p**(j+1)
        a //= p
    return out

s6 = x[tau == K]
x8, tau8, _ = survivors(D8)
counts = np.bincount(x8[tau8 == D8] % 3**D8, minlength=3**D8)

cmap = ListedColormap(['#d73027','#fc8d59','#fee090','#e0f3f8','#91bfdb','#4575b4','#000000'])
norm = BoundaryNorm(np.arange(-0.5, 7), 7)
fig, ax = plt.subplots(2, 2, figsize=(13, 11), dpi=160, layout='constrained')
a, b, c, e = ax.flat

a.imshow(grid_a, origin='lower', cmap=cmap, norm=norm, interpolation='nearest')
a.set_title(r'(a) Residues $x \;\mathrm{mod}\; 6^6$')
a.set_xlabel(r'$x \;\mathrm{mod}\; 216$')
a.set_ylabel(r'$\lfloor x/216 \rfloor$')

im = b.imshow(grid_b, origin='lower', cmap=cmap, norm=norm, interpolation='nearest')
b.set_title('(b) Digit-interleaved view (depth 6)')
b.set_xlabel(r'$(a_0,a_2,a_4)_6$')
b.set_ylabel(r'$(a_1,a_3,a_5)_6$')
cb = fig.colorbar(im, ax=[a, b], fraction=0.025, ticks=range(7))
cb.ax.set_yticklabels([rf'$\tau={t}$' for t in range(6)] + [r'$\tau\geq 6$'])

c.scatter(monna(s6 % 64, 2), monna(s6 % 729, 3), s=5, c='#1f4e78', marker='s', linewidths=0)
c.set_xlim(0, 1); c.set_ylim(0, 1)
c.set_title(r'(c) Survivors to depth 6 in $\mathbb{Z}_2 \times \mathbb{Z}_3$')
c.set_xlabel(r'$\mathbb{Z}_2$ Monna coordinate $u$ (64 points per column)')
c.set_ylabel(r'$\mathbb{Z}_3$ Monna coordinate $v$ (1 to 15 points per row)')

e.hist(counts, bins=np.arange(0.5, counts.max()+1.5), color='#2ca25f', edgecolor='white')
e.axvline((4/3)**D8, color='#d73027', ls='--', label=r'mean $(4/3)^8\approx 9.99$')
e.set_title(r'(d) $\mathbb{Z}_3$-slice sizes at depth 8 ($3^8$ slices)')
e.set_xlabel('Surviving points per slice')
e.set_ylabel('Number of slices'); e.legend()

fig.suptitle(r'$N=6,\ s=2$: finite-depth approximations')
fig.savefig('fig_n6_crt_survival.png')
