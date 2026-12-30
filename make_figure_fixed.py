import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.colors import ListedColormap

plt.rcParams.update({
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "mathtext.fontset": "stix",
})

# ==========================================
# 1. Compute stopping time tau(x) for N=4, s=2, depth k=6 (4^6 = 4096 = 64x64)
# ==========================================
N, s, k = 4, 2, 6
side = N ** (k // 2)  # 64
naive_grid = np.zeros((side, side), dtype=int)
phi_grid = np.zeros((side, side), dtype=int)

for x in range(N ** k):
    val = x
    tau = k  # k means survived all k steps (0..k-1)
    digits = []
    for t in range(k):
        r = val % N
        digits.append(r)
        if r < s and tau == k:
            tau = t
        val = val + val // N

    # (a) Naive row-major layout of x mod N^k
    r_naive, c_naive = divmod(x, side)
    naive_grid[r_naive, c_naive] = tau

    # (b) Phi_N-conjugate 2D carpet: even digits on x-axis, odd digits on y-axis
    c_phi = digits[0] * (N ** 2) + digits[2] * N + digits[4]
    r_phi = digits[1] * (N ** 2) + digits[3] * N + digits[5]
    phi_grid[r_phi, c_phi] = tau

# Distinct palette for tau = 0..5 (killed) and 6 (6-step survivor)
colors = ["#d73027", "#fc8d59", "#fee090", "#e0f3f8", "#91bfdb", "#4575b4", "#111111"]
cmap = ListedColormap(colors)

fig, axes = plt.subplots(2, 2, figsize=(11.5, 9.5), dpi=200, layout="constrained")
ax_a, ax_b, ax_c, ax_d = axes.flat

# Panel (a): Naive residue space
im_a = ax_a.imshow(naive_grid, cmap=cmap, vmin=-0.5, vmax=k + 0.5, origin="lower", interpolation="nearest")
ax_a.set_title(r"(a) Naive residue space $x \;\mathrm{mod}\; 4^6$ ($64 \times 64$)")
ax_a.set_xlabel(r"$x \;\mathrm{mod}\; 64$")
ax_a.set_ylabel(r"$\lfloor x / 64 \rfloor$")

# Panel (b): Phi_N-conjugate fractal carpet
im_b = ax_b.imshow(phi_grid, cmap=cmap, vmin=-0.5, vmax=k + 0.5, origin="lower", interpolation="nearest")
ax_b.set_title(r"(b) Digit-interleaved view of $\Phi_4^{-1}(x)$ (planar Cantor dust)")
# Planar product set C x C: each axis has dimension 1/2, the product has dimension 1
ax_b.set_xlabel(r"Even-step digits $(a_0, a_2, a_4)_4$")
ax_b.set_ylabel(r"Odd-step digits $(a_1, a_3, a_5)_4$")

cbar = fig.colorbar(im_b, ax=[ax_a, ax_b], fraction=0.025, pad=0.03, ticks=range(k + 1))
cbar.ax.set_yticklabels([rf"$\tau={t}$" for t in range(k)] + [rf"$\tau \geq {k}$"])
cbar.set_label(r"Stopping time $\tau(x)$ ($D_2=\{0,1\}$)")

# Panel (c): 1D Cantor strip comparison K_4^(2) vs S_infinity^(2)(4)
def get_intervals(depth, allow_first_all=False):
    prefixes = [[]]
    for step in range(depth):
        digits_allowed = range(N) if (step == 0 and allow_first_all) else range(s, N)
        prefixes = [p + [d] for p in prefixes for d in digits_allowed]
    width = N ** (-depth)
    starts = [sum(p[j] * (N ** (-(j + 1))) for j in range(depth)) for p in prefixes]
    return starts, width

depth_strip = 5
starts_K, w_strip = get_intervals(depth_strip, allow_first_all=False)
starts_S, _ = get_intervals(depth_strip, allow_first_all=True)

for st in starts_K:
    ax_c.add_patch(patches.Rectangle((st, 0.58), w_strip, 0.25, facecolor="#1b4f72", edgecolor="none"))
for st in starts_S:
    ax_c.add_patch(patches.Rectangle((st, 0.17), w_strip, 0.25, facecolor="#b03a2e", edgecolor="none"))

for q in [0.25, 0.5, 0.75]:
    ax_c.axvline(q, color="gray", linestyle="--", linewidth=0.7, alpha=0.6)

ax_c.set_xlim(0, 1)
ax_c.set_ylim(0, 1)
ax_c.set_yticks([0.295, 0.705])
ax_c.set_yticklabels([
    r"$S_\infty^{(2)}(4) = \bigsqcup_{r=0}^3 g_r(K_4^{(2)})$" + "\n" + r"($\mathcal{H}^{1/2}_{d_4} = 2$)",
    r"$K_4^{(2)}$ (depth-5 cover)" + "\n" + r"($\mathcal{H}^{1/2}_{d_4} = 1$)"
])
ax_c.set_xlabel(r"Base-4 symbolic coordinate $\sum_{j\geq 0} a_j 4^{-(j+1)} \in [0,1]$")
ax_c.set_title(r"(c) Finite-depth approximations ($N=4, s=2$, depth $5$)")

# Panel (d): Hausdorff dimension alpha_{N,s} across N and s
N_vals = np.arange(2, 13)
styles = [(1, "o-", "#2e86c1"), (2, "s-", "#117a65"), (3, "^-", "#a93226")]
for s_val, fmt, col in styles:
    valid_N = N_vals[N_vals >= s_val + 1]
    dims = np.log(valid_N - s_val) / np.log(valid_N)
    ax_d.plot(valid_N, dims, fmt, color=col, linewidth=1.8, markersize=5,
              label=rf"$s={s_val}$ ($\dim_H = \log(N-{s_val})/\log N$)")

ax_d.scatter([4], [0.5], s=90, facecolors="none", edgecolors="black", linewidths=1.5, zorder=5)
ax_d.annotate(r"$(N=4, s=2): \alpha=1/2$", xy=(4, 0.5), xytext=(6.2, 0.42),
              arrowprops=dict(arrowstyle="->", lw=1.0), fontsize=8.5)
ax_d.axhline(1.0, color="gray", linestyle=":", linewidth=0.9)
ax_d.set_xlim(1.5, 12.5)
ax_d.set_ylim(-0.05, 1.05)
ax_d.set_xticks(N_vals)
ax_d.set_xlabel(r"Parameter $N = n - 1$")
ax_d.set_ylabel(r"Hausdorff dimension $\alpha_{N,s}$")
ax_d.set_title(r"(d) Dimension of $K_N^{(s)}$ for $N > s$")
ax_d.grid(alpha=0.25)
ax_d.legend(loc="lower right", frameon=True, fontsize=8)

fig.savefig("fig_nadic_survival.pdf", bbox_inches="tight")
fig.savefig("fig_nadic_survival.png", dpi=600, bbox_inches="tight")
print("Saved fig_nadic_survival.pdf and fig_nadic_survival.png")
