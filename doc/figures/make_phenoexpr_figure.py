#!/usr/bin/env python3
"""Generate a 2x2 panel figure illustrating phenotype expression models for the Nemo manual."""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

# Use a clean style suitable for a LaTeX manual
mpl.rcParams.update({
    'font.family': 'serif',
    'font.size': 11,
    'axes.labelsize': 12,
    'axes.titlesize': 13,
    'legend.fontsize': 9.5,
    'xtick.labelsize': 10,
    'ytick.labelsize': 10,
    'lines.linewidth': 2.0,
    'axes.linewidth': 0.8,
    'xtick.major.width': 0.8,
    'ytick.major.width': 0.8,
    'figure.dpi': 300,
    'savefig.dpi': 300,
    'text.usetex': False,
    'mathtext.fontset': 'cm',
})

fig, axes = plt.subplots(2, 2, figsize=(9, 7.5))
fig.subplots_adjust(hspace=0.38, wspace=0.30, left=0.08, right=0.97, top=0.95, bottom=0.07)

colors = ['#2166ac', '#d6604d', '#4daf4a', '#984ea3', '#ff7f00']

# ─────────────────────────────────────────────
# Panel A: Linear norm-of-reaction
# z = g0 + g1 * (e - g2)
# ─────────────────────────────────────────────
ax = axes[0, 0]
e = np.linspace(-2, 2, 200)
g0 = 0.0
g2 = 0.0
slopes = [(-1.0, '$g_1 = -1$'), (0.0, '$g_1 = 0$'), (0.5, '$g_1 = 0.5$'), (1.5, '$g_1 = 1.5$')]

for i, (g1, label) in enumerate(slopes):
    z = g0 + g1 * (e - g2)
    ax.plot(e, z, color=colors[i], label=label)

ax.axhline(0, color='grey', linewidth=0.5, linestyle='-')
ax.axvline(0, color='grey', linewidth=0.5, linestyle='-')
ax.set_xlabel('Environment ($e$)')
ax.set_ylabel('Phenotype ($z$)')
ax.set_title('(A)  Linear norm-of-reaction')
ax.legend(loc='upper left', framealpha=0.9)
ax.set_xlim(-2, 2)
ax.set_ylim(-3, 3)

# ─────────────────────────────────────────────
# Panel B: Liability with single fixed threshold (step function)
# ─────────────────────────────────────────────
ax = axes[0, 1]
liability = np.linspace(-3, 3, 1000)
T = 0.0
v0, v1 = 0.0, 1.0

# Step function
z_step = np.where(liability < T, v0, v1)
ax.plot(liability, z_step, color=colors[0], linewidth=2.5)

# Mark the threshold
ax.axvline(T, color='grey', linewidth=0.8, linestyle='--', alpha=0.7)
ax.annotate('$T$', xy=(T, -0.08), ha='center', va='top', fontsize=11, color='grey')

# Shade regions
ax.fill_between(liability, v0, where=liability < T, alpha=0.08, color=colors[0])
ax.fill_between(liability, v1, where=liability >= T, alpha=0.08, color=colors[0])

ax.text(-1.5, 0.12, '$v_0$', fontsize=12, ha='center', color=colors[0])
ax.text(1.5, 0.88, '$v_1$', fontsize=12, ha='center', color=colors[0])

ax.set_xlabel('Liability ($l$)')
ax.set_ylabel('Phenotype ($z$)')
ax.set_title('(B)  Single threshold (step)')
ax.set_xlim(-3, 3)
ax.set_ylim(-0.15, 1.15)
ax.set_yticks([0, 0.5, 1.0])

# ─────────────────────────────────────────────
# Panel C: Liability with three thresholds (4 classes)
# ─────────────────────────────────────────────
ax = axes[1, 0]
liability = np.linspace(-4, 4, 1000)
thresholds = [-1.5, 0.0, 1.5]
values = [0.0, 0.3, 0.7, 1.0]

z_multi = np.full_like(liability, values[-1])
for i in range(len(thresholds) - 1, -1, -1):
    z_multi = np.where(liability < thresholds[i], values[i], z_multi)

ax.plot(liability, z_multi, color=colors[0], linewidth=2.5)

# Mark thresholds
for j, T in enumerate(thresholds):
    ax.axvline(T, color='grey', linewidth=0.8, linestyle='--', alpha=0.7)
    ax.annotate(f'$T_{j+1}$', xy=(T, -0.06), ha='center', va='top', fontsize=10, color='grey')

# Label class values
positions = [-2.75, -0.75, 0.75, 2.75]
for j, (pos, val) in enumerate(zip(positions, values)):
    ax.text(pos, val + 0.07, f'$v_{j}$', fontsize=11, ha='center', color=colors[0])

ax.set_xlabel('Liability ($l$)')
ax.set_ylabel('Phenotype ($z$)')
ax.set_title('(C)  Multiple thresholds (step)')
ax.set_xlim(-4, 4)
ax.set_ylim(-0.15, 1.15)
ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])

# ─────────────────────────────────────────────
# Panel D: Liability with logistic (sigmoid) function
# z = v0 + (v1 - v0) / (1 + exp(-s * (l - T)))
# ─────────────────────────────────────────────
ax = axes[1, 1]
liability = np.linspace(-3, 3, 500)
T = 0.0
v0, v1 = 0.0, 1.0

steepnesses = [(1.0, '$s = 1$'), (3.0, '$s = 3$'), (10.0, '$s = 10$'), (50.0, '$s = 50$')]

for i, (s, label) in enumerate(steepnesses):
    sigmoid = 1.0 / (1.0 + np.exp(-s * (liability - T)))
    z = v0 + (v1 - v0) * sigmoid
    ax.plot(liability, z, color=colors[i], label=label)

# Also show step function for reference
z_step = np.where(liability < T, v0, v1)
ax.plot(liability, z_step, color='grey', linewidth=1.2, linestyle=':', label='step ($s \\to \\infty$)')

ax.axvline(T, color='grey', linewidth=0.8, linestyle='--', alpha=0.5)
ax.annotate('$T$', xy=(T, -0.08), ha='center', va='top', fontsize=11, color='grey')

ax.set_xlabel('Liability ($l$)')
ax.set_ylabel('Phenotype ($z$)')
ax.set_title('(D)  Logistic response at threshold')
ax.legend(loc='upper left', framealpha=0.9, handlelength=1.5)
ax.set_xlim(-3, 3)
ax.set_ylim(-0.15, 1.15)
ax.set_yticks([0, 0.5, 1.0])

# Save
outpath = '/home/fred/ownCloud/nemo-doc/Figures/Phenotype-expression-models.png'
fig.savefig(outpath, bbox_inches='tight', pad_inches=0.05)
print(f'Saved: {outpath}')
plt.close()
