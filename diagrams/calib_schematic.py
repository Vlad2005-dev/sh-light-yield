"""Schematic of the H1949-51 SPE calibration setup (laser, tent, PMT, delay, digitiser)."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
plt.rcParams.update({'font.size': 9, 'font.family': 'serif'})
wire, muted, fibre = '#444444', '#555555', '#e07b00'
fig, ax = plt.subplots(figsize=(7.2, 3.9))

def box(x, y, w, h, txt, fc='white', fs=9):
    ax.add_patch(FancyBboxPatch((x-w/2, y-h/2), w, h, boxstyle='round,pad=0,rounding_size=2.5',
                                fc=fc, ec=wire, lw=0.9, zorder=4))
    ax.text(x, y, txt, ha='center', va='center', fontsize=fs, zorder=5)
def arrow(pts, col=wire, lw=0.9, ls='-'):
    xs, ys = zip(*pts); ax.plot(xs, ys, color=col, lw=lw, ls=ls, zorder=2)
    ax.annotate('', xy=pts[-1], xytext=pts[-2], arrowprops=dict(arrowstyle='-|>', color=col, lw=lw,
                mutation_scale=8, shrinkA=0, shrinkB=0), zorder=3)
def label(x, y, s, **kw): ax.text(x, y, s, fontsize=8.5, color=muted, **kw)

# light-tight tent
ax.add_patch(Rectangle((52, 52), 98, 56, fill=False, ec=muted, lw=1, ls='--'))
label(54, 104, 'light-tight tent', va='top')
# PMT lying horizontally
ax.add_patch(Rectangle((80, 72), 58, 14, fc='#3a3a3a', ec='none', zorder=3))
ax.add_patch(Rectangle((79, 72.5), 1.4, 13, fc='#c9a227', ec='none', zorder=4))
ax.text(109, 79, 'H1949-51 PMT', color='white', ha='center', va='center', fontsize=9, zorder=5)
for yc in (75, 83): ax.add_patch(Rectangle((138, yc-1.5), 4, 3, fc='#8c8c8c', ec='none', zorder=3))
label(141, 89.5, 'SHV', ha='center'); label(141, 66.5, 'BNC', ha='center')

# laser
box(21, 79, 58, 28, 'Hamamatsu C10196\nlaser (467 nm,\n116 ps pulses)', fs=9)
arrow([(50, 81), (79, 81)], col=fibre, lw=1.8)
label(67, 69, 'optical fibre', ha='center', va='top')

# HV
box(199, 100, 58, 15, 'HV supply\n($-1800$ to $-2400$ V)', fs=8.5)
arrow([(172, 100), (155, 100), (155, 83), (142, 83)])

# PMT signal to digitiser
box(199, 30, 64, 20, 'CAEN DT5742\ndigitiser\n(0.2 ns, 1024 samples)', fs=8.5)
arrow([(142, 75), (155, 75), (155, 34), (167, 34)])
label(160.5, 56, 'PMT signal', rotation=90, va='center', ha='center')

# SYNCH path
box(85, 22, 40, 14, 'ORTEC 416A\ndelay (100 ns)', fs=8.5)
arrow([(21, 65), (21, 22), (65, 22)])
label(23, 45, 'SYNCH', rotation=90, va='center')
arrow([(105, 22), (167, 22)])
label(136, 24, 'trigger', ha='center', va='bottom')

# PC
box(199, 3, 46, 10, 'PC (WaveDump)', fs=8.5)
arrow([(199, 20), (199, 8)])

ax.set_xlim(-10, 233); ax.set_ylim(-3, 110); ax.set_aspect('equal'); ax.axis('off')
fig.savefig('Figures/calib_schematic.pdf', bbox_inches='tight', facecolor='white')
fig.savefig('Figures/calib_schematic_preview.png', dpi=200, bbox_inches='tight', facecolor='white')
