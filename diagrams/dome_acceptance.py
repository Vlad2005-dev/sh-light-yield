"""Effective water length for PMT39 (10-inch R7081-100-10): beaker held 2-3 mm above the bare glass dome, air gap, no gel."""
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
plt.rcParams.update({'font.size': 9, 'font.family': 'serif', 'mathtext.fontset': 'cm'})

n_w, beta = 1.333, 0.99978
th = np.arccos(1/(n_w*beta)); tw = np.tan(th)
tha = np.arcsin(n_w*np.sin(th))                  # angle in air, 61.8 deg
R, c, a, H, g = 136.69, 110.0, 52.5, 132.0, 2.5   # dome radius, half-chord, beaker radius, water height, air gap
s = R - np.sqrt(R**2 - c**2)
dome = lambda x: np.sqrt(R**2 - x**2) - R

def hit(r0, sg=1):
    """Ray leaving the base at radius r0 (height g) in air; return dome hit point or None."""
    dx, dz = sg*np.sin(tha), -np.cos(tha); px, pz = sg*r0, g
    ocx, ocz = px, pz + R; b = ocx*dx + ocz*dz; cc = ocx**2 + ocz**2 - R**2; disc = b*b - cc
    if disc < 0: return None
    t = -b - np.sqrt(disc); return px + t*dx, pz + t*dz
rs = np.linspace(0, a, 4001); rmax = max(r for r in rs if hit(r) is not None)
z_eff = rmax/tw

ink, grey, cher, red, pc, water, purple, air = '#222222', '#888888', '#d0622d', '#c0392b', '#e6a020', '#dcebf7', '#5a4fb0', '#f4f4f4'
fig, ax = plt.subplots(figsize=(6.4, 5.4))
ax.add_patch(Rectangle((-a, g), 2*a, H, fc=water, ec='none'))
for x in (-a, a): ax.plot([x, x], [g, g+H+8], color=grey, lw=2)
ax.plot([-a-1, a+1], [g, g], color=grey, lw=2.5)
xd = np.linspace(-c, c, 400); ax.plot(xd, dome(xd), color=pc, lw=3.5)
ax.plot([-c, 200], [-s, -s], color=grey, lw=0.8, ls='--')
# muon
ax.annotate('', xy=(0, -s+4), xytext=(0, g+H+22), arrowprops=dict(arrowstyle='-|>', color=ink, lw=1.2))
ax.text(3, g+H+18, r'$\mu$', fontsize=12, color=ink)
ax.plot([0, 0], [g, g+z_eff], color=red, lw=4, solid_capstyle='butt', zorder=4)
# radius
ax.plot([0, 0], [-s, -R], color=grey, lw=0.8, ls='--'); ax.plot([0, c], [-R, -s], color=purple, lw=1.4)
ax.plot(0, -R, 'o', color=purple, ms=4); ax.text(4, -R-9, 'centre of dome', fontsize=8.5)
ax.text(62, -100, r'$R = 136.69$ mm', fontsize=9, color=purple)
# accepted cone: from z_eff to base edge at rmax, then into air to the dome
for sg in (1, -1):
    ax.plot([0, sg*rmax], [g+z_eff, g], color=cher, lw=1.5)
    xe, ze = hit(rmax*0.999, sg); ax.plot([sg*rmax, xe], [g, ze], color=cher, lw=1.5); ax.plot(xe, ze, 'o', color=cher, ms=3.5)
ax.plot(0, g+z_eff, 'o', color=cher, ms=4, zorder=5)
# a missed ray from higher up
zm = 52; rm = zm*tw
ax.plot([0, rm], [g+zm, g], color=grey, lw=1, ls=(0, (4, 3)))
ax.plot([rm, rm+70*np.sin(tha)], [g, g-70*np.cos(tha)], color=grey, lw=1, ls=(0, (4, 3)))
ax.text(rm+62*np.sin(tha)+3, g-62*np.cos(tha)+2, 'misses\nthe dome', fontsize=8.5, color=grey, va='center')
# angles
ang = np.linspace(-90, -90+np.degrees(th), 40); r0 = 18
ax.plot(r0*np.cos(np.radians(ang)), g+z_eff + r0*np.sin(np.radians(ang)), color=purple, lw=1.3)
ax.annotate(r'$\theta = 41.4^\circ$ (water)', xy=(8, g+z_eff-17), xytext=(60, 95), fontsize=9.5,
            arrowprops=dict(arrowstyle='-', color=grey, lw=0.6, ls=':'))
ax.annotate(r'$61.8^\circ$ in air', xy=(rmax+3, g-3), xytext=(65, 30), fontsize=9.5,
            arrowprops=dict(arrowstyle='-', color=grey, lw=0.6, ls=':'))
# dimensions
def vdim(x, y1, y2, lab, col=ink, side='right'):
    ax.annotate('', xy=(x, y1), xytext=(x, y2), arrowprops=dict(arrowstyle='<|-|>', color=col, lw=0.8, mutation_scale=7))
    ax.text(x + (4 if side == 'right' else -4), (y1+y2)/2, lab, va='center', fontsize=9,
            ha='left' if side == 'right' else 'right', color=col)
ax.plot([2, 195], [0, 0], color=grey, lw=0.5, ls=':')
vdim(185, -s, 0, '55.5 mm')
ax.plot([-75, -2], [g+z_eff, g+z_eff], color=cher, lw=0.5, ls=':')
vdim(-75, g, g+z_eff, rf'$z \approx {z_eff:.0f}$ mm', col=cher, side='left')
ax.annotate('', xy=(0, g+H+8), xytext=(a, g+H+8), arrowprops=dict(arrowstyle='|-|', color=ink, lw=0.8, mutation_scale=3))
ax.text(a+5, g+H+8, r'$r = 52.5$ mm (beaker)', va='center', fontsize=9)
ax.text(-6, -s-9, 'chord = 220 mm', fontsize=9, ha='right')
ax.annotate('2–3 mm air gap\n(no optical gel)', xy=(-30, 1.2), xytext=(-240, -20), fontsize=9,
            arrowprops=dict(arrowstyle='-', color=grey, lw=0.6))
ax.annotate('photocathode', xy=(-100, dome(-100)), xytext=(-240, -80), fontsize=9,
            arrowprops=dict(arrowstyle='-', color=grey, lw=0.6))
ax.text(-170, 80, 'water', fontsize=9, color='#3a6fa0')
ax.annotate('', xy=(-a+2, 80), xytext=(-140, 82), arrowprops=dict(arrowstyle='-', color=grey, lw=0.6))
ax.set_xlim(-245, 245); ax.set_ylim(-R-15, g+H+28); ax.set_aspect('equal'); ax.axis('off')
fig.patch.set_facecolor('white')
fig.savefig('Figures/dome_acceptance.pdf', bbox_inches='tight', facecolor='white')
fig.savefig('Figures/dome_acceptance_preview.png', dpi=220, bbox_inches='tight', facecolor='white')
print(f'theta_air={np.degrees(tha):.1f} rmax={rmax:.1f} z_eff={z_eff:.1f}')
