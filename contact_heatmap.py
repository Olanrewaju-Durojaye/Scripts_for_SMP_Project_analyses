#!/usr/bin/env python3

import MDAnalysis as mda
from MDAnalysis.analysis import distances
import numpy as np
import matplotlib.pyplot as plt

# ==========================================
# USER INPUT
# ==========================================

TOPOLOGY = "SMP103_solv_ions.gro"
TRAJECTORY = "SMP103.xtc"

PEPTIDE = "resid 207:219 and not name H*"

CATALYTIC = (
    list(range(90,95)) +
    [97] +
    list(range(102,109)) +
    list(range(114,121)) +
    list(range(162,165)) +
    [172] +
    list(range(180,185)) +
    list(range(187,190)) +
    list(range(191,196)) +
    [197,199]
)

CUTOFF = 4.5       # Angstrom

# ==========================================

u = mda.Universe(TOPOLOGY, TRAJECTORY)

nframes = len(u.trajectory)

STRIDE = max(1, nframes // 400)

print(f"Trajectory contains {nframes} frames")
print(f"Using STRIDE = {STRIDE}")

pep = u.select_atoms(PEPTIDE)

matrix = []

times = []

for ts in u.trajectory[::STRIDE]:

    times.append(ts.time/1000.0)

    row=[]

    for r in CATALYTIC:

        pocket = u.select_atoms(f"resid {r} and not name H*")

        if len(pocket) == 0:
           print(f"Warning: residue {r} not found.")
           row.append(np.nan)
           continue

        d = distances.distance_array(
            pep.positions,
            pocket.positions
        )

        row.append(d.min())

    matrix.append(row)

matrix = np.array(matrix).T

plt.figure(figsize=(10,10))

im = plt.imshow(
    matrix,
    aspect='auto',
    cmap='magma',
    origin='lower',
    vmin=2.5,
    vmax=10
)

plt.yticks(
    np.arange(len(CATALYTIC)),
    [str(r) for r in CATALYTIC],
    fontsize=7
)

tickpos=np.linspace(
    0,
    len(times)-1,
    6,
    dtype=int
)

ticklabels=np.round(
    np.linspace(
        times[0],
        times[-1],
        6
    )
).astype(int)

plt.xticks(
    tickpos,
    ticklabels
)

plt.xlabel("Time (ns)")

plt.ylabel("Catalytic pocket residues")

cbar=plt.colorbar(im)

cbar.set_label("Minimum heavy-atom distance (Å)")

plt.tight_layout()

plt.subplots_adjust(left=0.18)

plt.savefig(
    "ContactHeatmap.png",
    dpi=600
)

print("Finished.")
