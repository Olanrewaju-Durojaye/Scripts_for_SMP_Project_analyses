#!/usr/bin/env python3

import MDAnalysis as mda
from MDAnalysis.analysis import distances
import numpy as np
import csv

# ============================================================
# USER INPUT
# ============================================================

TOPOLOGY = "SMP103_solv_ions.gro"
TRAJECTORY = "SMP103.xtc"

# Change according to peptide:
# SMP01 = resid 207:218
# SMP41 = resid 207:219
# SMP103 = resid 207:219

PEPTIDE = "resid 207:219 and not name H*"

# SrtA substrate-recognition / active-site residue set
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

# Heavy-atom contact criterion
CUTOFF = 4.5  # Angstrom

# Analyze approximately 400 frames, consistent with heatmap analysis
TARGET_FRAMES = 400

OUTPUT = "contact_occupancy.csv"

# ============================================================
# LOAD SYSTEM
# ============================================================

u = mda.Universe(TOPOLOGY, TRAJECTORY)

nframes = len(u.trajectory)

STRIDE = max(1, nframes // TARGET_FRAMES)

print(f"Trajectory contains {nframes} frames")
print(f"Using STRIDE = {STRIDE}")
print(f"Contact cutoff = {CUTOFF} Å")

pep = u.select_atoms(PEPTIDE)

if len(pep) == 0:
    raise RuntimeError("Peptide selection is empty.")

# ============================================================
# CONTACT COUNTERS
# ============================================================

contact_counts = {r: 0 for r in CATALYTIC}
minimum_distances = {r: [] for r in CATALYTIC}

frames_analyzed = 0

# ============================================================
# TRAJECTORY ANALYSIS
# ============================================================

for ts in u.trajectory[::STRIDE]:

    frames_analyzed += 1

    for r in CATALYTIC:

        pocket = u.select_atoms(
            f"resid {r} and not name H*"
        )

        if len(pocket) == 0:
            continue

        d = distances.distance_array(
            pep.positions,
            pocket.positions
        )

        min_distance = d.min()

        minimum_distances[r].append(min_distance)

        if min_distance <= CUTOFF:
            contact_counts[r] += 1

# ============================================================
# CALCULATE OCCUPANCY
# ============================================================

results = []

for r in CATALYTIC:

    n = len(minimum_distances[r])

    if n == 0:
        occupancy = np.nan
        mean_distance = np.nan
        minimum_distance = np.nan
    else:
        occupancy = (
            contact_counts[r] / n
        ) * 100.0

        mean_distance = np.mean(
            minimum_distances[r]
        )

        minimum_distance = np.min(
            minimum_distances[r]
        )

    results.append(
        [
            r,
            contact_counts[r],
            n,
            occupancy,
            mean_distance,
            minimum_distance
        ]
    )

# ============================================================
# WRITE CSV
# ============================================================

with open(OUTPUT, "w", newline="") as f:

    writer = csv.writer(f)

    writer.writerow(
        [
            "SrtA_residue",
            "Contact_frames",
            "Frames_analyzed",
            "Contact_occupancy_percent",
            "Mean_minimum_distance_A",
            "Minimum_distance_A"
        ]
    )

    writer.writerows(results)

# ============================================================
# TERMINAL OUTPUT
# ============================================================

print()
print(
    f"{'Residue':<10}"
    f"{'Contact frames':>16}"
    f"{'Total frames':>15}"
    f"{'Occupancy (%)':>17}"
)

print("-" * 58)

for row in results:

    r, nc, nt, occ, mean_d, min_d = row

    print(
        f"{r:<10}"
        f"{nc:>16}"
        f"{nt:>15}"
        f"{occ:>17.2f}"
    )

print()
print(f"Frames analyzed: {frames_analyzed}")
print(f"Written: {OUTPUT}")
print("Finished.")
