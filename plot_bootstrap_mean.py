#!/usr/bin/env python3

##############################################################################
#
# plot_bootstrap_mean.py
#
# CHAPERONg umbrella sampling post-processing
#
# Automatically:
#
# 1. Reads all PMF replicas
# 2. Reads all WHAM bootstrap files
# 3. Calculates mean PMF
# 4. Propagates bootstrap uncertainty
# 5. Generates publication-quality figure
# 6. Writes Grace-compatible XVG
# 7. Writes PMF summary
#
##############################################################################

import os
import glob
import numpy as np
import matplotlib.pyplot as plt

##############################################################################

PMF_DIR = "PMFs"
BOOT_DIR = "Bootstraps"

##############################################################################

pmf_files = sorted(glob.glob(os.path.join(PMF_DIR, "*.xvg")))
boot_files = sorted(glob.glob(os.path.join(BOOT_DIR, "*.xvg")))

if len(pmf_files) == 0:
    raise RuntimeError("No PMF files found.")

if len(pmf_files) != len(boot_files):
    raise RuntimeError(
        "Different number of PMF and bootstrap files."
    )

nrep = len(pmf_files)

print()
print("Detected replicas :", nrep)
print()

##############################################################################

def read_xvg(filename):

    data = []

    with open(filename) as f:

        for line in f:

            if line.startswith("#"):
                continue

            if line.startswith("@"):
                continue

            if line.strip() == "&":
                break

            s = line.split()

            if len(s) < 2:
                continue

            data.append([float(x) for x in s])

    return np.array(data)

##############################################################################

pmfs = []
boot_sd = []

for p,b in zip(pmf_files,boot_files):

    pmf = read_xvg(p)

    boot = read_xvg(b)

    pmfs.append(pmf[:,1])

    #
    # bootstrap_results.xvg
    #
    # col0 = reaction coordinate
    # col1 = mean profile
    # col2 = bootstrap SD
    #

    if boot.shape[1] < 3:
        raise RuntimeError(
            f"{b} does not contain bootstrap SD."
        )

    boot_sd.append(boot[:,2])

x = pmf[:,0]

pmfs = np.array(pmfs)

boot_sd = np.array(boot_sd)

##############################################################################
#
# Mean PMF
#
##############################################################################

mean_pmf = np.mean(pmfs,axis=0)

##############################################################################
#
# Propagate uncertainty
#
##############################################################################

sigma = np.sqrt(
    np.sum(boot_sd**2,axis=0)
)/nrep

##############################################################################
#
# Figure
#
##############################################################################

colors = [
    "#4E79A7",
    "#F28E2B",
    "#59A14F",
    "#E15759",
    "#76B7B2",
    "#EDC948"
]

plt.figure(figsize=(7,5))

for i in range(nrep):

    plt.plot(
        x,
        pmfs[i],
        lw=1.2,
        color=colors[i%len(colors)],
        alpha=0.85,
        label=f"Replica {i+1}"
    )

plt.fill_between(
    x,
    mean_pmf-sigma,
    mean_pmf+sigma,
    color="gray",
    alpha=0.30,
    label="Bootstrap uncertainty"
)

plt.plot(
    x,
    mean_pmf,
    color="black",
    lw=2.5,
    label="Mean"
)

plt.xlabel(r"$\xi$ (nm)")

plt.ylabel(r"$\Delta G$ (kcal mol$^{-1}$)")

plt.legend(frameon=False)

plt.tight_layout()

plt.savefig(
    "PMF_bootstrap_mean.png",
    dpi=600
)

##############################################################################
#
# XVG
#
##############################################################################

with open("PMF_bootstrap_mean.xvg","w") as f:

    f.write('@    title "Average PMF with Bootstrap Uncertainty"\n')

    f.write('@    xaxis label "Reaction Coordinate (nm)"\n')

    f.write('@    yaxis label "Free Energy (kcal/mol)"\n')

    f.write('@TYPE xy\n')

    f.write('@ s0 legend "Mean PMF"\n')

    f.write('@ s1 legend "Upper CI"\n')

    f.write('@ s2 legend "Lower CI"\n')

    #
    # Mean
    #

    for xx,yy in zip(x,mean_pmf):

        f.write(f"{xx:.6f}\t{yy:.6f}\n")

    f.write("&\n")

    #
    # Upper
    #

    for xx,yy in zip(x,mean_pmf+sigma):

        f.write(f"{xx:.6f}\t{yy:.6f}\n")

    f.write("&\n")

    #
    # Lower
    #

    for xx,yy in zip(x,mean_pmf-sigma):

        f.write(f"{xx:.6f}\t{yy:.6f}\n")

##############################################################################
#
# Summary
#
##############################################################################

imax = np.argmax(mean_pmf)

with open("PMF_bootstrap_summary.dat","w") as f:

    f.write(f"Replicas\t{nrep}\n")

    f.write(
        f"Maximum barrier (kcal/mol)\t{mean_pmf[imax]:.3f}\n"
    )

    f.write(
        f"Reaction coordinate (nm)\t{x[imax]:.3f}\n"
    )

    f.write(
        f"Bootstrap uncertainty (kcal/mol)\t±{sigma[imax]:.3f}\n"
    )

print("------------------------------------------")
print("Analysis complete")
print("------------------------------------------")
print("PMF_bootstrap_mean.png")
print("PMF_bootstrap_mean.xvg")
print("PMF_bootstrap_summary.dat")
print("------------------------------------------")
