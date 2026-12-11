# Scripts for SMP Project Analyses

This repository contains Python and Bash scripts used for structural,
molecular-dynamics, cross-predictor, and enhanced-sampling analyses associated
with the computational engineering of de novo head-to-tail macrocyclic peptide
binders targeting Staphylococcus aureus Sortase A (SrtA).

The scripts support analyses performed for the prioritized SrtA macrocyclic peptide
complexes, including SMP01, SMP41, SMP103, and, where applicable, SMP104.

## Repository contents

### 1. calculate_iRMSD.py

Performs quantitative cross-predictor comparison of BoltzGen-generated
peptide-SrtA complexes with independently predicted Boltz-2 complexes.

The analysis first aligns the SrtA receptor structures and subsequently evaluates
the peptide orientation without independently superimposing the peptide.

Reported metrics include:

- SrtA backbone RMSD
- peptide backbone RMSD after SrtA alignment
- interface RMSD (iRMSD)

Default assumptions:

- Chain A = SrtA
- Chain B = macrocyclic peptide
- interface cutoff = 10 Å

Expected input filenames follow the format:

```text
SMP01_BoltzGen.pdb
SMP01_Boltz2.pdb

SMP41_BoltzGen.pdb
SMP41_Boltz2.pdb
```

etc.

Example:

```bash
python calculate_iRMSD.py \
    -d . \
    --receptor-chain A \
    --peptide-chain B \
    --cutoff 10 \
    -o iRMSD_results.csv
```

Output:

```text
iRMSD_results.csv
```


### 2. calculate_contact_agreement.py

Quantifies conservation of SrtA contact residues between BoltzGen-generated
complexes and independent Boltz-2 complex predictions.

An SrtA residue is considered to contact the peptide when any receptor heavy atom
lies within the specified distance cutoff of any peptide heavy atom.

Default contact cutoff:

```text
4.5 Å
```

Reported quantities include:

- number of BoltzGen SrtA contact residues
- number of Boltz-2 SrtA contact residues
- number of shared contact residues
- union of contact residues
- Jaccard similarity
- BoltzGen contact recovery by Boltz-2
- Boltz-2 contact recovery by BoltzGen

Example:

```bash
python calculate_contact_agreement.py \
    -d . \
    --receptor-chain A \
    --peptide-chain B \
    --cutoff 4.5 \
    -o contact_agreement_results.csv
```

Outputs:

```text
contact_agreement_results.csv
<system>_contact_details.txt
```


### 3. contact_heatmap.py

Calculates the minimum heavy-atom distance between a macrocyclic peptide and
individual residues defining the SrtA substrate-recognition/catalytic-pocket region
throughout a molecular-dynamics trajectory.

The analyzed SrtA residue set comprises:

90-94, 97, 102-108, 114-120, 162-164, 172, 180-184, 187-189,
191-195, 197, and 199.

His120 is included in the occupancy-analysis residue set because of its
established catalytic role in SrtA.

The script dynamically determines the trajectory stride to generate approximately
400 temporal samples for visualization.

The current script contains system-specific input definitions:

```text
TOPOLOGY = "SMP103_solv_ions.gro"
TRAJECTORY = "SMP103.xtc"
PEPTIDE = "resid 207:219 and not name H*"
```

These values should be modified when analyzing another peptide complex.

Direct peptide-pocket proximity is represented as the minimum heavy-atom distance
in Å for each SrtA residue over simulation time.

Run with:

```bash
python contact_heatmap.py
```

Output:

```text
ContactHeatmap.png
```


### 4. contact_occupancy.py

Quantifies residue-level contact occupancy between a macrocyclic peptide and
the predefined SrtA substrate-recognition/active-site region throughout a
molecular-dynamics trajectory.

For each analyzed SrtA residue, the script calculates the minimum heavy-atom
distance to the peptide at every sampled trajectory frame. A residue is
considered to be in contact with the peptide when the minimum heavy-atom
distance is less than or equal to 4.5 Å.

Contact occupancy is calculated as:

```text
Contact occupancy (%) =
(number of analyzed frames satisfying the 4.5 Å contact criterion /
 total number of analyzed frames) × 100
```

The analyzed SrtA substrate-recognition/active-site residue set comprises:

90-94, 97, 102-108, 114-120, 162-164, 172, 180-184, 187-189,
191-195, 197, and 199.

His120 is included in the occupancy-analysis residue set because of its
established catalytic role in SrtA.

The script dynamically determines the trajectory stride to analyze
approximately 400 frames, consistent with the temporal sampling used for
the residue-level contact heat maps.

The repository version is configured for the SrtA-SMP103 complex:

```text
TOPOLOGY = "SMP103_solv_ions.gro"
TRAJECTORY = "SMP103.xtc"
PEPTIDE = "resid 207:219 and not name H*"
```

For analysis of the other prioritized complexes, the topology, trajectory,
and peptide residue selection should be modified accordingly:

```text
SMP01: resid 207:218
SMP41: resid 207:219
SMP103: resid 207:219
```

Run with:

```bash
python contact_occupancy.py
```

Output:

```text
contact_occupancy.csv
```

The output CSV reports, for every analyzed SrtA residue:

- number of sampled frames in contact with the peptide
- total number of analyzed frames
- contact occupancy (%)
- mean minimum peptide-residue heavy-atom distance (Å)
- minimum peptide-residue heavy-atom distance observed (Å)

For the associated study, the analysis was performed independently for
each of the three 2-μs molecular-dynamics replicas of SMP01, SMP41, and
SMP103. Replica-specific contact occupancies were subsequently combined
to calculate the mean ± standard deviation across the three independent
replicas for each SrtA residue.


### 5. plot_bootstrap_mean.py

Post-processes replicated umbrella-sampling potential-of-mean-force (PMF)
calculations and corresponding WHAM bootstrap results.

The script:

1. reads PMF profiles from all replicas;
2. reads the corresponding WHAM bootstrap files;
3. calculates the mean PMF profile;
4. propagates bootstrap uncertainty across replicas;
5. generates a publication-quality PMF figure;
6. writes a Grace-compatible XVG file; and
7. reports the maximum mean-PMF free-energy rise and its associated
   bootstrap uncertainty.
Expected directory structure:

```text
.
├── plot_bootstrap_mean.py
├── PMFs/
│   ├── replica1.xvg
│   ├── replica2.xvg
│   └── replica3.xvg
└── Bootstraps/
    ├── replica1.xvg
    ├── replica2.xvg
    └── replica3.xvg
```

Run with:

```bash
python plot_bootstrap_mean.py
```

Outputs:

```text
PMF_bootstrap_mean.png
PMF_bootstrap_mean.xvg
PMF_bootstrap_summary.dat
```


### 6. block_convergence.sh

Performs accumulated-sampling convergence analysis of umbrella-sampling
potential-of-mean-force (PMF) calculations.

The script reconstructs the PMF using progressively increasing amounts of
production sampling from every successfully completed umbrella window:

```text
2 ns
4 ns
6 ns
8 ns
10 ns
```

This analysis allows assessment of how the reconstructed PMF evolves as
additional sampling is accumulated within each umbrella window.

The script automatically extracts the replica-specific WHAM reference
position (-zprof0) from the final CHAPERONg-generated PMF file:

```text
Data_Analysis_PMF/PMF_profile_XminYminAdjusted.xvg
```

This ensures that all accumulated-sampling PMFs generated for a given replica
use the same WHAM reference position as the corresponding final 10-ns PMF.

Required input files:

```text
tpr_files.dat
pullf_files.dat
Data_Analysis_PMF/PMF_profile_XminYminAdjusted.xvg
```

The tpr_files.dat and pullf_files.dat lists should contain only the
successfully completed umbrella-sampling windows included in the final WHAM
analysis.

For each sampling interval, truncated copies of the umbrella pull-force files
are generated without modifying the original simulation files. GROMACS WHAM
is then used to reconstruct the corresponding PMF.

Run with:

```bash
chmod +x block_convergence.sh
./block_convergence.sh
```

Output directory:

```text
Block_Convergence/
```

Principal outputs:

```text
Block_Convergence/2ns/PMF_2ns.xvg
Block_Convergence/4ns/PMF_4ns.xvg
Block_Convergence/6ns/PMF_6ns.xvg
Block_Convergence/8ns/PMF_8ns.xvg
Block_Convergence/10ns/PMF_10ns.xvg
Block_Convergence/block_convergence_summary.dat
```

The block_convergence_summary.dat file reports, for each accumulated sampling
interval:

- PMF minimum (kcal mol^-1)
- PMF maximum (kcal mol^-1)
- PMF free-energy rise (kcal mol^-1)

For the associated study, the analysis was performed independently for all
three SrtA-SMP103 enhanced-sampling replicas. The resulting 2-, 4-, 6-, 8-,
and 10-ns/window PMFs were used to assess stabilization of the replicated
energetic estimate with increasing accumulated sampling.

Requirements:

```text
GROMACS
Bash
awk
sed
grep
```

The script does not modify or delete the original umbrella-sampling files.

## Software requirements

The scripts were developed for Python 3.

Required Python packages include:

```text
numpy
biopython
MDAnalysis
matplotlib
```

Packages can be installed, for example, using Conda:

```bash
conda install -c conda-forge numpy biopython mdanalysis matplotlib
```


## Analysis conventions

### Cross-predictor structural comparison

For the BoltzGen/Boltz-2 comparisons:

- Chain A corresponds to SrtA.
- Chain B corresponds to the macrocyclic peptide.
- Boltz-2 structures are compared with the corresponding BoltzGen-generated
  structures.
- Peptide RMSD is evaluated after receptor alignment without independently
  fitting the peptide.
- Direct SrtA-peptide contact agreement uses a 4.5 Å heavy-atom cutoff.


### Molecular-dynamics contact analysis

The contact heatmap reports minimum heavy-atom distances between the peptide
and individual residues defining the SrtA substrate-recognition/catalytic-pocket
region.

Trajectory time is reported in nanoseconds.


### Umbrella-sampling analysis

Replicated PMF profiles are reconstructed independently across enhanced-
sampling calculations and subsequently averaged across replicas.

WHAM bootstrap estimates are propagated to quantify uncertainty associated
with the averaged PMF profile.

Accumulated-sampling convergence is evaluated independently for each replica
by reconstructing PMFs using 2, 4, 6, 8, and 10 ns of production sampling
from every successfully completed umbrella window.

Replica-specific PMF-derived binding-direction free-energy estimates are
reported using the convention:

```text
dG_PMF = G_min - G_max
```

whereas the corresponding positive magnitude represents the PMF free-energy
rise along the sampled dissociation coordinate. These quantities describe the
energetic separation along the defined one-dimensional reaction coordinate
and should not be interpreted as absolute standard-state binding free
energies.

PMF values are reported in kcal mol^-1 and the reaction coordinate in nm.


## Reproducibility

These scripts are provided to support reproducibility of the computational analyses
reported in the associated SrtA macrocyclic peptide engineering study.


## Citation

If using these scripts or the associated trajectory data, please cite the publication and, where applicable, the Zenodo dataset.

**Publication citation:**

Durojaye, O. A., Baammi, S., Moussaoui, M., EL-HADAD, S., Alimoussa, L., Benhida, R., & Daoud, R. (2026). SMP103: a de novo-engineered macrocyclic peptide binder candidate targeting the virulence-associated transpeptidase Sortase A. *Results in Engineering*, 113447.

[Read the published article on ScienceDirect](https://www.sciencedirect.com/science/article/pii/S2590123026044580)

**Zenodo dataset citation:**

Durojaye, O. A., Baammi, S., Moussaoui, M., EL HADAD, S., Alimoussa, L., Benhida, R., & Daoud, R. (2026). Replicated 2-μs molecular dynamics trajectory and simulation data for de novo macrocyclic peptide-Sortase A complexes [Dataset]. Zenodo.

DOI: [10.5281/zenodo.21888186](https://doi.org/10.5281/zenodo.21888186)
