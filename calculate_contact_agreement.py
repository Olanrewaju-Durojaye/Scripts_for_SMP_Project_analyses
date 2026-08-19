#!/usr/bin/env python3
"""
calculate_contact_agreement.py

Compare protein-side (SrtA) peptide-contact residues between paired
BoltzGen and Boltz-2 complex PDB files.

Expected filenames:
    SMP01_BoltzGen.pdb
    SMP01_Boltz2.pdb
    ...

Dataset defaults:
    Chain A = SrtA receptor
    Chain B = peptide

A receptor residue is considered a contact if ANY receptor heavy atom is
within the specified cutoff of ANY peptide heavy atom.

Default direct-contact cutoff: 4.5 Angstrom.

Outputs:
    contact_agreement_results.csv
    <system>_contact_details.txt

Metrics:
    BoltzGen contacts
    Boltz-2 contacts
    Shared contacts
    Union contacts
    Jaccard similarity = shared / union
    BoltzGen contact recovery by Boltz-2 = shared / BoltzGen contacts
    Boltz-2 contact recovery by BoltzGen = shared / Boltz-2 contacts
"""

import argparse
import csv
import glob
import os
import sys
import numpy as np

try:
    from Bio.PDB import PDBParser
except ImportError:
    sys.exit(
        "ERROR: BioPython is required.\n"
        "Install with: conda install -c conda-forge biopython numpy"
    )


def parse_args():
    p = argparse.ArgumentParser(
        description="Calculate SrtA contact-residue agreement between BoltzGen and Boltz-2 complexes."
    )
    p.add_argument(
        "-d", "--directory", default=".",
        help="Directory containing *_BoltzGen.pdb and *_Boltz2.pdb files (default: .)"
    )
    p.add_argument(
        "--receptor-chain", default="A",
        help="SrtA/receptor chain ID (default: A)"
    )
    p.add_argument(
        "--peptide-chain", default="B",
        help="Peptide chain ID (default: B)"
    )
    p.add_argument(
        "--cutoff", type=float, default=4.5,
        help="Heavy-atom contact cutoff in Angstrom (default: 4.5)"
    )
    p.add_argument(
        "-o", "--output", default="contact_agreement_results.csv",
        help="Summary CSV filename (default: contact_agreement_results.csv)"
    )
    return p.parse_args()


def load_structure(path):
    parser = PDBParser(QUIET=True)
    return parser.get_structure(os.path.basename(path), path)


def get_chain(structure, chain_id):
    model = next(structure.get_models())
    if chain_id not in model:
        available = ", ".join(c.id for c in model.get_chains())
        raise ValueError(
            f"Chain {chain_id!r} not found in {structure.id}. "
            f"Available chains: {available}"
        )
    return model[chain_id]


def standard_residues(chain):
    return [r for r in chain.get_residues() if r.id[0] == " "]


def residue_key(residue):
    return (int(residue.id[1]), str(residue.id[2]).strip())


def residue_label(residue):
    icode = str(residue.id[2]).strip()
    return f"{residue.resname}{int(residue.id[1])}{icode}"


def heavy_atom_coords(residue):
    coords = []
    for atom in residue.get_atoms():
        element = (atom.element or "").strip().upper()
        name = atom.get_name().strip().upper()
        if element == "H" or name.startswith("H"):
            continue
        coords.append(atom.coord)
    if not coords:
        return np.empty((0, 3), dtype=float)
    return np.asarray(coords, dtype=float)


def receptor_contact_residues(receptor_chain, peptide_chain, cutoff):
    """
    Return dictionary:
        residue_key -> residue_label
    for receptor residues with any heavy atom <= cutoff from any peptide
    heavy atom.
    """
    peptide_arrays = []
    for residue in standard_residues(peptide_chain):
        xyz = heavy_atom_coords(residue)
        if len(xyz):
            peptide_arrays.append(xyz)

    if not peptide_arrays:
        raise ValueError("No peptide heavy atoms found.")

    peptide_xyz = np.vstack(peptide_arrays)
    cutoff2 = cutoff * cutoff
    contacts = {}

    for residue in standard_residues(receptor_chain):
        receptor_xyz = heavy_atom_coords(residue)
        if not len(receptor_xyz):
            continue

        # Pairwise squared distances; avoids scipy dependency.
        diff = receptor_xyz[:, None, :] - peptide_xyz[None, :, :]
        dist2 = np.sum(diff * diff, axis=2)

        if np.any(dist2 <= cutoff2):
            contacts[residue_key(residue)] = residue_label(residue)

    return contacts


def safe_fraction(numerator, denominator):
    if denominator == 0:
        return float("nan")
    return numerator / denominator


def fmt_pct(value):
    if np.isnan(value):
        return "NA"
    return f"{100.0 * value:.1f}%"


def fmt_float(value):
    if np.isnan(value):
        return "NA"
    return f"{value:.3f}"


def labels_for_keys(keys, primary, secondary=None):
    labels = []
    secondary = secondary or {}
    for key in sorted(keys):
        labels.append(primary.get(key, secondary.get(key, f"RES{key[0]}{key[1]}")))
    return labels


def main():
    args = parse_args()
    directory = os.path.abspath(args.directory)

    boltzgen_files = sorted(
        glob.glob(os.path.join(directory, "*_BoltzGen.pdb"))
    )

    if not boltzgen_files:
        sys.exit(f"ERROR: No *_BoltzGen.pdb files found in {directory}")

    print("\nBoltzGen vs Boltz-2 SrtA contact-residue agreement")
    print(f"Directory:       {directory}")
    print(f"Receptor chain:  {args.receptor_chain}")
    print(f"Peptide chain:   {args.peptide_chain}")
    print(f"Contact cutoff:  {args.cutoff:.2f} A (heavy atom - heavy atom)\n")

    header = (
        f"{'System':<10}"
        f"{'BG':>7}"
        f"{'B2':>7}"
        f"{'Shared':>9}"
        f"{'Union':>8}"
        f"{'Jaccard':>11}"
        f"{'BG recovery':>14}"
        f"{'B2 recovery':>14}"
    )
    print(header)
    print("-" * len(header))

    rows = []

    for bg_path in boltzgen_files:
        system = os.path.basename(bg_path).replace("_BoltzGen.pdb", "")
        b2_path = os.path.join(directory, f"{system}_Boltz2.pdb")

        if not os.path.isfile(b2_path):
            print(
                f"WARNING: {system}_Boltz2.pdb not found; skipping {system}.",
                file=sys.stderr
            )
            continue

        try:
            bg_structure = load_structure(bg_path)
            b2_structure = load_structure(b2_path)

            bg_receptor = get_chain(bg_structure, args.receptor_chain)
            bg_peptide = get_chain(bg_structure, args.peptide_chain)
            b2_receptor = get_chain(b2_structure, args.receptor_chain)
            b2_peptide = get_chain(b2_structure, args.peptide_chain)

            bg_contacts = receptor_contact_residues(
                bg_receptor, bg_peptide, args.cutoff
            )
            b2_contacts = receptor_contact_residues(
                b2_receptor, b2_peptide, args.cutoff
            )

            bg_keys = set(bg_contacts)
            b2_keys = set(b2_contacts)
            shared = bg_keys & b2_keys
            union = bg_keys | b2_keys
            bg_only = bg_keys - b2_keys
            b2_only = b2_keys - bg_keys

            jaccard = safe_fraction(len(shared), len(union))
            bg_recovery = safe_fraction(len(shared), len(bg_keys))
            b2_recovery = safe_fraction(len(shared), len(b2_keys))

            print(
                f"{system:<10}"
                f"{len(bg_keys):>7d}"
                f"{len(b2_keys):>7d}"
                f"{len(shared):>9d}"
                f"{len(union):>8d}"
                f"{fmt_float(jaccard):>11}"
                f"{fmt_pct(bg_recovery):>14}"
                f"{fmt_pct(b2_recovery):>14}"
            )

            rows.append({
                "System": system,
                "Contact_cutoff_A": f"{args.cutoff:.3f}",
                "BoltzGen_SrtA_contacts": len(bg_keys),
                "Boltz2_SrtA_contacts": len(b2_keys),
                "Shared_SrtA_contacts": len(shared),
                "Union_SrtA_contacts": len(union),
                "Jaccard_similarity": (
                    "" if np.isnan(jaccard) else f"{jaccard:.6f}"
                ),
                "BoltzGen_contact_recovery_by_Boltz2": (
                    "" if np.isnan(bg_recovery) else f"{bg_recovery:.6f}"
                ),
                "BoltzGen_contact_recovery_percent": (
                    "" if np.isnan(bg_recovery) else f"{100*bg_recovery:.2f}"
                ),
                "Boltz2_contact_recovery_by_BoltzGen": (
                    "" if np.isnan(b2_recovery) else f"{b2_recovery:.6f}"
                ),
                "Boltz2_contact_recovery_percent": (
                    "" if np.isnan(b2_recovery) else f"{100*b2_recovery:.2f}"
                ),
                "Shared_residues": " ".join(
                    labels_for_keys(shared, bg_contacts, b2_contacts)
                ),
                "BoltzGen_only_residues": " ".join(
                    labels_for_keys(bg_only, bg_contacts, b2_contacts)
                ),
                "Boltz2_only_residues": " ".join(
                    labels_for_keys(b2_only, b2_contacts, bg_contacts)
                ),
            })

            details_path = os.path.join(
                directory, f"{system}_contact_details.txt"
            )

            with open(details_path, "w") as fh:
                fh.write(f"System: {system}\n")
                fh.write(f"BoltzGen structure: {os.path.basename(bg_path)}\n")
                fh.write(f"Boltz-2 structure:  {os.path.basename(b2_path)}\n")
                fh.write(f"Receptor chain: {args.receptor_chain}\n")
                fh.write(f"Peptide chain:  {args.peptide_chain}\n")
                fh.write(
                    f"Direct-contact definition: any receptor heavy atom "
                    f"within {args.cutoff:.3f} A of any peptide heavy atom.\n\n"
                )

                fh.write("SUMMARY\n")
                fh.write(f"BoltzGen SrtA contacts: {len(bg_keys)}\n")
                fh.write(f"Boltz-2 SrtA contacts:  {len(b2_keys)}\n")
                fh.write(f"Shared SrtA contacts:   {len(shared)}\n")
                fh.write(f"Union SrtA contacts:    {len(union)}\n")
                fh.write(f"Jaccard similarity:     {fmt_float(jaccard)}\n")
                fh.write(
                    f"BoltzGen contact recovery by Boltz-2: "
                    f"{fmt_pct(bg_recovery)}\n"
                )
                fh.write(
                    f"Boltz-2 contact recovery by BoltzGen: "
                    f"{fmt_pct(b2_recovery)}\n\n"
                )

                fh.write("BOLTZGEN SrTA CONTACT RESIDUES\n")
                fh.write(" ".join(
                    labels_for_keys(bg_keys, bg_contacts)
                ) + "\n\n")

                fh.write("BOLTZ-2 SrTA CONTACT RESIDUES\n")
                fh.write(" ".join(
                    labels_for_keys(b2_keys, b2_contacts)
                ) + "\n\n")

                fh.write("SHARED SrTA CONTACT RESIDUES\n")
                fh.write(" ".join(
                    labels_for_keys(shared, bg_contacts, b2_contacts)
                ) + "\n\n")

                fh.write("BOLTZGEN-ONLY SrTA CONTACT RESIDUES\n")
                fh.write(" ".join(
                    labels_for_keys(bg_only, bg_contacts, b2_contacts)
                ) + "\n\n")

                fh.write("BOLTZ-2-ONLY SrTA CONTACT RESIDUES\n")
                fh.write(" ".join(
                    labels_for_keys(b2_only, b2_contacts, bg_contacts)
                ) + "\n")

        except Exception as exc:
            print(f"ERROR processing {system}: {exc}", file=sys.stderr)

    if not rows:
        sys.exit("\nERROR: No structure pairs were successfully processed.")

    output_path = args.output
    if not os.path.isabs(output_path):
        output_path = os.path.join(directory, output_path)

    fieldnames = list(rows[0].keys())
    with open(output_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    print(f"\nSummary written to: {output_path}")
    print("Per-system contact-detail files were also written.")
    print("\nFinished.\n")


if __name__ == "__main__":
    main()
