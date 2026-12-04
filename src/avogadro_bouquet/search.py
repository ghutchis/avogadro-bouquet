#  This source file is part of the Avogadro project
#  This source code is released under the 3-Clause BSD License, (see "LICENSE").
#  https://github.com/ghutchis/avogadro-bouquet/

"""Conformer search via Bouquet's Bayesian optimization over dihedral angles.

Receives an Avogadro molecule (3D, explicit hydrogens) as an SDF molblock, runs
Bouquet's `run_optimization`, and hands back either the single lowest-energy
conformer or, when the `ensemble` option is set, a Boltzmann ensemble of
low-energy conformers as a multi-conformer SDF (each tagged with its relative
energy). The single `method` choice drives both the energy and the optimizer
(relaxation) surfaces, which keeps the geometry self-consistent and avoids
Bouquet's energy/optimizer mismatch constraints.
"""

import tempfile
from datetime import datetime
from io import StringIO
from pathlib import Path

from rdkit import Chem
from rdkit.Geometry import Point3D

# Step presets exposed in the UI map onto Bouquet's auto budget or a fixed count.
# (run.py redirects native stdout to stderr process-wide, so xtb/GFN-FF banner
# and topology output never reach the plugin's JSON channel.)
_AUTO = "Auto"

# Bouquet reports ensemble energies relative to the lowest conformer in eV;
# Avogadro plots conformer energies in kJ/mol.
_EV_TO_KJ = 96.48533212


def _atoms_to_conformer(atoms, num_atoms):
    """Build an RDKit Conformer from an ASE Atoms object (matching atom order)."""
    conf = Chem.Conformer(num_atoms)
    for i, pos in enumerate(atoms.get_positions()):
        conf.SetAtomPosition(i, Point3D(float(pos[0]), float(pos[1]), float(pos[2])))
    return conf


def _single_conformer_sdf(mol, atoms):
    """Write the optimized coordinates back onto ``mol`` and return an SDF block."""
    conf = mol.GetConformer()
    for i, pos in enumerate(atoms.get_positions()):
        conf.SetAtomPosition(i, Point3D(float(pos[0]), float(pos[1]), float(pos[2])))
    return {"moleculeFormat": "sdf", "sdf": Chem.MolToMolBlock(mol)}


def _ensemble_sdf(mol, ensemble):
    """Return a multi-conformer SDF for a Bouquet ensemble.

    ``ensemble`` is a list of ``(ase_atoms, relative_energy_eV, weight)`` sorted
    lowest energy first. Each conformer is tagged with its relative ``<energy>``
    (kJ/mol) so Avogadro can plot the conformer energies.
    """
    out_mol = Chem.Mol(mol)
    out_mol.RemoveAllConformers()
    num_atoms = out_mol.GetNumAtoms()

    sio = StringIO()
    writer = Chem.SDWriter(sio)
    for member_atoms, rel_energy_ev, _weight in ensemble:
        cid = out_mol.AddConformer(_atoms_to_conformer(member_atoms, num_atoms),
                                   assignId=True)
        out_mol.SetDoubleProp("energy", rel_energy_ev * _EV_TO_KJ)
        writer.write(out_mol, confId=cid)
    writer.close()
    return {"moleculeFormat": "sdf", "sdf": sio.getvalue()}


def conformer_search(avo_input: dict) -> dict:
    """Run a Bouquet conformer search and return the best conformer(s) as SDF."""
    options = avo_input.get("options", {})
    method = options.get("method", "gfnff")
    relax = bool(options.get("relax", True))
    steps_choice = str(options.get("steps", _AUTO))
    ensemble_mode = bool(options.get("ensemble", False))

    # Parse the incoming structure, preserving atom order and explicit hydrogens
    # (Avogadro sends a fully built 3D molecule; do NOT AddHs -- that would break
    # the 1:1 atom mapping we rely on to write coordinates back).
    mol = Chem.MolFromMolBlock(avo_input["sdf"], removeHs=False, sanitize=True)
    if mol is None:
        mol = Chem.MolFromMolBlock(avo_input["sdf"], removeHs=False, sanitize=False)
        if mol is not None:
            try:
                Chem.SanitizeMol(mol)
            except Exception:
                pass
    if mol is None or mol.GetNumConformers() == 0:
        return {}

    # Bouquet imports are deferred so a plain `--help`/dispatch stays light.
    from bouquet.calculator import CalculatorFactory
    from bouquet.config import Configuration
    from bouquet.setup import detect_dihedrals, mol_to_ase_atoms
    from bouquet.solver import run_optimization

    atoms = mol_to_ase_atoms(mol)
    dihedrals = detect_dihedrals(mol)
    charge = Chem.GetFormalCharge(mol)

    # No rotatable bonds -> nothing to search; return the structure unchanged.
    if len(dihedrals) == 0:
        if ensemble_mode:
            return _ensemble_sdf(mol, [(atoms, 0.0, 1.0)])
        return {"moleculeFormat": "sdf", "sdf": Chem.MolToMolBlock(mol)}

    # Resolve the step budget. "Auto" defers to Bouquet's dihedral-count tiers;
    # a numeric preset is used as a fixed BO step count.
    auto_steps = steps_choice == _AUTO
    num_steps = 32 if auto_steps else int(steps_choice)
    config = Configuration(
        input_file=Path("avogadro.sdf"),  # placeholder; only used for naming
        energy_method=method,
        optimizer_method=method,
        num_steps=num_steps,
        auto_steps=auto_steps,
        relax=relax,
    )
    config.charge = charge
    init_steps = config.resolve_init_steps(len(dihedrals))
    n_steps = config.compute_auto_steps(len(dihedrals), init_steps)

    seed = datetime.now().microsecond

    # Bouquet logs intermediate structures to out_dir; use a throwaway temp dir
    # so we don't litter the user's working directory.
    with tempfile.TemporaryDirectory() as tmp:
        # Same method for energy and relaxation -> a single, self-consistent surface.
        calc = CalculatorFactory.create(method, mol=mol, charge=charge)
        relax_calc = CalculatorFactory.create(method, mol=mol, charge=charge)
        result = run_optimization(
            atoms,
            dihedrals,
            n_steps,
            calc,
            relax_calc,
            init_steps,
            Path(tmp),
            relax=relax,
            seed=seed,
            return_ensemble=ensemble_mode,
        )

    # In ensemble mode Bouquet returns (best_atoms, ensemble); otherwise it
    # returns just the best Atoms. Atom order is preserved through
    # mol_to_ase_atoms, so coordinates map 1:1 back onto the RDKit mol.
    if ensemble_mode:
        _best, ensemble = result
        if ensemble:
            return _ensemble_sdf(mol, ensemble)
        return _single_conformer_sdf(mol, _best)

    return _single_conformer_sdf(mol, result)
