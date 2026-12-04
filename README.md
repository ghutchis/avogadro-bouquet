# avogadro-bouquet

An Avogadro 2 plugin that runs a [Bouquet](https://github.com/ghutchis/bouquet)
conformer search on the active molecule and returns the lowest-energy conformer.

Bouquet explores the rotatable dihedral angles with Bayesian optimization,
evaluating each candidate with the chosen energy method. The search runs
asynchronously, so Avogadro stays responsive while it works and updates the
structure when it finishes.

## Options

- **Method** — energy and optimization method, used for both the energy
  surface and relaxation: `gfnff` (default), `gfn2`, `gfn0`, `mmff`, `uff`,
  `aimnet2`.
- **Steps** — number of optimization steps: `Auto` (default; scales with the
  number of rotatable dihedrals) or a fixed `25` / `50` / `100` / `200`.
- **Relax** — relax the non-dihedral degrees of freedom at each step
  (default: on).
- **Return ensemble** — return a Boltzmann ensemble of low-energy conformers,
  each tagged with its relative energy (kJ/mol) so Avogadro can plot the
  conformer energies, instead of only the single lowest-energy structure
  (default: off).

## Menu

Extensions → Bouquet → Conformer Search…

## Development

```sh
pixi install
# Smoke test from a saved Avogadro JSON payload:
pixi run python -m avogadro_bouquet conformer-search < sample.json
```

Bouquet is installed from its GitHub `main` branch. To test against a local
Bouquet checkout instead, put it ahead of the installed copy:

```sh
PYTHONPATH=../../bouquet pixi run python -m avogadro_bouquet conformer-search < sample.json
```

Run `pixi update bouquet-mol` to pick up new commits on Bouquet's `main`.

## Suggestions

Please submit suggestions, bugs, etc. on GitHub:
https://github.com/ghutchis/avogadro-bouquet/issues
