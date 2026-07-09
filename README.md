# Molecular-DVR

Mathematica package for solving the Schrödinger equation for a diatomic molecule with an option to include nonadiabatic mass corrections.

## Usage instructions

The script is run with the `DVR` function or the `DVRuncertainties` function which automatically propagates the PEC uncertainties to the rovibrational spectrum. Their input structure is very similar:

- `workDir` --- the head directory in which the results will be saved.
- `curveFile` --- absolute path to the file with the potential energy curve (CSV format with the one-line header, distance in Bohr in the first column and interaction energy in cm<sup>-1</sup> in the second column; use `;` as delimeter; optionally uncertainties should be provided in the third column).
- `m1`, `m2` --- masses of two atoms in atomic units.
- `molecule` --- molecule name (ex. "BaH+") used to extract the asymptotic multipole potential from the `MolecularConstants.wl` module.
- `jmax` --- unused, left for compatibility.
- `maxRange` --- distance after which to switch the potential to the asymptotic multipole expansion.
- `rotgFile` --- file with the nonadiabatic rotational g-factors with a similar structure as the `curveFile` but columns split with spaces.
- `vibgFile` --- file with the raw nonadiabatic vibrational g-factors with a similar structure as the `curveFile` but columns split with spaces. The columns should be of format `<1,1>`, `<1,2>`, `<2,1>`, `<2,2>`, where `<i,j>` is the vibrational nonadiabatic coupling between atoms `i` and `j` extracted from Dalton calculations.

The spectrum and other calculated properties will be saved in `final-curves` folder in `workDir`.

## `MolecularConstants.wl` module

This is a helper module required to make `DVR.wl` work. It holds useful physical constants and multipole expansion coefficients of the interaction potential.

## Notes

The importing of nonadiabatic mass corrections from the g-factor files is not implemented in this version, however it is fairly straightforward in implementation.
