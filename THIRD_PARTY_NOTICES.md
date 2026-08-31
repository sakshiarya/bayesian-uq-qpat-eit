# Third-party software notices

This repository contains third-party EIT solver code used as deterministic reconstruction software in the numerical experiments. The Bayesian methodology and experiment-specific scripts associated with the accompanying paper are separate from these solver implementations.

## OOEIT

The directory `EIT/OOEIT/OOEIT-main/` contains **OOEIT (Object Oriented Electrical Impedance Tomography)** by Petri Kuusela and Marko Vauhkonen.

OOEIT is distributed under the **GNU General Public License, version 3 (GPL-3.0)**. The original `LICENSE` and `README.md` supplied with OOEIT are retained in that directory and should remain with redistributed copies.

Recommended citation:

> P. Kuusela and M. Vauhkonen, “OOEIT: An open source object oriented electrical impedance tomography software package,” *Applied Mathematics for Modern Challenges*, 2(2), 243–261, 2024. DOI: 10.3934/ammc.2024010.

Original project: https://github.com/PetriKuusela/OOEIT

## Continuum D-bar EIT code

The directory `EIT/Dbar_continuum/` contains continuum D-bar EIT routines used for the D-bar reconstruction experiments. Source-file headers attribute these routines primarily to **Samuli Siltanen**, with some routines also attributed to **Janne P. Tamminen**. The included `README.rtf` points to the Finnish Inverse Problems Society (FIPS) tutorial:

https://fips.fi/blog/the-d-bar-method-for-electrical-impedance-tomography-simulated-data/

The tutorial describes the sequence of MATLAB routines used to simulate EIT data and reconstruct conductivity using the two-dimensional D-bar method.

### Licensing note

The copy of the D-bar source code supplied with this project does not contain a standalone license file identifying redistribution terms. Therefore, **do not assume that the D-bar source files are covered by the license chosen for the authors' own code**. Before making a public repository that redistributes these files, the repository authors should confirm the applicable redistribution/license terms with the original source or authors. If redistribution is not explicitly permitted, a safer public-release structure is to omit the D-bar solver files and provide installation/download instructions instead.

## Repository-level licensing

Because this repository bundles code with different provenance, a single repository-level license should not be stated to cover all files unless compatibility and redistribution rights have been verified. Any license added for the paper authors' original scripts should explicitly exclude third-party solver directories and defer to their respective licenses/notices.
