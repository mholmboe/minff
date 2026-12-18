
# MINFF: A New Forcefield for Molecular Simulations of Minerals

**MINFF** is a molecular dynamics (MD) forcefield designed for Si, Al, Fe, Mg, Ca, Ti, Li, F containing oxides and hydroxides, including hydrated clay minerals and zeolites. MINFF incorporates angle terms in addition to Lennard-Jones and Coulombic terms to maintain accurate coordination environments and unit cell metrics, and introduces new atomtypes enabling the simulation of a wide range of minerals. The accuracy of MINFF compared to CLAYFF and INTERFACE for selected minerals regarding unit cell metrics, neighbour distances and angles, can be found in the MINFF_v1.xls file. MINFF is described in [Holmboe, Lavauzelle and Swai, *MINFF: A Family of Classical Force Fields for Minerals with Tunable Angle Terms*, arXiv:2610.18220](https://doi.org/10.48550/arXiv.2610.18220); please cite it if you use MINFF.

MINFF actually contains several versions of forcefield parameters, including both a **general** version(s) meant to work for many different minerals, as well as a **tailor-made** and mineral specific version(s), having Lennard-Jones parameters optimized for over 30 specific minerals. Furthermore, each general and tailor-made version is available in four different subsets, each having Lennard-Jones parameters optimized using four different angle force constants: **0, 250, 500, and 1500 kJ/mol/rad²**. MINFF test cases for hydrated montmorillonite using the general and tailored MINFF parameters (angle force constant 500 kJ/mol/rad²) can be found in the [**example cases of the atom**](https://github.com/mholmboe/atom/tree/master/ATOM_scripts_lecture/MINFF) library. An online Python server also exists to analyze and setup topology files at [**www.atomipy.io**](https://www.atomipy.io).

## Implementation

The forcefield, its parameterisation and its validation are described in the preprint [arXiv:2610.18220](https://doi.org/10.48550/arXiv.2610.18220). MINFF has mainly been tested with Gromacs, but a few tests have also been done with LAMMPS and NAMD. MINFF atomtype assignment is implemented in [**MATLAB**](https://www.mathworks.com) and recent releases of [**OCTAVE**](https://octave.org) via the [**atom**](https://github.com/mholmboe/atom) library also available via this GitHub repository, which comes with HTML documentation and general examples. The [**atom**](https://github.com/mholmboe/atom) library has MATLAB/Octave functions that can write topology files (write_minff_itp, write_minff_lmp, write_minff_psf). Alternatively, a lightweight version also exists in Python called [**atomipy**](https://github.com/mholmboe/atomipy), which also has its own online server at [**www.atomipy.io**](https://www.atomipy.io). The latter can generate generic Gromacs (.itp), NAMD (.psf) and LAMMPS (.data) topology files according to MINFF as well as CLAYFF (Cygan, Liang & Kalinichev. Molecular Models of Hydroxide, Oxyhydroxide, and Clay Phases and the Development of a General Force Field. *J. Phys. Chem. B* **2004**, *108*, 1255-1266). Gromacs topology files for MINFF structures can also be generated via a patched Gromacs x2top tool using .n2t files for pre-determined atomtype and charge assignment. Note however that using the atom MATLAB or atomipy Python pipelines are recommended since they use more dynamic/adaptive atomtype and charge assignment, especially for structures with charge defects/isomorphic substitution sites. Still, x2top might work well for simple oxides/hydroxides (and its fast) as long as you use proper .n2t files, which can be generated manually or with functions in the [**atom**](https://github.com/mholmboe/atom) and the [**atomipy**](https://github.com/mholmboe/atomipy). To read more, see the hacked [**Gromacs x2top tool**](https://github.com/mholmboe/minff/tree/main/x2top_hack).

The MINFF forcefield parameters can be found in the MINFF_v1.xls file, as well as in the
[**min.ff**](https://github.com/mholmboe/minff/tree/main/min.ff) folder. Since v1.0 all four angle force
constants live in one file per parameter set, selected at run time with preprocessor flags rather than by
picking a file:

| Parameter set | Include in your topology | `define` line in the .mdp |
|---|---|---|
| General, GMINFF | `min.ff/forcefield.itp` (or the identical `forcefield_gminff.itp`) | `-DMINFF_k500` |
| Tailored, TMINFF | `min.ff/forcefield_tminff.itp` | `-DMontmorillonite -DMINFF_k500` |

`MINFF_k0`, `MINFF_k250`, `MINFF_k500` and `MINFF_k1500` pick the O-M-O angle force constant. For the
tailored sets the mineral name is a second, independent flag and both are required. The general sets need
no set keyword; including the general `forcefield.itp` is what selects them. The former
`ffnonbonded_(g/t)minff_k{value}.itp` files and the combined `-DGMINFF_k500` and `-DMontmorillonite_k500`
flags were removed in v1.0.

The `KANGLE` value defined in your topology must match the chosen flag, since the mineral `.itp` files
carry `KANGLE` symbolically on every angle line.

Each tailored mineral block holds two Lennard-Jones variants. The active lines are **TMINFF-M**, where only
the metal sites were optimized and all oxygen atomtypes take the OPC3 water model values. Below them,
commented out with a `;`, is **TMINFF-M-O**, where the oxygen parameters were optimized in a second step
with the metal parameters held fixed. The M-O set is not necessarily better than the M set; to use it,
uncomment those lines and comment out the corresponding active ones. The general sets use the OPC3 oxygen
parameters throughout. 

The MINFF atomtype assignment uses a nearest-neighbour algorithm to determine the atomtypes/names, and sets the (Al, Si, Mg, Fe, Ca, Ti, Li, F) corresponding partial charges. Note that the listed charges for the oxygen atomtypes in these files are just dummy examples. The actual oxygen charges are computed specifically for each mineral/system by the [**atom**](https://github.com/mholmboe/atom) or the [**atomipy**](https://github.com/mholmboe/atomipy) libraries using the charge smearing equation from Lammers et al 2017 (doi:10.1016/j.jcis.2016.11.084), during the atomtype assignment (see example below). This allows for generating custom oxygen sites resulting from for instance isomorphic substitution and or terminating edge-groups in clays. Note that as of MINFF v1.0, new L-J parameters have been derived for Fe2+ and Fe3+ having higher charges (+1.184 and +1.500, respectively) than in prior versions of MINFF.

Note also that MINFF sets all O-M-O angles as found in the input structure, whereas the M-O-H angles uses angle parameters adapted from Pouvreau, Greathouse, Cygan and Kalinichev, see J. Phys. Chem. C 2019, 123, 11628−11638.

### JSON exports and gmx2json helper
Pre-made JSON exports live in `ffparams/` and were generated with `ffparams/gmx2json.py`. The script reads `ffnonbonded*.itp` and `ffbonded*.itp`, keeps atomtypes per `#ifdef` block, stores unconditional (e.g., water) atomtypes once, and emits `common_atomtypes`, `nonbonded_blocks`, bonded terms, and metadata (units, source files, selected blocks). You can also produce new JSON files yourself; common examples:
- List available blocks: `python ffparams/gmx2json.py -nb min.ff/ffnonbonded_gminff.itp --list-blocks`
- Export selected blocks: `python ffparams/gmx2json.py -nb min.ff/ffnonbonded_gminff.itp -b min.ff/ffbonded.itp -blocks MINFF_k500 OPC3_HFE_LM -o ffparams/GMINFF/gminff_opc3_hfe_lm_k500.json`
- Use variant-based lookup instead of explicit paths: `python ffparams/gmx2json.py --variant gminff --input_dir min.ff --list-blocks`

## Disclaimer

The MINFF forcefield parameters provided in this repository are made available as-is and without any guarantee of their accuracy. It is hence the responsibility of any user to verify the accuracy and reliability of their own simulations before relying on the results for any professional use. 

## Key Features
- **Generalized and Tailor-Made Forcefields**: The general version of MINFF was optimized across multiple minerals, while tailor-made versions were customized for specific minerals.
- **Multiple Configurations**: Available with four angle force constants to accommodate varying structural and vibrational properties:
  - **0 kJ/mol/rad²**: Meaning no angular constraints, similar to CLAYFF.
  - **250 and 500 kJ/mol/rad²**: Balanced accuracy for structural and vibrational properties.
  - **1500 kJ/mol/rad²**: Higher structural rigidity akin to INTERFACE FF (which for silicates uses 1422.56 kJ/mol/rad²).
- **Enhanced Compatibility**: Supports simulations of a wider range of minerals and includes atom types for Si, oct/tetr Al, oct/tetr Fe(II/III), Mg, Ca, Ti, Li and F.
- **Accuracy**: Parameterized for bond distances, angles, and unit cell metrics.

## Performance Highlights
The accuracy of MINFF is mineral-dependent (see the MINFF_v1.xls file), but overall:
- Median bond distance errors: ~1%, generally improving with increasing angle force constant
- Unit cell metric deviations: <0.5%, generally improving with increasing angle force constant
- Configurations with **250-500 kJ/mol/rad²** provide the best balance of structural and vibrational/elastic properties, but the MINFF version without angle constraints also perform well for certain minerals.

## References
Holmboe, M., Lavauzelle, N., & Swai, R. E. (2026). *MINFF: A Family of Classical Force Fields for
Minerals with Tunable Angle Terms*. arXiv:2610.18220.
[doi.org/10.48550/arXiv.2610.18220](https://doi.org/10.48550/arXiv.2610.18220)

## Contact
For questions or contributions, please contact:
- **Michael Holmboe**, Umeå University, Sweden  
  Email: [michael.holmboe@umu.se](mailto:michael.holmboe@umu.se)

### Optimization Process
- Iterative MD simulations controlled by a MATLAB optimization algorithm, targeting individual bonds and angles (across PBC) and unit cell metrics.
- Charges obtained from **Chargemol/DDEC6** based on **CP2K** calculations using DZVP-MOLOPT-SR-GTH PP.
- Tailored for the **OPC3 water model**, ensuring compatibility with modern ion-pair potentials. Tests of (Na,K,Ca)-Montmorillonite hydration in close agreement to CLAYFF+SPC/E behaviour. 

## Installation
MINFF is distributed through GitHub and the [MATLAB Fileexchange](https://se.mathworks.com/matlabcentral/fileexchange/59622-atom) and integrated into the [**atom**](https://github.com/mholmboe/atom) library. Just download it and put it in the MATLAB (or OCTAVE) path.

### Prerequisites
- [**MATLAB**](https://www.mathworks.com) or [**OCTAVE**](https://octave.org) plus the [**atom**](https://github.com/mholmboe/atom) library (v3.0 or later), or perhaps the [**atomipy**](https://github.com/mholmboe/atomipy) Python package.

## Usage

Go to [**www.atomipy.io**](https://www.atomipy.io) to generate a structure and topology of your system, or if its too slow, download and run the [**atomipy**](https://github.com/mholmboe/atomipy) package or the [**atom**](https://github.com/mholmboe/atom) library locally.

Below instructions is for the [**atom**](https://github.com/mholmboe/atom) library:

1. Copy the `min.ff` folder next to your topology, and choose the general or tailored set with the include and `define` flags in the table above.
2. Prepare your input structure file with necessary atom types.
3. Run the MD simulation using Gromacs and the provided MINFF parameter files (more info and examples to come).

```matlab
% For general help, see inside each function or check out the Atom toolbox HTML documentation and examples...

% Import the mineral structure, in a .pdb, .gro or .xyz format (latter requires # Box_dim parameters on line 2)
% MÍNERAL is a so-called indexed struct variable. The Box_dim variable contains the simulation cell metrics.
[MINERAL,Box_dim]=import_atom('inputfile.pdb');

% Optionally run the replicate_atom(), substitute_atom() or othe build functions to create/alter the mineral structure
% MINERAL=replicate_atom(MINERAL,Box_dim, [6 4 1]); % Will replicate a unit cell 6x4x1 times in x,y,z.
% MINERAL=substitute_atom(MINERAL,Box_dim,5,'Al','Mg',5.5); % Will substitute 5 (semi-)random Al sites for Mg, with a minimum distance of 5.5Å 

% Assign the MINFF atomtype names
MINERAL=minff_atom(MINERAL,Box_dim)

% Adds a string for the forcefield version, currently not used
MINERAL=minff_atom(MINERAL,Box_dim,'minff')

% Write topology files
% See inside the functions how the cutoffs work. The first cutoff (1.25 Å) represents max bond distance to any H. The second cutoff (2.45 Å) represents the max bond distance between any non-H atomtypes, like Si-O.
write_minff_itp(atom, Box_dim, filename); % GROMACS topology file, note only bonds and angles
write_minff_psf(atom, Box_dim, filename); % Note: only bonds and angles
write_minff_lmp(atom, Box_dim, filename); % Note: see inside function how bond/angle types are handled

% Write the new structure
write_atom_pdb(MINERAL,Box_dim,'minff_MINERAL.pdb')
write_atom_gro(MINERAL,Box_dim,'minff_MINERAL.gro') 
write_atom_xyz(MINERAL,Box_dim,'minff_MINERAL.xyz')

% or use the Atom toolbox to build an entire multicomponent system with counter-ions, water etc. It is however recommended to only use the minff_atom() function per mineral slab, and not on entire systems (which may contain waters, ions etc..)

```

### The grompp note about atoms not bound by a potential

`gmx grompp` prints a note of this kind on essentially any MINFF topology:

> NOTE: In moleculetype 'MMT_1' 768 atoms are not bound by a potential or constraint to any other atom in the same moleculetype.

It is expected and can be ignored. The check behind it, `checkForUnboundAtoms()` in `src/gromacs/gmxpreprocess/grompp.cpp`, counts only two-atom interactions, since it tests `NRAL(ftype) == 2`. Angles are three-atom interactions and never register, however many the topology contains. The atoms listed are the metals and the bridging oxygens, which carry O-M-O and M-O-H angles but no explicit bond. It is a note rather than a warning, so grompp exits normally and `-maxwarn` is not needed.

Do not try to silence it by adding connection-only bonds (`funct 5`). The same check skips those explicitly, so the note remains, and they do feed the exclusion graph, so they change the non-bonded energy.


# Mineral List

Below follows a description of the minerals (numbered after their order in the Systems folder) currently tested with the MINFF forcefield. Representative UC structures (without substitutions) can also be found under Systems/UC_conf/, together with matching .n2t files for gmx x2top (see x2top_hack/make_n2t.py). Note also that the general MINFF forcefield parameters should also work well with other minerals sharing similar atomtypes, since optimization of the general MINFF versions was done synchronously for over 30 of the first listed minerals. For instance, the general MINFF parameters seems also to behave well with zeolites.

| Number | Mineral                           | Number | Mineral                           | Number | Mineral                            |
|--------|-----------------------------------|--------|-----------------------------------|--------|------------------------------------|
| 1      | Kaolinite                         | 16     | Diaspore                          | 31     | Nacrite                            |
| 2      | Pyrophyllite                      | 17     | Periclase                         | 32     | Imogolite                          |
| 3      | Talc                              | 18     | Goethite                          | 33     | Anatase                            |
| 4      | Forsterite                        | 19     | Hematite                          | 34     | Rutile                             |
| 5      | Brucite                           | 20     | Lepidocrocite                     | 35     | cis_Oct_Fe2_cis                    |
| 6      | Corundum                          | 21     | Wüstite                           | 36     | cis_Oct_Fe2_trans                  |
| 7      | Quartz                            | 22     | -                                 | 37     | cis_Oct_Mg2cis_Fe3cis              |
| 8      | Gibbsite                          | 23     | CaO                               | 38     | cis_Oct_Mg2cis_Fe3trans            |
| 9      | Li₂O                              | 24     | Portlandite                       | 39     | cis_Oct_Mg2trans_Fe3cis            |
| 10     | Coesite                           | 25     | CaF₂                              | 40     | cis_Oct_Mg2trans_Fe3trans          |
| 11     | Cristobalite                      | 26     | Nontronite                        | 41     | cis_Tet_Fe3                        |
| 12     | Maghemite                         | 27     | Montmorillonite                   | 42     | trans_Oct_Fe2_cis                  |
| 13     | -                                 | 28     | Dickite                           | 43     | trans_Oct_Mg2cis_Fe3cis            |
| 14     | Akdalaite                         | 29     | Hectorite-F                       | 44     | trans_Tet_Fe3_GEO_OPT              |
| 15     | Boehmite                          | 30     | Hectorite-H                       | 45     | Muscovite                          |


**Notes:**

- Mineral 13 and 22 missing and that's ok.
- Mineral 27 = Montmorillonite adapted from Mineral 2, taken from Lee&Guggenheim (1981).
- Mineral 35-44 Montmorillonites adapted from Tsipursky&Drits (1984) smectite Models 1 and 2. 


## Mineral by category

Below is the classification of the listed minerals into suitable categories/classes, along with their respective numbers. Note that numbers **35-44** are different types of **Montmorillonites**, having different Fe(II)/(III)/Mg substitution sites. Representative UC structures (without substitutions) can be found under Systems/UC_conf/.

---

## I. Silicates

### A. Tectosilicates (Framework Silicates)

1. **Quartz Group**
   - **Quartz** (**7**)
   - **Cristobalite** (**11**)
   - **Coesite** (**10**)

### B. Phyllosilicates (Sheet Silicates)

1. **Kaolinite Group (Kaolin Minerals)**
   - **Kaolinite** (**1**)
   - **Dickite** (**28**)
   - **Nacrite** (**31**)

2. **Smectite Group (Clay Minerals)**
   - **Montmorillonite** (**27**)
   - **Nontronite** (**26**)
   - **Hectorite**
     - **Hectorite-F** (**29**)
     - **Hectorite-H** (**30**)
   - **Montmorillonite Variants** (35-44)
     - **35**: cis_Oct_Fe2_cis
     - **36**: cis_Oct_Fe2_trans
     - **37**: cis_Oct_Mg2cis_Fe3cis
     - **38**: cis_Oct_Mg2cis_Fe3trans
     - **39**: cis_Oct_Mg2trans_Fe3cis
     - **40**: cis_Oct_Mg2trans_Fe3trans
     - **41**: cis_Tet_Fe3
     - **42**: trans_Oct_Fe2_cis
     - **43**: trans_Oct_Mg2cis_Fe3cis
     - **44**: trans_Tet_Fe3

3. **Mica Group**
   - **Muscovite** (**45**)

4. **Talc-Pyrophyllite Group**
   - **Talc** (**3**)
   - **Pyrophyllite** (**2**)

5. **Other Phyllosilicates**
   - **Imogolite** (**32**)

### C. Nesosilicates (Island Silicates)

- **Forsterite** (**4**)

---

## II. Oxides

### A. Simple Oxides

1. **Corundum Group**
   - **Corundum** (**6**)
   - **Akdalaite** (**14**)

2. **Hematite Group**
   - **Hematite** (**19**)
   - **Maghemite** (**12**)
   - **Wüstite** (**21**)

3. **Rutile Group**
   - **Rutile** (**34**)
   - **Anatase** (**33**)

4. **Periclase Group**
   - **Periclase** (**17**)

### B. Hydroxide Oxides

- **Goethite** (**18**)
- **Lepidocrocite** (**20**)

---

## III. Hydroxides

- **Brucite** (**5**)
- **Gibbsite** (**8**)
- **Boehmite** (**15**)
- **Diaspore** (**16**)
- **Portlandite** (**24**)

---

## IV. Halides

- **Fluorite** (**25**)

---

## V. Other Compounds

- **Li₂O (Lithium Oxide)** (**9**)
- **CaO (Calcium Oxide)** (**23**)
- **Various Zeolites** (see Systems/UC_conf/zeolites)

---

### Notes:

- **Numbers 35-44 (Montmorillonite Variants):** These are different structural or compositional variants of Montmorillonite, a member of the Smectite group within the Phyllosilicates. The labels like "8_cis_Oct_Fe2_cis" refer to specific configurations or substitutions within the Montmorillonite structure, adapted from the Tsipursky&Drits (1984) models, and geometry optmized in CP2K. Number 27 is a hydrated Montmorillonite system with a charge of 2/3 q/UC in the octahedral layer adapted from Lee&Guggenheim (1981).

- **Kaolin Minerals (Kaolinite Group):** Kaolinite (**1**), Dickite (**28**), and Nacrite (**31**) are polymorphs of Al₂Si₂O₅(OH)₄, differing in stacking sequences of the silicate layers. Halloysite has not been modelled as of yet, but should work well with the Kaolinite parameters.

- **Hectorite (29, 30):** Hectorite-F and Hectorite-H represent different forms or treatments of Hectorite, a trioctahedral smectite clay mineral rich in magnesium and lithium.

- **Imogolite (32):** A hydrous aluminosilicate with a unique nanotubular structure, often found in volcanic ash soils.

- **Akdalaite (14):** Also known as "5Al₂O₃·H₂O", it is a hydrous aluminum oxide and can be classified with the Corundum group or as a hydroxide, depending on context.

---

# Mineral References

Original references for the used input structures. Note that most hydroxides and smectite structures were modified from the original structures by protonations and isomorphic substitutions. The selection of the particular minerals listed below were made based on a Bond Valence sum analysis and by computing the semi-empirical Global instability index.

| Order | Mineral                      | Reference                                                                                                                                                                                                                                                        |
|-------|------------------------------|------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| 1     | Kaolinite                    | Bish, D.L. (1993). *Rietveld refinement of the kaolinite structure at 1.5 K*. Clays and Clay Minerals, 41, 738–744.                                                                                                                                              |
| 2     | Pyrophyllite                 | Lee, J.H., & Guggenheim, S. (1981). *Single crystal X-ray refinement of pyrophyllite-1Tc*. American Mineralogist, 66, 350–357.                                                                                                                                   |
| 3     | Talc                         | Rayner, J.H., & Brown, G. (1973). *The crystal structure of talc*. Clays and Clay Minerals, Proceedings of the Conference, 21, 103–114.                                                                                                                          |
| 4     | Forsterite                   | Fujino, K., Sasaki, S., Takeuchi, Y., & Sadanaga, R. (1981). *X-ray determination of electron distributions in forsterite, fayalite, and tephroite*. Acta Crystallographica, Section B, 37, 513–518.                                                             |
| 5     | Brucite                      | Catti, M., Ferraris, G., Hull, S., & Pavese, A. (1995). *Static compression and H disorder in brucite, Mg(OH)₂, to 11 GPa: a powder neutron diffraction study*.                                                                                                  |
| 6     | Corundum                     | d'Amour, H., Schiferl, D., Schulz, H., Denner, W., & Holzapfel, W.B. (1978). *High-pressure single-crystal structure determinations for ruby up to 90 kbar using an automatic diffractometer*. Journal of Applied Physics, 49, 4411–4416.                        |
| 7     | Quartz                       | Will, G., Bellotto, M., Parrish, W., & Hart, M. (1988). *Crystal structures of quartz and magnesium germanate by profile analysis of synchrotron-radiation high-resolution powder data*. Journal of Applied Crystallography, 21, 182–191.                        |
| 8     | Gibbsite                     | Saalfeld, H. (1961). *Strukturen des Hydrargillits und der Zwischenstufen beim Entwässern*. Neues Jahrbuch für Mineralogie, Abhandlungen, 95, 1–87.                                                                                                              |
| 9     | Li₂O                         | Wyckoff, R.W.G. (1963). *Second edition. Interscience Publishers, New York, New York: Anti-fluorite structure*. Crystal Structures, 1, 239–444.                                                                                                                  |
| 10    | Coesite                      | Levien, L., & Prewitt, C.T. (1981). *High-pressure crystal structure and compressibility of coesite: P = 1 atm isotropic refinement*. American Mineralogist, 66, 324–333.                                                                                        |
| 11    | Cristobalite                 | Downs, R.T., & Palmer, D.C. (1994). *The pressure behavior of alpha cristobalite: P = room pressure*. American Mineralogist, 79, 9–14.                                                                                                                           |
| 12    | Maghemite                    | Shmakov, A.N., Kryukova, G.N., Tsybulya, S.V., Chuvilin, A.L., & Solovyeva, L.P. (1995). Vacancy ordering in gamma-Fe₂O₃: Synchrotron x-ray powder diffraction and high-resolution electron microscopy studies. Journal of Applied Crystallography, 28, 141–145. |
| 14    | Akdalaite                    | Yamaguchi, G., Okumiya, M., & Ono, S. (1969). *Refinement of the structure of tohdite 5Al₂O₃·H₂O*. Bulletin of the Chemical Society of Japan, 42, 2247–2249.                                                                                                     |
| 15    | Boehmite                     | Christensen, A.N., Lehmann, M.S., Convert, P., (1982). *Deuteration of crystalline hydroxides. Hydrogen bonds of gamma-AlOO(H,D) and gamma-FeOO(H,D)*. Acta Chemica Scandinavica A, 36, 303-308.                                                                 |
| 16    | Diaspore                     | Ewing, F. (1935). *The crystal structure of diaspore*. Journal of Chemical Physics, 3, 203–207.                                                                                                                                                                  |
| 17    | Periclase                    | Hazen, R.M. (1976). *Effects of temperature and pressure on the cell dimension and X-ray temperature factors of periclase*. American Mineralogist, 61, 266–271.                                                                                                  |
| 18    | Goethite                     | Nagai, T., Kagi, H., & Yamanaka, T. (2003). *Variation of hydrogen bonded O...O distances in goethite at high pressure*. American Mineralogist, 88, 1423–1427.                                                                                                   |
| 19    | Hematite                     | Maslen, E.N., Streltsov, V.A., Streltsova, N.R., & Ishizawa, N. (1994). *Synchrotron X-ray study of the electron density in α-Fe₂O₃*. Acta Crystallographica, Section B, 50, 435–441.                                                                            |
| 20    | Lepidocrocite                | Goldsztaub, M. (1935). *Étude de quelques dérivés de l'oxyde ferrique (FeO·OH, FeO₂Na, FeOCl): Détermination de leurs structures*. Bulletin de la Société Française de Minéralogie, 58, 6.                                                                       |
| 21    | Wüstite                      | Fjellvåg, H., Hauback, B.C., Vogt, T., & Stølen, S. (2002). *Monoclinic nearly stoichiometric wüstite at low temperatures*. American Mineralogist, 87, 347–349.                                                                                                  |                                   |
| 23    | CaO                          | Wyckoff, R.W.G. (1963). *Second edition. Interscience Publishers, New York, New York: Rocksalt structure*. Crystal Structures, 1, 85–237.                                                                                                                        |
| 24    | Portlandite                  | Pavese, A., Catti, M., Ferraris, G., & Hull, S. (1997). *P–V equation of state of portlandite, Ca(OH)₂, from powder neutron diffraction data*. Physics and Chemistry of Minerals, 24, 85–89.                                                                     |
| 25    | CaF₂                         | Cheetham, A.K., Fender, B.E.F., & Cooper, M.J. (1971). *Defect structure of calcium fluoride containing excess anions: I. Bragg scattering*. Journal of Physics C: Solid State Physics, 4, 3107–3121.                         
| 26    | Nontronite                   | Dainyak, L.G., Zviagina, B.B., Rusakov, V.S., & Drits, V.A. (2006). *Interpretation of the nontronite-dehydroxylate Mössbauer spectrum using EFG calculations: Sample TV structure*. European Journal of Mineralogy, 18, 753–764.                                |
| 27    | Montmorillonite              | Lee, J.H., & Guggenheim, S. (1981). *Single crystal X-ray refinement of pyrophyllite-1Tc*. American Mineralogist, 66, 350–357.                                                                                                                                   |
| 28    | Dickite                      | Dera, P., Prewitt, C.T., Japel, S., Bish, D.L., & Johnston, C.T. (2003). *Pressure-controlled polytypism in hydrous layered materials*. American Mineralogist, 88, 1428–1435.                                                                                    |
| 29    | Hectorite-F                  | Seidl, W., & Breu, J. (2005). *Single crystal structure refinement of tetramethylammonium-hectorite*. Zeitschrift für Kristallographie, 220, 169–176.                                                                                                            |
| 30    | Hectorite-H                  | Seidl, W., & Breu, J. (2005). *Single crystal structure refinement of tetramethylammonium-hectorite*. Zeitschrift für Kristallographie, 220, 169–176.                                                                                                            |
| 31    | Nacrite                      | Zheng, H., & Bailey, S.W. (1994). *Refinement of the nacrite structure*. Clays and Clay Minerals, 42, 46–52.                                                                                                                                                     |
| 32    | Imogolite                    | Scalfi, L., Fraux, G., Boutin, A., & Coudert, F.-X. (2018). *Structure and dynamics of water confined in imogolite nanotubes*. Langmuir, 34, 6748–6756.                                                                                                          |
| 33    | Anatase                      | Playford, H.Y. (2020). *Variations in the local structure of nano-sized anatase TiO₂*. Journal of Solid State Chemistry, 288.                                                                                                                                    |
| 34    | Rutile                       | Sugiyama, K., & Takeuchi, Y. (1991). *The crystal structure of rutile as a function of temperature up to 1600°C*. Zeitschrift für Kristallographie, 194, 305–313.                                                                                                |
| 35    | cis_Oct_Fe2_cis              | Tsipurski, S.I., & Drits, V.A. (1984). *The distribution of octahedral cations in the 2:1 layers of dioctahedral smectites studied by oblique-texture electron diffraction*. Clay Minerals, 19, 177–193.                                                         |
| 36    | cis_Oct_Fe2_trans            | Tsipurski, S.I., & Drits, V.A. (1984). *The distribution of octahedral cations in the 2:1 layers of dioctahedral smectites studied by oblique-texture electron diffraction*. Clay Minerals, 19, 177–193.                                                         |
| 37    | cis_Oct_Mg2cis_Fe3cis        | Tsipurski, S.I., & Drits, V.A. (1984). *The distribution of octahedral cations in the 2:1 layers of dioctahedral smectites studied by oblique-texture electron diffraction*. Clay Minerals, 19, 177–193.                                                         |
| 38    | cis_Oct_Mg2cis_Fe3trans      | Tsipurski, S.I., & Drits, V.A. (1984). *The distribution of octahedral cations in the 2:1 layers of dioctahedral smectites studied by oblique-texture electron diffraction*. Clay Minerals, 19, 177–193.                                                         |
| 39    | cis_Oct_Mg2trans_Fe3cis      | Tsipurski, S.I., & Drits, V.A. (1984). *The distribution of octahedral cations in the 2:1 layers of dioctahedral smectites studied by oblique-texture electron diffraction*. Clay Minerals, 19, 177–193.                                                         |
| 40    | cis_Oct_Mg2trans_Fe3trans    | Tsipurski, S.I., & Drits, V.A. (1984). *The distribution of octahedral cations in the 2:1 layers of dioctahedral smectites studied by oblique-texture electron diffraction*. Clay Minerals, 19, 177–193.                                                         |
| 41    | cis_Tet_Fe3                  | Tsipurski, S.I., & Drits, V.A. (1984). *The distribution of octahedral cations in the 2:1 layers of dioctahedral smectites studied by oblique-texture electron diffraction*. Clay Minerals, 19, 177–193.                                                         |
| 42    | trans_Oct_Fe2_cis            | Tsipurski, S.I., & Drits, V.A. (1984). *The distribution of octahedral cations in the 2:1 layers of dioctahedral smectites studied by oblique-texture electron diffraction*. Clay Minerals, 19, 177–193.                                                         |
| 43    | trans_Oct_Mg2cis_Fe3cis      | Tsipurski, S.I., & Drits, V.A. (1984). *The distribution of octahedral cations in the 2:1 layers of dioctahedral smectites studied by oblique-texture electron diffraction*. Clay Minerals, 19, 177–193.                                                         |
| 44    | trans_Tet_Fe3                | Tsipurski, S.I., & Drits, V.A. (1984). *The distribution of octahedral cations in the 2:1 layers of dioctahedral smectites studied by oblique-texture electron diffraction*. Clay Minerals, 19, 177–193.                                                         |
| 45    | Muscovite                    | Rothbauer, R. (1971). *Untersuchung eines 2M₁-Muskovits mit Neutronenstrahlen*. Neues Jahrbuch für Mineralogie, Monatshefte, 1971, 143–154.                                                                                                                      |

---

## License and citation

MINFF is released under the MIT License, so it can be used, modified and
redistributed freely, including inside GPL-licensed packages. See
[LICENSE](LICENSE) for the terms and [NOTICE](NOTICE) for the third-party
components and attribution.

A number of files in `min.ff/` are taken from or derived from GROMACS and
remain under the GNU Lesser General Public License, version 2.1 or later, as
does the modified `x2top_hack/x2top.cpp`. These are listed individually in the
[NOTICE](NOTICE) file. Because the GROMACS
licence permits "any later version", those files are compatible with GPL-3.0,
so packaging MINFF alongside GPL software raises no conflict.

If you use MINFF, please cite the preprint:

> Holmboe, M., Lavauzelle, N., & Swai, R. E. (2026). *MINFF: A Family of
> Classical Force Fields for Minerals with Tunable Angle Terms*. arXiv:2610.18220.
> [doi.org/10.48550/arXiv.2610.18220](https://doi.org/10.48550/arXiv.2610.18220)

Machine-readable metadata is in [CITATION.cff](CITATION.cff), where the
preprint is given as `preferred-citation`. The ion parameters, water models,
M-O-H angle parameters and crystal structures come from the published
literature; the relevant references are given in [NOTICE](NOTICE), in the
header of `min.ff/ions.itp`, and in the structure table above.
