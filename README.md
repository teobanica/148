# Sound, spins and percolation in cadmium crystals

**Lynx and Claude**, December 2026

The crystal of cadmium is made of planes which are far from each other, and 1/4 of its nuclei, placed at random, have spin 1/2. We compute the speed of sound in this crystal, and we study then the spins, which form a kind of diluted silver, first at high temperature, and then at a few nanokelvins, where they should order.

Main results, with p being the concentration of the spins, which is 0.25 for natural cadmium:

- For the spin echo we have an exact product formula. A model with 3 parameters, and with the usual magnetic forces, explains an experiment from 1969. A second model, with opposite sign for the first neighbors, does almost as well, and the echo of a single crystal would decide.
- The entropy is a polynomial in p, at each order in the inverse temperature. We compute it up to order 7 for the main couplings, and up to order 3 for all the forces.
- Ferromagnetic spins 1/2 are less ordered than the Potts model with 4 states, also in a magnetic field. So there is no order below the percolation threshold.
- With the main couplings of the first model, the simulations give an ordering temperature of 42 nK for p = 1, and about 1.6 nK for natural cadmium.
- With the second model, the state of minimal energy of the full crystal has stripes.
- We compute how the spins change the critical field of the superconductor, and we compare the formula with the measurements for AuIn2.
- Inside the superconductor, for p = 1, the ferromagnet of the first model becomes a helix, with a period between 130 and 165 angstroms, which could be seen with neutrons.

What is left open is mainly the ordering temperature of natural cadmium, with all the forces, and the type of order inside the superconductor for p < 1.

## Contents

The paper, as .pdf and .tex, and the programs, in Python, C and C++.

| File | Content | Section |
|---|---|---|
| `sound.py` | speeds of sound, Debye temperature, the crystal under pressure | 2 |
| `perc.c` | percolation of the spins, and of the bonds between them | 3 |
| `echo.py` | the spin echo, and the comparison with the measurements | 4 |
| `crystal.py` | the echo of a single crystal, for the 2 models | 4 |
| `line.py` | the resonance line of the rotated samples | 5 |
| `spinning.c`, `widths.py`, `width.py` | the same line, for small random samples, with all the couplings | 5 |
| `sums.py`, `tri.py`, `lattice.py` | the orders 2 and 3 of the entropy, with all the forces | 6 |
| `count.cpp`, `series2.txt`, `series3.txt`, `use.py` | the expansion in 1/T for the main couplings, and its evaluation | 6 |
| `clusters.py`, `clusters.txt`, `entropy.py`, `pairs.py` | the expansion in p, with exact clusters | 6 |
| `typical.c`, `samples.txt`, `thermo.py`, `triples.py` | the entropy of random samples, with all the forces | 6 |
| `pottsfield.py` | test of the comparison with the Potts model, on small graphs | 7 |
| `bound.py` | the upper bound for the ordering temperature, using `perc.c` | 7 |
| `order.c`, `potts.c` | ordering temperatures, for the quantum spins and for the Potts model | 7 |
| `magnons.py`, `magnon_check.py` | the magnons, the diffusion on the percolation cluster, and a test | 8 |
| `ewald.py`, `waves.py`, `classical.c`, `curves.py` | classical spins with all the forces | 9 |
| `stripes.py` | the minimal energy of the full crystal, for the 2 models | 9 |
| `critical.py` | the critical field, for cadmium and AuIn2 | 10 |
| `critical_entropy.py` | the entropy at the ordering temperature | 10 |
| `helix.py` | the order of the nuclei inside the superconductor | 10 |
| `plots.py` | the coordinates for the pictures | |
| `results` | the results of `order.c`, `potts.c` and `classical.c` | 7-10 |

## Running the code

Python 3 with numpy and scipy, and a C and C++ compiler. For instance `python3 sound.py`. All the files should stay in the same folder, with `results` as a subfolder.

The C programs are compiled with `gcc -O3 -march=native -ffast-math -o name name.c -lm`, and the C++ one with `g++ -O3 -march=native -o count count.cpp`. Here are some examples:

- `./count 7 2` for the expansion in 1/T, which takes about 3 minutes.
- `python3 clusters.py 7 .9` for the expansion in p, which takes about 2 minutes.
- `./order 10 .252 1 .9 300 2500 41 .1 .085 .07` for the quantum spins.
- `./potts 12 .5 .9 200 800 3 1.48 1.52 1.56` for the Potts model.
- `python3 ewald.py 6 3 2 table.txt` and then `./classical 6 3 .25 table.txt 6000 150 3 .12 .9 14` for the classical spins.
- `python3 widths.py 3 2 12000 0:1.2` for the line of the rotated samples, which takes a few minutes.
