# Nemo — development repository

Individual-based, genetically explicit, forward-time evolutionary simulation framework.
Current version: **2.4.0b** · Documentation: https://nemo2.sourceforge.io

## Building

```bash
# Standard build (requires GSL)
make GSL=1

# Debug build
make GSL=1 DEBUG=1

# With hardware POPCNT (x86-64, Nehalem+ / AMD Barcelona+)
make GSL=1 POPCNT=1

# Parallel / HPC build (requires MPICXX and SPRNG 5)
make GSL=1 MPI=1

# macOS
make GSL=1 MAC_ARM=1   # Apple Silicon
make GSL=1 MAC_x86=1   # Intel

# Install to ~/bin/
make GSL=1 install
```

The compiled binary is placed in `bin/`. Key Makefile variables at the top of the file:
- `GSL_PATH` — path to GSL installation (default `/usr/`)
- `SPRNG_PATH` — path to SPRNG (MPI build only, default `../sprng5/`)
- `BIN_INSTALL` — installation directory (default `~/bin/`)

## Dependencies

| Library | Version | Purpose |
|---|---|---|
| [GNU Scientific Library](https://www.gnu.org/software/gsl/) | ≥ 2.0 | RNG, math functions |
| MPI (e.g. OpenMPI) | ≥ 4.0 | Parallel execution (optional) |
| [SPRNG](http://sprng.org) | 5.0 | Parallel RNG (MPI build only) |

## Running tests

Simulation configs are in `test-runs/`. Run any `.ini` file directly:

```bash
./bin/nemo2.4.0b test-runs/test-breed_selection.ini
```

## Repository layout

```
src/                        C++ source and headers
test-runs/                  Reference .ini simulation configs and input files
test-phenoexpr/             Phenotypic expression test configs
bitstring-optimization-profiling/   Benchmarks and notes for bitstring optimisations
Makefile                    Build system
INSTALL                     Detailed installation instructions
changelog-machine-prep.txt  Machine-prepared changelog (newest entries first)
```

## Authors

Frédéric Guillaume, Jacques Rougemont, Olivier Cotto, Jobran Chebib, Max Schmid,
Champak Beeravolu Reddy, Cindy Gidoin
Contributors: Samuel Neuenschwander, Alistair Blachford, Sam Yeaman, Kim Gilbert

## License

GNU GPL v3 or later — see [https://www.gnu.org/licenses/](https://www.gnu.org/licenses/)
