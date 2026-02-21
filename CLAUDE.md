# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

**NEMO** is a forward-time, individual-based, genetically explicit stochastic simulation program for evolutionary biology. It simulates genetic diversity, life histories, and phenotypic trait evolution in metapopulation frameworks. Current version: 2.4.0b.

## Build Commands

```bash
# Standard build (outputs to bin/)
make

# Debug build (adds symbols, verbose output, binary named nemox.y.zD)
make DEBUG=1

# Build with MPI for parallel/cluster execution
make MPI=1

# Install to ~/bin/
make install

# Clean object files
make clean

# Clean all build artifacts
make cleaner

# macOS-specific builds
make MAC_ARM=1    # Apple Silicon (M-series)
make MAC_x86=1    # Intel Mac
```

**Key Makefile variables:**
- `GSL_PATH = /usr/` — path to GNU Scientific Library (required, default enabled)
- `SPRNG_PATH = ../sprng5/` — path to SPRNG library (required for MPI build)
- `BIN_INSTALL = ~/bin/` — installation directory

## Running Tests

Tests live in `test-runs/` as `.ini` configuration files. Run a simulation with:

```bash
./bin/nemo test-runs/<scenario>.ini
```

A shell script for running automated tests:
```bash
./test-runs/run_tests_liability_sigmoid.sh
```

The `test-phenoexpr/` directory contains phenotypic expression test configurations and reference logs.

## Git policy

Make nucleated commits with one commit per feature and the minimum number of files affected. Prompt me before adding files or directories. Maintain the .gitignore file up to date.

## Architecture

### Simulation Entry Point

`src/main.cc` creates a `Metapop` and `SimRunner`, then starts the simulation loop.

```
main.cc
  → SimRunner (simulation.h)     — manages replicate/generation loops
    → Metapop (metapop.h)        — top-level population (contains Patches)
      → Patch                    — spatial unit holding individuals
        → Individual (individual.h) — trait container with sex, fitness, pedigree
    → LCE sequence               — ordered list of life cycle events per generation
    → FileServices / StatServices — I/O and statistics collection
```

### Life Cycle Events (LCE)

The simulation advances by executing a user-configured sequence of `LifeCycleEvent` subclasses each generation:
- `LCEbreed` — mating and reproduction
- `LCEdisperse` — migration between patches
- `LCEselection` — natural selection / viability
- `LCEphenoexpression` — phenotypic expression (reaction norms, plasticity)
- `LCEquanti` — quantitative trait operations
- `LCEcomposite`, `LCEmisc` — composite and miscellaneous events

### Trait Types

Traits implement the abstract `TTrait` interface (`ttrait.h`):
- `ttquanti` — polygenic quantitative traits (additive)
- `ttquanti_bitstring` — di-allelic QTL encoded as bitstrings
- `ttquanti_epistasis` — multi-locus epistatic QTL models
- `ttneutralgenes` — neutral markers / SNPs
- `ttdeletmutations_bitstring` — deleterious mutations
- `ttwolbachia` — vertically transmitted endosymbionts (cytoplasmic incompatibility)
- `ttdispersal` — sex-specific dispersal traits
- `ttbdmi` — Bateman-Dobzhansky-Muller incompatibility loci
- `ttrait_with_map` — traits with explicit genetic/recombination maps

### Parameter & Service Patterns

- `Param` / `ParamManager` (`param.h`) — hierarchical parameter system with temporal/sequential parameter support; parameters are parsed from `.ini` config files by `ParamsParser`
- `FileServices` / `StatServices` — service pattern; components register handlers that are notified each generation
- `StatRecorder` / `StatHandler` — statistics accumulation and output

### Key Type Definitions (`types.h`)

- Age classes: `OFFSPRG`, `POSTDISP`, `ADULTS`
- Sex types, trait type enumerations
- `tmatrix.h` — matrix utilities used across trait and selection code
- `Uniform.h` — wraps GSL random number generators

## Output Formats

Simulations can output:
- Binary population snapshots (genotypes, allele frequencies)
- Text/CSV statistics tables
- PLINK format (`.ped`, `.fam`, `.map`, `.bin`)
- FSTAT / GENEPOP formats

## Dependencies

| Dependency | Purpose | Required |
|---|---|---|
| GNU Scientific Library (GSL) ≥ 2.0 | Math functions, RNG | Yes |
| MPI (tested with v4.0+) | Parallel/cluster execution | Optional |
| SPRNG 5.0 | Parallel RNG (used with MPI) | Only for MPI build |

## Extending the Framework

NEMO uses a plugin-based design. Adding new components follows these patterns:

1. **New trait type** — Implement the `TTrait` abstract interface; register with `ParamManager`
2. **New life cycle event** — Extend `LifeCycleEvent`; implement `execute()` called each generation
3. **New statistics** — Extend `StatRecorder`/`StatHandler`; define output format and calculation

## Changelog Convention

`changelog-machine-prep.txt` is maintained with **newest entries at the top** — prepend new commits/changes above existing ones, do not append.

## Active Development Areas (as of v2.4.0)

- Epistatic QTL models (`ttquanti_epistasis.h`)
- Phenotypic plasticity with evolving trait optima (`LCEphenoexpression.cc`)
- Liability-sigmoid models for binary traits
- Bitstring operation optimizations (see `bitstring-optimization-profiling.md`)
- PLINK genotype output support
