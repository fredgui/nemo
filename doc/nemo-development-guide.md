# Nemo Development Guide

This guide will walk you through extending Nemo with your own genetic traits, life cycle events, and data output handlers. It assumes basic knowledge of C++ (classes, inheritance, pointers) and a Unix-like system (Linux or macOS).

If you're new to C++ compilation, [Section 1](#1-prerequisites) covers the essentials. If you're already comfortable with `make` and `g++`, skip ahead to [Section 2](#2-the-nemo-framework).

Full [code documentation](https://nemo2.sourceforge.io) (auto-generated from the source) is available on the Nemo website and in the `Downloads` section of this repository (look for `Nemo-2.4.0-htmldoc.tgz`).

---

**Contents**

1. [Prerequisites](#1-prerequisites) -- C++ compilation basics, project layout
2. [The Nemo framework](#2-the-nemo-framework) -- architecture, class hierarchy, how a simulation runs
3. [How to add a trait](#3-how-to-add-a-trait) -- `TTrait` and `TraitPrototype` with full example
4. [How to add a life cycle event](#4-how-to-add-a-life-cycle-event) -- `LifeCycleEvent` with full example
5. [Adding stat and file handlers](#5-adding-stat-and-file-handlers) -- recording and outputting data
6. [Building and linking your project with Nemo](#6-building-and-linking-your-project-with-nemo) -- compiling your custom code against Nemo

---

## 1. Prerequisites

### What you need installed

| Tool | Why | Install (Debian/Ubuntu) |
|------|-----|------------------------|
| **g++** | C++ compiler | `sudo apt install g++` |
| **make** | Build automation | `sudo apt install make` |
| **GNU Scientific Library** (GSL) >= 2.0 | Math functions and random number generation | `sudo apt install libgsl-dev` |

On macOS, install Xcode Command Line Tools (`xcode-select --install`) and GSL via Homebrew (`brew install gsl`).

### A one-minute primer on C++ compilation

A C++ project typically has **header files** (`.h`) that declare classes and functions, and **source files** (`.cc` or `.cpp`) that contain the actual implementation. Turning source code into an executable is a two-step process:

```
                 compile             link
  source.cc  ──────────>  source.o  ─────>  executable
  (C++ code)              (object file)     (binary you can run)
```

**Compiling** translates each `.cc` file into a machine-code **object file** (`.o`). At this stage, the compiler only needs to see the header files that the source file includes -- it doesn't need to know where the actual implementations are.

```bash
g++ -O3 -c source.cc -o source.o      # compile one file
#    ^^^    ^^^^^^^^     ^^^^^^^^
#    optimization flag   input     output (.o = object file)
#    -c means "compile only, don't link yet"
```

**Linking** combines all the `.o` files (and any external libraries) into the final executable:

```bash
g++ -o myprogram source1.o source2.o -lgsl -lgslcblas -lstdc++
#   ^^            ^^^^^^^^^^^^^^^^    ^^^^^^^^^^^^^^^^^^^
#   output name   object files        libraries to link against
```

### What `make` does

When a project has dozens of source files, you don't want to type compiler commands by hand. A **Makefile** automates this: it knows which files depend on which, recompiles only what has changed, and links everything together. You run it with:

```bash
make            # build the project
make clean      # remove compiled object files
make install    # copy the binary to ~/bin/
```

Nemo's Makefile takes care of all compilation and linking. The only thing you might need to change is the path to GSL at the top of the file.

### Project layout

```
Nemo-2.4.0/
  Makefile          <-- build instructions
  getVersion.sh     <-- extracts the version string from the source
  src/
    main.cc         <-- entry point
    version.h       <-- version number
    types.h         <-- fundamental type definitions (sex, age, traits)

    simcomponent.h  <-- base class for all components (parameters)
    ttrait.h        <-- trait interface (TTrait + TraitPrototype)
    lifecycleevent.h <-- life cycle event interface

    metapop.h       <-- metapopulation, patches, individuals
    individual.h
    indfactory.h    <-- individual creation and recycling

    simenv.h/.cc    <-- loads all default components at startup
    simulation.h    <-- SimRunner: replicate/generation loops
    basicsimulation.h <-- ComponentManager, ParamManager, SimBuilder

    param.h         <-- parameter parsing and validation
    stathandler.h   <-- statistics output interface
    filehandler.h   <-- file output interface

    tt*.h / tt*.cc  <-- trait implementations (neutral genes, quanti, etc.)
    LCE*.h / LCE*.cc <-- life cycle event implementations
    stats_*.cc      <-- statistics implementations

  bin/              <-- compiled binary goes here
  example/          <-- example .ini configuration files
```

---

## 2. The Nemo framework

### The big picture

Nemo simulates a **metapopulation**: a collection of sub-populations ("patches") connected by migration. Each patch contains **individuals**, and each individual carries one or more **traits** (neutral markers, quantitative loci, etc.). The simulation advances generation by generation, executing a user-configured sequence of **life cycle events** (breeding, dispersal, selection, ...).

```
  SimRunner          -- runs the replicate and generation loops
    |
    Metapop          -- the metapopulation (top-level container)
    | |
    | +-- Patch 0    -- sub-population 0
    | |     +-- Individual (FEM, offspring) -- carries traits
    | |     +-- Individual (MAL, offspring)
    | |     +-- Individual (FEM, adult)
    | |     ...
    | +-- Patch 1
    | +-- ...
    |
    +-- Life Cycle    -- ordered list of events per generation
    |     +-- breed
    |     +-- disperse
    |     +-- selection
    |     +-- ...
    |
    +-- StatServices  -- collects and writes statistics each generation
    +-- FileServices  -- writes data files (genotypes, etc.)
```

### Key types (from `types.h`)

Before looking at the classes, here are the basic types used everywhere:

```cpp
// Sex -- males are always 0, females always 1
typedef enum { MAL=0, FEM=1 } sex_t;

// Age class indices -- used to access containers within a Patch
typedef enum { OFFSx=0, PDISPx=1, ADLTx=2 } age_idx;

// Age class flags -- bit flags, can be combined with |
typedef unsigned int age_t;
#define OFFSPRG  1    // offspring
#define POSTDISP 2    // post-dispersal
#define ADULTS   4    // adults (breeders)
#define ALL      7    // all age classes

// Trait type identifier (a string)
typedef std::string trait_t;   // e.g. "ntrl", "quant", "delet", ...

// Parameter types
typedef enum { BOOL, DBL, INT, STR, MAT, DIST } param_t;
```

The distinction between `age_idx` and `age_t` matters:
- **`age_idx`** (e.g. `OFFSx`, `ADLTx`) is an *index* into a container -- use it with `Patch::get()`, `Patch::size()`, `Patch::move()`.
- **`age_t`** (e.g. `OFFSPRG`, `ADULTS`) is a *bit flag* -- use it with `StatRecorder`, `requiredAgeClass()`, etc.

### The three interfaces you will implement

Everything you add to Nemo derives from one or more of these:

| Interface | What it is | Key methods to implement | Header |
|-----------|-----------|--------------------------|--------|
| **`TTrait`** | An individual's trait (genotype + phenotype) | `init`, `init_sequence`, `reset`, `inherit`, `mutate`, `set_value`, `getValue`, `get_type` | `ttrait.h` |
| **`TraitPrototype`** | Factory and parameter holder for a trait | `setParameters`, `hatch`, `clone`, `get_type` | `ttrait.h` |
| **`LifeCycleEvent`** | Something that happens each generation | `setParameters`, `execute`, `clone`, `requiredAgeClass`, `addAgeClass`, `removeAgeClass` | `lifecycleevent.h` |

All three inherit from **`SimComponent`** (`simcomponent.h`), which provides the parameter management interface. You declare your component's parameters in the constructor and implement `setParameters()` to read their values from the user's `.ini` file.

### How parameters work

Every component (trait or LCE) declares a set of parameters in its constructor using the `SimComponent` interface:

```cpp
// In your constructor:
set_paramset("my_component_name", false, this);
//            ^^^^^^^^^^^^^^^^^^  ^^^^^  ^^^^
//            name (for the .ini) is it mandatory?  owner

add_parameter("my_param", DBL, true, true, 0.0, 1.0);
//             ^^^^^^^^   ^^^  ^^^^  ^^^^  ^^^^^^^^
//             name       type required? bounded? lower/upper bounds
```

Parameter types: `BOOL`, `INT`, `DBL` (double), `STR` (string), `MAT` (matrix), `DIST` (distribution).

At simulation startup, Nemo reads the `.ini` file, matches parameter names to the right component, and calls `setParameters()` on each active component. Inside `setParameters()`, you read values with:

```cpp
double val  = get_parameter_value("my_param");        // for numeric params
Param* p    = get_parameter("my_param");               // for full access
bool is_set = get_parameter("my_param")->isSet();      // check if user set it
```

### How the population is organized

The population follows a **chain of responsibility** pattern:

**`Metapop`** knows about all patches and can move individuals between them:
```cpp
unsigned int npatch = _popPtr->getPatchNbr();
Patch* patch = _popPtr->getPatch(i);
```

**`Patch`** knows about the individuals it contains, organized by sex and age class:
```cpp
unsigned int n = patch->size(FEM, OFFSx);          // number of female offspring
Individual* ind = patch->get(FEM, OFFSx, j);       // get the j-th one
patch->move(FEM, OFFSx, ADLTx, j);                 // move her to adults
patch->add(FEM, ADLTx, ind);                        // add an individual
Individual* removed = patch->remove(MAL, OFFSx, k); // remove and return
```

**`Individual`** carries a deque of traits, accessed by index:
```cpp
TTrait* trait = ind->getTrait(trait_index);    // get the trait object
void*   pheno = ind->getTraitValue(trait_index); // get its phenotype
```

The trait index is an integer that maps to a position in `Individual::Traits`. You get it from the `IndFactory` (via `Metapop`) using the trait's type string:
```cpp
int idx = _popPtr->getTraitIndex("quant");  // index of the quantitative trait
```

For LCEs linked to a trait, this index is stored automatically in `_LCELinkedTraitIndex`.

### How individuals are created -- the IndFactory

`Metapop` inherits from `IndFactory`, which manages individual creation and memory. It maintains a **recycling pool** to avoid repeated memory allocation:

1. When a new individual is needed, `IndFactory` first checks the recycling pool.
2. If the pool is empty, it **clones** the individual prototype (which contains one instance of each active trait).
3. The offspring's traits are then filled in by calling `inherit()` and `mutate()` on each trait.

Key methods:
```cpp
// Create offspring from two parents (does inheritance + mutation):
Individual* offspring = _popPtr->makeOffsprg(mother, father, sex, natal_patch);

// When an individual dies or is removed, recycle it:
_popPtr->recycle(ind);
```

### How the simulation runs

When you run `nemo2.4.0 my_simulation.ini`, the following happens:

1. `SIMenv::loadDefaultComponents()` registers all built-in traits and LCEs.
2. Your custom components are added (if any).
3. The `.ini` file is parsed; parameters are assigned to the matching components.
4. Components whose required parameters are all set become **active**.
5. Active trait prototypes build the **Individual prototype** (`IndFactory::makePrototype()`).
6. Active LCEs are sorted into the **life cycle** sequence.
7. Stat and file handlers from active components are loaded into their services.
8. The simulation loops over replicates and generations, calling `execute()` on each LCE in order.

This is all handled internally -- you just need to implement the right methods in your classes and register them.

---

## 3. How to add a trait

Adding a trait means creating two classes:

- **`TraitPrototype`** subclass -- declares parameters, creates the trait template via `hatch()`.
- **`TTrait`** subclass -- defines the genetic architecture: how the trait is inherited, mutates, and maps genotype to phenotype.

At startup, each active prototype's `hatch()` method is called **once** to create a trait instance inside the **Individual prototype** (managed by `IndFactory`). After that, every time a new individual is born, the Individual prototype is **cloned** -- which clones all its traits via `TTrait::clone()`. The offspring trait's `inherit()` and `mutate()` methods are then called to fill in the genotype from the parents.

### TTrait interface -- what you must implement

```cpp
class TTrait : public StorableComponent {
public:
  // Memory management
  virtual void init() = 0;            // allocate genotype arrays
  virtual void init_sequence() = 0;   // set initial genotype (generation 0)
  virtual void reset() = 0;           // deallocate at end of replicate

  // Genetic operations
  virtual void inherit(const TTrait* mother, const TTrait* father) = 0;
  virtual void mutate() = 0;

  // Genotype-phenotype mapping
  virtual void  set_value() = 0;           // compute phenotype from genotype
  virtual void* getValue() const = 0;      // return phenotype pointer

  // Allele access
  virtual unsigned int get_allele(int locus, int allele) const = 0;
  virtual double get_allele_value(int locus, int allele) const = 0;
  virtual void   set_allele_value(unsigned int locus, unsigned int allele, double value) = 0;

  // Sequence access (void pointers -- cast to your actual type)
  virtual void   set_sequence(void** seq) = 0;
  virtual void** get_sequence() const = 0;
  virtual void*  set_trait(void* value) = 0;

  // Identity and cloning
  virtual trait_t get_type() const = 0;   // return the trait's type string
  virtual TTrait* clone() = 0;            // shallow copy (parameters only)
  virtual TTrait& operator=(const TTrait&) = 0;  // deep copy (sequence included)
  virtual bool    operator==(const TTrait&) = 0;
  virtual bool    operator!=(const TTrait&) = 0;
  virtual void    show_up() = 0;          // debug info to stdout

  // Binary I/O (from StorableComponent)
  virtual void store_data(BinaryStorageBuffer* saver) = 0;
  virtual bool retrieve_data(BinaryStorageBuffer* reader) = 0;
};
```

### TraitPrototype interface -- what you must implement

```cpp
class TraitPrototype : public StorableComponent, public SimComponent {
public:
  virtual bool   setParameters() = 0;     // read params from .ini file
  virtual TTrait* hatch() = 0;            // create a new trait instance
  virtual TraitPrototype* clone() = 0;    // copy the prototype
  virtual trait_t get_type() const = 0;   // type string (e.g. "mytrait")
  virtual void   reset() = 0;            // cleanup at end of simulation

  // Trait geometry (used by the framework):
  virtual int  get_phenotype_dimension() = 0;
  virtual int  get_allele_number() = 0;
  virtual int  get_locus_number() = 0;

  // Genetic map support:
  virtual bool is_mappable() = 0;       // can loci be placed on a map?
  virtual bool is_mapped() = 0;         // are they currently on a map?
  virtual vector<unsigned int> get_locus_map_positions() = 0;

  // Inherited from SimComponent:
  virtual void loadStatServices(StatServices* loader) = 0;
  virtual void loadFileServices(FileServices* loader) = 0;
};
```

### Full example: a simple diploid trait

This example implements a trait encoded as two arrays of `unsigned char` (one per chromosome), with `_nb_locus` loci and up to `_nb_allele` alleles per locus. The mutation model is a simple random re-draw.

#### mytrait.h

```cpp
#ifndef MYTRAIT_H
#define MYTRAIT_H

#include "ttrait.h"

class MyTraitProto;

// -------------------------------------------------------
// MyTrait -- the trait carried by each individual
// -------------------------------------------------------
class MyTrait : public TTrait {

private:
  unsigned int _nb_locus;
  unsigned int _nb_allele;
  double       _mutation_rate;
  unsigned char* _sequence[2];   // diploid: two allele arrays

public:
  MyTrait();
  MyTrait(const MyTrait& T);    // copy constructor (required)
  virtual ~MyTrait();

  // Setters called by the prototype's hatch() method
  void set_nb_locus(unsigned int val)      { _nb_locus = val; }
  void set_nb_allele(unsigned int val)     { _nb_allele = val; }
  void set_mutation_rate(double val)       { _mutation_rate = val; }

  // -- TTrait interface --
  virtual void init();
  virtual void init_sequence();
  virtual void reset();
  virtual void inherit(const TTrait* mother, const TTrait* father);
  virtual void mutate();
  virtual void set_value();
  virtual void* getValue() const;
  virtual void* set_trait(void* value)          { return NULL; }
  virtual void  set_sequence(void** seq)        { }
  virtual void** get_sequence() const           { return (void**)_sequence; }
  virtual unsigned int get_allele(int loc, int all) const;
  virtual double get_allele_value(int loc, int all) const;
  virtual void   set_allele_value(unsigned int loc, unsigned int all, double val);
  virtual trait_t get_type() const              { return "mytrait"; }
  virtual TTrait* clone()                       { return new MyTrait(*this); }
  virtual TTrait& operator=(const TTrait& T);
  virtual bool    operator==(const TTrait& T);
  virtual bool    operator!=(const TTrait& T);
  virtual void    show_up();

  // -- StorableComponent --
  virtual void store_data(BinaryStorageBuffer* saver)   { }
  virtual bool retrieve_data(BinaryStorageBuffer* reader){ return true; }
};

// -------------------------------------------------------
// MyTraitProto -- prototype: holds parameters, creates traits
// -------------------------------------------------------
class MyTraitProto : public TraitPrototype {

private:
  unsigned int _nb_locus;
  unsigned int _nb_allele;
  double       _mutation_rate;

public:
  MyTraitProto();
  MyTraitProto(const MyTraitProto& T);
  virtual ~MyTraitProto() {}

  // -- SimComponent --
  virtual bool setParameters();
  virtual bool resetParameterFromSource(std::string param, SimComponent* cmpt)
                                                  { return false; }
  virtual void loadFileServices(FileServices* loader) {}
  virtual void loadStatServices(StatServices* loader) {}

  // -- TraitPrototype --
  virtual MyTrait*       hatch();
  virtual MyTraitProto*  clone()        { return new MyTraitProto(*this); }
  virtual trait_t        get_type() const { return "mytrait"; }
  virtual void           reset()        {}
  virtual int  get_phenotype_dimension() { return 1; }
  virtual int  get_allele_number()       { return _nb_allele; }
  virtual int  get_locus_number()        { return _nb_locus; }
  virtual bool is_mappable()             { return false; }
  virtual bool is_mapped()               { return false; }
  virtual vector<unsigned int> get_locus_map_positions()
                                         { return vector<unsigned int>(); }

  // -- StorableComponent --
  virtual void store_data(BinaryStorageBuffer* saver)    {}
  virtual bool retrieve_data(BinaryStorageBuffer* reader) { return true; }
};

#endif
```

#### mytrait.cc

```cpp
#include "mytrait.h"
#include "Uniform.h"    // Nemo's random number generator wrapper
#include "output.h"     // for message(), warning(), error(), fatal()
#include <cstring>      // for memcpy

// -------------------------------------------------------
// MyTrait
// -------------------------------------------------------
MyTrait::MyTrait()
  : _nb_locus(0), _nb_allele(0), _mutation_rate(0)
{
  _sequence[0] = NULL;
  _sequence[1] = NULL;
}

MyTrait::MyTrait(const MyTrait& T)
  : _nb_locus(T._nb_locus), _nb_allele(T._nb_allele),
    _mutation_rate(T._mutation_rate)
{
  // Shallow copy: don't copy the sequence data here.
  // Sequence is allocated by init() and filled by init_sequence() or inherit().
  _sequence[0] = NULL;
  _sequence[1] = NULL;
}

MyTrait::~MyTrait()
{
  reset();
}

// Allocate memory for the gene sequence
void MyTrait::init()
{
  if (_sequence[0] != NULL) return;  // already allocated
  _sequence[0] = new unsigned char[_nb_locus];
  _sequence[1] = new unsigned char[_nb_locus];
}

// Set the initial genotype (called at generation 0)
void MyTrait::init_sequence()
{
  if (_sequence[0] == NULL) init();  // allocate if needed

  for (unsigned int i = 0; i < _nb_locus; i++) {
    _sequence[0][i] = 0;  // all ancestral alleles
    _sequence[1][i] = 0;
  }
}

// Free memory at end of replicate
void MyTrait::reset()
{
  if (_sequence[0] != NULL) { delete[] _sequence[0]; _sequence[0] = NULL; }
  if (_sequence[1] != NULL) { delete[] _sequence[1]; _sequence[1] = NULL; }
}

// Inheritance: Mendelian segregation
// Each parent transmits one of its two alleles at each locus, chosen at random
void MyTrait::inherit(const TTrait* mother, const TTrait* father)
{
  const MyTrait* mom = dynamic_cast<const MyTrait*>(mother);
  const MyTrait* dad = dynamic_cast<const MyTrait*>(father);

  if (_sequence[0] == NULL) init();

  for (unsigned int i = 0; i < _nb_locus; i++) {
    // Maternal allele: pick strand 0 or 1 at random
    _sequence[FEM][i] = mom->_sequence[ RAND::RandBool() ][i];
    // Paternal allele
    _sequence[MAL][i] = dad->_sequence[ RAND::RandBool() ][i];
  }
}

// Mutation: at each locus, with probability _mutation_rate,
// replace the allele with a random one
void MyTrait::mutate()
{
  for (unsigned int i = 0; i < _nb_locus; i++) {
    if (RAND::Uniform() < _mutation_rate)
      _sequence[0][i] = (unsigned char)RAND::Uniform(_nb_allele);
    if (RAND::Uniform() < _mutation_rate)
      _sequence[1][i] = (unsigned char)RAND::Uniform(_nb_allele);
  }
}

// Compute phenotype from genotype
// Here: phenotype = fraction of heterozygous loci
void MyTrait::set_value()
{
  // (phenotype stored elsewhere or computed on the fly via getValue)
}

void* MyTrait::getValue() const
{
  return NULL;  // implement as needed
}

unsigned int MyTrait::get_allele(int loc, int all) const
{
  return _sequence[all][loc];
}

double MyTrait::get_allele_value(int loc, int all) const
{
  return (double)_sequence[all][loc];
}

void MyTrait::set_allele_value(unsigned int loc, unsigned int all, double val)
{
  _sequence[all][loc] = (unsigned char)val;
}

TTrait& MyTrait::operator=(const TTrait& T)
{
  const MyTrait& t = dynamic_cast<const MyTrait&>(T);
  if (this != &t) {
    _nb_locus = t._nb_locus;
    _nb_allele = t._nb_allele;
    _mutation_rate = t._mutation_rate;
    if (_sequence[0] == NULL) init();
    memcpy(_sequence[0], t._sequence[0], _nb_locus);
    memcpy(_sequence[1], t._sequence[1], _nb_locus);
  }
  return *this;
}

bool MyTrait::operator==(const TTrait& T)
{
  const MyTrait* t = dynamic_cast<const MyTrait*>(&T);
  return (t && _nb_locus == t->_nb_locus && _nb_allele == t->_nb_allele);
}

bool MyTrait::operator!=(const TTrait& T) { return !(*this == T); }

void MyTrait::show_up()
{
  message("MyTrait: %d loci, %d alleles, mutation rate %.4f\n",
          _nb_locus, _nb_allele, _mutation_rate);
}

// -------------------------------------------------------
// MyTraitProto
// -------------------------------------------------------
MyTraitProto::MyTraitProto()
  : _nb_locus(0), _nb_allele(0), _mutation_rate(0)
{
  // Declare the parameter set.
  // "mytrait" = name in the .ini file; false = not a mandatory component
  set_paramset("mytrait", false, this);

  // Declare each parameter:
  //                     name                type  required bounded  lo   hi
  add_parameter("mytrait_loci",              INT,  true,    false,   0,   0);
  add_parameter("mytrait_alleles",           INT,  true,    true,    2, 256);
  add_parameter("mytrait_mutation_rate",     DBL,  true,    true,    0,   1);
}

MyTraitProto::MyTraitProto(const MyTraitProto& T)
  : _nb_locus(T._nb_locus), _nb_allele(T._nb_allele),
    _mutation_rate(T._mutation_rate)
{
  _paramSet = new ParamSet(*(T._paramSet));
}

// Read parameter values from the .ini file
// Called by the framework after the input file is parsed
bool MyTraitProto::setParameters()
{
  _nb_locus      = (unsigned int)get_parameter_value("mytrait_loci");
  _nb_allele     = (unsigned int)get_parameter_value("mytrait_alleles");
  _mutation_rate = get_parameter_value("mytrait_mutation_rate");
  return true;
}

// Create a new trait instance with the prototype's parameter values
// Called every time a new individual is created
MyTrait* MyTraitProto::hatch()
{
  MyTrait* new_trait = new MyTrait();
  new_trait->set_nb_locus(_nb_locus);
  new_trait->set_nb_allele(_nb_allele);
  new_trait->set_mutation_rate(_mutation_rate);
  return new_trait;
}
```

### What happens at runtime

When the user's `.ini` file contains the parameters `mytrait_loci`, `mytrait_alleles`, and `mytrait_mutation_rate`, Nemo recognizes that the "mytrait" component is active. It will:

1. Call `MyTraitProto::setParameters()` to read the values.
2. Call `MyTraitProto::hatch()` **once** to create a trait instance inside the Individual prototype.
3. For each new individual born, **clone** the Individual prototype (which clones all its traits via `TTrait::clone()`), then call `inherit()` and `mutate()` on each trait.
4. At end of replicate, call `reset()` to free memory.

---

## 4. How to add a life cycle event

A **life cycle event** (LCE) is an action performed on the population each generation. The user decides which events to include and in what order via the `.ini` file. Examples: breeding, dispersal, selection, aging, data output.

### LifeCycleEvent interface -- what you must implement

```cpp
class LifeCycleEvent : public virtual SimComponent {
protected:
  Metapop* _popPtr;                // pointer to the metapopulation
  int      _LCELinkedTraitIndex;   // index of the linked trait (-1 if none)

public:
  // Constructor: name = parameter name in .ini, trait_link = type of linked trait
  LifeCycleEvent(const char* name, const char* trait_link);

  // The main action -- called once per generation
  virtual void execute() = 0;

  // Return a copy of this LCE
  virtual LifeCycleEvent* clone() = 0;

  // Age class management:
  // What age class must exist for this LCE to run?
  virtual age_t requiredAgeClass() = 0;
  // What age class does this LCE add to the population?
  virtual age_t addAgeClass() = 0;
  // What age class does this LCE remove?
  virtual age_t removeAgeClass() = 0;
};
```

The `_popPtr` member gives you access to the entire metapopulation. It is set automatically by the framework before `execute()` is called.

### Full example: a viability selection LCE

This LCE performs viability selection on offspring based on a linked trait's phenotype. Individuals with a phenotype below a threshold are removed from the population.

#### mylce.h

```cpp
#ifndef MYLCE_H
#define MYLCE_H

#include "lifecycleevent.h"

class MyLCE : public LifeCycleEvent {

  double _threshold;

public:

  // Constructor: "my_selection" is the parameter name in the .ini file.
  // "mytrait" links this LCE to the trait of type "mytrait".
  MyLCE() : LifeCycleEvent("my_selection", "mytrait"), _threshold(0)
  {
    add_parameter("my_selection_threshold", DBL, true, true, 0, 1);
  }

  virtual ~MyLCE() {}

  virtual bool setParameters();
  virtual bool resetParameterFromSource(std::string param, SimComponent* cmpt)
                                                   { return false; }
  virtual void execute();
  virtual MyLCE* clone() { return new MyLCE(); }

  // This LCE requires offspring to be present
  virtual age_t requiredAgeClass() { return OFFSPRG; }
  // It moves survivors to the adult age class
  virtual age_t addAgeClass()      { return ADULTS; }
  // It does not remove an entire age class
  virtual age_t removeAgeClass()   { return 0; }

  virtual void loadFileServices(FileServices* loader) {}
  virtual void loadStatServices(StatServices* loader) {}
};

#endif
```

#### mylce.cc

```cpp
#include "mylce.h"
#include "metapop.h"
#include "individual.h"

bool MyLCE::setParameters()
{
  _threshold = get_parameter_value("my_selection_threshold");
  return true;
}

void MyLCE::execute()
{
  unsigned int npatch = _popPtr->getPatchNbr();

  for (unsigned int i = 0; i < npatch; i++) {

    Patch* patch = _popPtr->getPatch(i);

    // Process both sexes
    for (int sx = 0; sx < 2; sx++) {

      sex_t sex = (sex_t)sx;

      // Iterate backwards so that removing individuals doesn't skip any
      for (int j = (int)patch->size(sex, OFFSx) - 1; j >= 0; j--) {

        Individual* ind = patch->get(sex, OFFSx, (unsigned int)j);

        // Get the phenotype via the linked trait index
        double* phenotype = (double*)ind->getTraitValue(_LCELinkedTraitIndex);

        if (*phenotype >= _threshold) {
          // Survivor: move from offspring to adult container
          patch->move(sex, OFFSx, ADLTx, (unsigned int)j);
        } else {
          // Dead: remove and recycle
          _popPtr->recycle( patch->remove(sex, OFFSx, (unsigned int)j) );
        }

      }
    }
  }
}
```

---

## 5. Adding stat and file handlers

To output data from your trait or LCE during a simulation, you implement **stat handlers** (for summary statistics written to `.txt` files) and/or **file handlers** (for genotype dumps, custom file formats, etc.).

### Stat handlers

A stat handler computes summary statistics each generation. The user activates them via the `stat` parameter in the `.ini` file (e.g., `stat my_stat_option`).

The `StatHandler` is a template class. You derive from it, implement `setStatRecorders()`, and write the functions that compute each statistic.

```cpp
// In mytrait_stats.h:
#include "stathandler.h"

class MyTraitProto;   // forward declaration

class MyTraitSH : public StatHandler<MyTraitSH> {

  MyTraitProto* _myProto;
  int _traitIndex;

public:

  MyTraitSH(MyTraitProto* proto)
    : _myProto(proto), _traitIndex(-1) {}

  virtual bool setStatRecorders(std::string& token);
  virtual void clear() {}

  // Stat functions -- each computes one statistic
  double getMeanPhenotype();
};
```

```cpp
// In mytrait_stats.cc:
#include "mytrait_stats.h"

bool MyTraitSH::setStatRecorders(std::string& token)
{
  if (token == "my_stat_option") {
    //           title              short name  ordering  age_class
    //           arg1 arg2  function pointers (no-arg, one-arg, two-arg, setter)
    add("Mean phenotype of MyTrait", "mytrt.mn",
        FLAT, OFFSPRG, 0, 0,
        &MyTraitSH::getMeanPhenotype, 0, 0, 0);
    return true;
  }
  return false;
}

double MyTraitSH::getMeanPhenotype()
{
  double sum = 0;
  unsigned int count = 0;

  for (unsigned int i = 0; i < _pop->getPatchNbr(); i++) {
    Patch* patch = _pop->getPatch(i);
    for (unsigned int j = 0; j < patch->size(FEM, OFFSx); j++) {
      double* val = (double*)patch->get(FEM, OFFSx, j)
                        ->getTraitValue(_traitIndex);
      sum += *val;
      count++;
    }
  }
  return (count > 0) ? sum / count : 0;
}
```

Then, in your `MyTraitProto`, load the handler:

```cpp
void MyTraitProto::loadStatServices(StatServices* loader)
{
  if (_stats == NULL)
    _stats = new MyTraitSH(this);
  loader->attach(_stats);
}
```

### File handlers

A file handler writes custom output files at specified generation intervals. You derive from `TraitFileHandler` or `EventFileHandler` and implement `FHwrite()`:

```cpp
class MyTraitFH : public TraitFileHandler<MyTraitProto> {
public:
  MyTraitFH(MyTraitProto* proto)
    : TraitFileHandler<MyTraitProto>(".myt", proto) {}
  //                                 ^^^^
  //                          file extension for output files
  virtual void FHwrite();
};
```

Inside `FHwrite()`, you access the population via `_pop` (inherited from `FileHandler`) and trait parameters via `_FHLinkedTrait`.

---

## 6. Building and linking your project with Nemo

There are two ways to integrate your code with Nemo:

### Option A: Add your files to the Nemo source tree (recommended)

This is the simplest approach. Place your `.h` and `.cc` files in the `src/` directory alongside the existing source files, then register your components in `simenv.cc`.

**Step 1.** Copy your files into `src/`:
```bash
cp mytrait.h mytrait.cc mylce.h mylce.cc src/
```

**Step 2.** Edit `src/simenv.cc` to register your components. Add your includes at the top and your components in `loadDefaultComponents()`:

```cpp
// Add at the top with the other includes:
#include "mytrait.h"
#include "mylce.h"

// Inside SIMenv::loadDefaultComponents(), before build_allParams():
void SIMenv::loadDefaultComponents(SimBuilder* sim)
{
  // ... existing trait registrations ...
  sim->add_trait(new MyTraitProto());    // <-- add your trait

  // ... existing LCE registrations ...
  sim->add_LCE(new MyLCE());            // <-- add your LCE

  sim->build_allParams();
}
```

**Step 3.** Rebuild:
```bash
make clean
make
```

The Makefile automatically finds all `.cc` files in `src/` and compiles them, so no Makefile changes are needed.

### Option B: Compile separately and link

If you prefer to keep your code outside the Nemo source tree, you can compile your files separately and modify `main.cc`:

**Step 1.** Write a custom `main.cc`:

```cpp
#include "simulation.h"
#include "metapop.h"
#include "simenv.h"
#include "mytrait.h"
#include "mylce.h"

int main(int argc, char **argv)
{
  Metapop* thePop = new Metapop;
  SimRunner* theSim = SIMenv::setMainSim(thePop);

  // Register your custom components (after default ones are loaded):
  theSim->add_trait(new MyTraitProto());
  theSim->add_LCE(new MyLCE());

  if (!theSim->run(argc, argv))
    fatal("could not run the simulation!\n");

  delete theSim;
  delete thePop;
  return 0;
}
```

**Step 2.** Compile each file separately, then link with Nemo's object files:

```bash
# Compile your files (point -I to Nemo's src/ for the headers)
g++ -O3 -c mytrait.cc -o mytrait.o -Isrc/
g++ -O3 -c mylce.cc   -o mylce.o   -Isrc/
g++ -O3 -c main.cc    -o main.o    -Isrc/

# Link everything together (Nemo's .o files + your .o files + GSL)
g++ -o bin/mynemo mytrait.o mylce.o main.o src/*.o -lgsl -lgslcblas -lstdc++
```

### Testing your component

Create a `.ini` file that activates your component:

```ini
# test_mytrait.ini
run_mode overwrite
random_seed 12345
replicates 1
generations 100
patch_number 2
patch_capacity 50

# Activate your trait:
mytrait_loci 10
mytrait_alleles 4
mytrait_mutation_rate 0.001

# Activate your LCE (position 3 in the life cycle):
my_selection 3
my_selection_threshold 0.5

# Standard life cycle events:
breed 1
disperse 2
save_stats 4
stat my_stat_option
```

Run it:
```bash
./bin/nemo2.4.0 test_mytrait.ini
```

### Tips for development

- **Start with `DEBUG=1`**: `make DEBUG=1` produces an unoptimized binary with debug symbols, making it easier to trace crashes with `gdb`.
- **Read existing implementations**: The best way to learn the patterns is to read the source. `ttneutralgenes.h/.cc` is relatively simple; `ttquanti.h/.cc` is more complex but shows how quantitative genetics traits work.
- **Use `message()`, `warning()`, `error()`**: These functions from `output.h` print formatted messages to stdout. `error()` returns `false` (useful in `setParameters()`); `fatal()` terminates the program.
- **Check parameters early**: Validate parameter values in `setParameters()` and return `false` (with an `error()` message) if something is wrong. The framework will stop before starting the simulation.
