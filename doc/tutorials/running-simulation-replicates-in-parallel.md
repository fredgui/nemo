# Tutorial: parallel execution of the replicates of one simulation

This tutorial shows how a simulation can be split into independently running simulations, each doing one replicate of that simulation.

There are three ways of doing this. The two first use the same basic setting, which is to set the `replicates` parameter as a sequential parameter. The third is to use the MPI version of nemo or nemo-age, which automatically execute each replicate on separate CPU on the computer.

---

**Contents**

1. [**First approach**](#1-replicates as a sequential parameter) -- manually splitting a replicated simulation into independent simulations
2. [Step 1](#step-1) -- set `replicates` as a sequential parameter
3. [Step 2](#step-2) -- adjust the randome seed
4. [Step 3](#step-3) -- adjust the filename
5. [Step 4](#step-4.1) -- Option 1: manual parallelisation
6. [Step 4](#step-4.2) -- Option 2: parallelisation with `nemosub`
7. [Step 5](#step-5) -- concatenate the results
8. [**Approach unsing MPI**](#2-nemo-mpi) -- automatic parallelisation with MPI 


## 1. Replicates as a sequential parameter

### Step 1

In the parameter file, instead of specifying the total number of replicates with the `replicates` parameter, we can specify n-times 1 replicate:


```
replicates 5
```

would become:


```
replicates 1 1 1 1 1
```

(or with a macro: `replicates rep(1,5,sep=" ")`; note: it's important to change the separator from default comma `","` to  a whitespace `" "`)

Note that any splitting of the total number would do.

### Step 2: adjust the random seed

The next **very important** step is to make sure that each replicate simulation starts with a different seed of the random number generator. This is particularly important on a cluster where jobs tend to start with the exact same clock time. To automatically modify the random seed, you would do this (with arbitrary starting number):

```
random_seed  1298%'1[+]'1
replicates   1 1 1 1 1
```
Here, we use the parameter replacement string `'1[+]'` to add the positional value of sequential parameter #1, `replicates` (the only sequential parameter here). This results in adding number 1, 2, 3, 4, and 5 to the existing value `1298`, thus creating random seeds `12981`, `12982`, `12983`, `12984` etc. The step between seeds can be controlled by the formatting of the replacement string. For instance, the combination `%'1[+]'1%'2[+]'1` would generate values `101`, `202`, `303` etc. added to the existing value.

### Step 3: adjust the filename

Add the replicate number to the filename (and to the nemosub `sub_jobname` parameter):

```
random_seed  1298%'1[+]'1
filename     mySplittedSimulation-%'1[+]'1  # -> add replicate number to filename
sub_jobname  jobShortName%'1[+]'1           # -> and to the job name, only relevant when used with nemosub
replicates   1 1 1 1 1
```

Note that Nemo would do it automatically by adding the *simulation* number if you skiped this step. However, the simulation number would not match the replicate number when more than on parameter is sequential. It is thus good to do it anyway.

### Step 4.1 

**Option 1: manual parallelisation**

The manual parallelisation requires to set one more parameter in nemo, the `run_mode`. Set it to `create_init`. 

Our parameter file `parallel-sim.ini` then has these parameters:

```
run_mode     create_init
random_seed  1298%'1[+]'1
filename     mySplittedSimulation-%'1[+]'1
replicates   1 1 1 1 1
```

Running nemo with mode `create_init` will generate a `.ini` file for each simulation initiated by the sequential parameters in the parameter file, without running the simulations. For our example `.ini` file, the following command will create 5 `.ini` :

```bash
nemo2.4.0 parallel-sim.ini
```

The files called `mySplittedSimulation-1.ini`, `mySplittedSimulation-2.ini` etc. are created in the current working directory.

These files can then be used to submit independent jobs on a cluster, or used locally with `xargs`, as shown below:

**Example with `xargs` to run simulations locally**:

```bash
nemo2.4.0 parallel-sim.ini
sed -i -e "s/run_mode run/run_mode silent/" *.ini
ls *.ini | xargs -n 1 -P 5 nemo2.4.0
```

It is in general recommended to change the run mode to `silent` when running simulations in parallel in a terminal or when submitting jobs on a cluster. The call to `sed` is to turn change the default mode from `run` to `silent`. This removes the runtime messages printed to the terminal by each process.

**Submitting each simulation as a separate job to an HPC cluster**:

This depends on the type of job scheduler. For a SLURM cluster, `srun` or `sbatch` can be used. The example uses `sbatch` with a custom Bach script. The example shows how to use Bash to loop through the `.ini` files and submit one job per `.ini` file.

```bash
for i in *.ini;
    do srun nemo2.4.0 $i;
done
```

It should be as simple as that. The call to `srun` can be replaced by `sbatch`, with a Bash script as argument, and the `.ini` file as argument to that script.

```bash
for i in *.ini;
    do sbatch submit_nemo_job.sh $i;
done
```

The `submit_nemo_job.sh` must have at least one line calling nemo with the right argument. With the command written as above, the call to nemo in the script should look like: `$HOME/bin/nemo2.4.0 $1`; where `$1` is the first argument passed to the script (`$1` will contain the complete `.ini` file name). The path to nemo is system dependent. The command `$HOME/bin/nemo2.4.0 $1` means that the executable is in a `bin` folder in your home directory. 

The job parameters can be in the Bash script, one per line starting with `#SBATCH`, or on the command line directly.

NOTE: I would always run the `sed` command prior to submitting the jobs to change the `run_mode` from `run` to `silent` to avoid producing heaps of unnecessary output messages in the `slurm.out` files.


### Step 4.2

**Option 2: use nemosub**

For `nemosub`, see here [https://bitbucket.org/ecoevo/nemosub]

This option is the simplest and safest when submitting large numbers of simulations to a cluster. It skips the step of manually creating a `.ini` file for each simulation encoded in the parameter file with the `create_init` run mode. 

To properly use `nemosub`, the `sub_...` parameters must be set correctly in the parameter file. They help set the SLURM environment and launch `sbatch` with the right arguments.

The basic parameters needed are (in `parallel-sim.ini`):

```
### nemosub params
sub_program                sbatch
sub_script_directive       SBATCH
sub_parameters             (--ntasks=1, --account=xyz, --partition=large, --time=03:00:00, --mem=3000)
sub_jobname                jobShortName%'1[+]'1

### nemo/nemo-age params:
run_mode                   silent
random_seed                1298%'1[+]'1
filename                   mySplittedSimulation-%'1[+]'1
replicates                 1 1 1 1 1
[...]
```

Then, execute the command:

```bash
nemosub parallel-sim.ini
```

And that's it, nemosub generates the separate parameter files and submits the corresponding jobs (see the doc on Bitbucket for how to parameterize the job scheduler command). A few extra things need to be setup to properly run nemosub, see [the manual](https://bitbucket.org/ecoevo/nemosub/wiki/Home).

### Step 5: concatenate results

The only drawback of splitting the replicates among mutliple jobs or processes is that each simulation saves its own output stat file independently. There is thus no `_bygen.txt` file written at the end. Following the workflow here, each replicate simulation will be clearly identified.

The next task is to aggregate the data of each simulation for the downstream analysis. This is just an extra step to add when reading in the data for the analysis. The concatenation can also be done before reading the data into R for the analysis, but requires an extra script, either in R, or bash with `awk`. 

---

## 2. MPI parallelisation with nemo-mpi

The second approach is to use the MPI version of nemo or nemo-age. MPI automatically parallelises the simulations at the level of the replicates, running one replicate per allocated CPU (minus one CPU reserved for the "master" node). The advantage is that the master process aggregates the results from each replicates and saves them in the standard `.txt` and `_bygen.txt` files for the stats at the very end of the simulation. Each replicate also correctly saves their trait specific output files with genotypes, phenotypes, etc.

To use that approach, the MPI version of nemo must be compiled first. For this, it requires that an MPI library is available on the system, usually openMPI, as well as the parallel number generator SPRNG (in the nemo package, in principle). 

The instructions of how to use the MPI version are in the manual, in section 1.2.3 (Nemo2-manual.pdf). The MPI version can be used locally, if the hardware has multiple CPUs and threads, and openMPI has been installed.

For MPI version, the `replicates` parameter doens't need to be "unpacked". Simply specifying `replicates 5` is what needs to be done (to follow on our previous example above). Other advantage is that the MPI version takes care of setting independent streams of pseudo random numbers for each replicate. There is no need to set different seeds manually.

Example:

Writing parameters to `mySim.ini`:

```
run_mode                   silent
random_seed                12981
filename                   mySimulation
replicates                 5

```

```bash
mpirun -np 6 nemo2.4.0_mpi mySim.ini
```

The `mpirun` command allocates 6 CPUs for the job, 5 CPUs will be used to execute the five replicates, while one CPU will be reserved for the master process orchestrating the replicate CPU allocation and collecting their output stat data.

One a cluster, the same approach is used, using `srun` on a SLURM cluster instead of `mpirun`:

```bash
srun -n6 -c1 --time1:0:0 nemo2.4.0_mpi mySim.ini
```

Note that nemosub perfectly handles MPI job submission as well. The `srun` command should then be embedded in the submission script template read by `nemosub`.

