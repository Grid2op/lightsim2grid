.. _benchmark-solvers:

Benchmarks (solvers)
======================

In this paragraph we will expose some brief benchmarks about the use of lightsim2grid in the grid2op settings.
The code to run these benchmarks are given with this package in the ``benchmarks`` folder.

If you are interested in other type of benchmark, let us know !

.. note::
  Benchmarks performed here does not reflect performance of your usage of grid2op. In particular, there is no "agent",
  the time to "reset" the environment is not taken into account etc.

  The objective is to assess the performance of lightsim2grid (compared to pandapower and pypowsybl) when used as
  a grid2op backend. Hence all timings exclude part of the code not related with this goal.

TL;DR
---------

The default pandapower backend is the slowest one.

Pypowsybl is, for this benchmark, always 3-4 times faster than pandapower (*ie* it allows to perform
3 times more grid2op iteration in the same amount of time).

Lightsim2grid is ~20 times faster than pandapower (it allows to perform 20 times more interation
for the same amount of time).

When diving into lightsim2grid, the faster resolution method is "Newton-Raphson" (with or without distributed slack),
closely followed by the "Fast Decoupled Powerflow" method. 

Concerning the linear solver used for the lightsim2grid backends, it has little to no impact if you use KLU, NICSLU or 
CKTSO. To avoid license issues, we then recommend to use the KLU linear solver (if you compiled lightsim2grid from source,
we strongly recommend you to perform its installation too).

The default linear solver in Eigen (called here Sparse LU) is much slower than KLU and you should avoid to use it if possible
(it's probably better to take some more time to build lightsim2grid with KLU).
But if you don't have the choice, SparseLU still give better performance than pypowsybl or pandapower.

We do not recommend to use Gauss Seidel method (much slower than everything else).

.. note::
  More time have been spent to optimize Newton-Raphson algorithm in lightsim2grid than to optimize Gauss Seidel or
  Fast Decoupled method. The results here should not be extrapolate outside of lightsim2grid usage.

  At time of writing only a prelimary version of the backend based on pypowsybl was avaialble, speed improvement
  might be achieved for the official release.

Using a grid2op environment
----------------------------

In this section we perform some benchmark of a `do nothing` agent to test the raw performance of lightsim2grid
compared with pandapower and pypowsybl when using grid2op.

All of them has been run on a computer with a the following characteristics:

- date: 2026-12-03 19:54  CET
- system: Linux 6.8.0-138-generic
- OS: ubuntu 22.04
- processor: 13th Gen Intel(R) Core(TM) i7-13700H
- python version: 3.12.8.final.0 (64 bit)
- numpy version: 2.4.6
- pandas version: 2.3.3
- pandapower version: 3.5.4
- pypowsybl version: 1.16.1
- pypowsybl2grid version: 0.3.1
- grid2op version: 1.12.5.dev0
- lightsim2grid version: 1.3.2
- lightsim2grid extra information: 

	- klu_solver_available: True 
	- nicslu_solver_available: True 
	- cktso_solver_available: True 
	- compiled_march_native: True 
	- compiled_o3_optim: True 

To run the benchmark, ``cd`` into the ``benchmarks`` folder and install the dependencies
(we suppose here that you have already installed lightsim2grid):

.. code-block:: bash

  pip install -r req_benchmarks.txt

This will install the required packages to run the benchmark smoothly (most notably `grid2op` and `numba`)
and then you can start the benchmark with the following commands:

.. code-block:: bash

    python3 benchmark_solvers.py --env_name l2rpn_case14_sandbox --no_test --number 1000
    python3 benchmark_solvers.py --env_name l2rpn_neurips_2020_track2_small --no_test --number 1000

.. note::
  The first time you execute them, some data might be downloaded. These data comes from the grid2op
  package and contains the time series (how each load and generation behaves) for different steps.

Each of these commands prints two tables ("computation time" and "differences", reproduced below)
followed by the descriptive text that comments on them ("Description (computation time)" and
"Description (differences)"). This text is generated from the numbers actually measured during the run
(it is not written by hand), so the tables and the paragraphs below them are always in sync: to update this
page after a new run, just copy / paste the tables and the generated text, there is no float formatting
or computation to do by hand anymore.

(results may vary depending on the hard drive, the ram etc. and are presented here for illustration only)

(we remind that these simulations correspond to simulation on one core of the CPU. Of course it is possible to
make use of all the available cores, which would increase the number of steps that can be performed)

We compare up to 20 different "solvers" (combination of "linear solver used" (*eg* Eigen, KLU, CKTSO, NICSLU)
and powerflow algorithm (*eg* "Newton Raphson", or "Fast Decoupled")):

- **PP**: PandaPowerBackend (default grid2op backend) which is the reference in our benchmarks (uses the numba
  acceleration). It is our reference solver.
- **PP (no numba)** : is still the `PandaPowerBackend` but it does not use the numba accelaration (see 
  pandapower documentation for more information)
- **PP (with lightsim)**: is again the `PandaPowerBackend` which uses lightsim2grid to compute the powerflow (drr
  pandapower documentation for more information)
- **pypowsybl**: benchmarks the "pypowsybl2grid" backend based on the python implementation of the powsybl framework.
- **GS** (Gauss Seidel): the grid2op backend based on lightsim2grid that uses the "Gauss Seidel"
  solver to compute the powerflows.
- **GS synch** (Gauss Seidel synch version): the grid2op backend based on lightsim2grid that uses a
  variant of the "Gauss Seidel" method to compute the powerflows.
- **NR single (SLU)** (Newton Raphson -single slack- with SparseLU): the grid2op backend based on lightsim2grid that uses the
  "Newton Raphson" algorithm coupled with the linear solver "SparseLU" from the
  Eigen c++ library (available on all platform). This solver does not support distributed slack bus and
  can thus be slightly faster.
- **NR (SLU)** (Newton Raphson -distributed slack- with SparseLU): same as above but this solver supports distributed slack bus.
- **NR (KLU)** (Newton Raphson -distributed slack- with KLU): he grid2op backend based on lightsim2grid that uses the 
  "Newton Raphson" algorithm coupled with the linear solver 
  "KLU" from the `SuiteSparse` C package. This solver supports distributed slack bus.
- **NR single (KLU)** (Newton Raphson -single slack- with KLU): same as above but this solver does not support distributed slack bus and
  can thus be slightly faster.
- **NR (NICSLU\*)** (Newton Raphson -distributed slack- with NICSLU): he grid2op backend based on lightsim2grid that uses the 
  "Newton Raphson" algorithm coupled with the linear solver 
  "NICSLU". [**NB** NICSLU is a free software but not open source, in order to use
  it with lightsim2grid, you need to install lightsim2grid from source for such solver]
- **NR single (NICSLU\*)** (Newton Raphson -single slack- with NICSLU): same as above but this solver does not support distributed slack bus and
  can thus be slightly faster.
- **NR (CKTSO\*)** (Newton Raphson -distributed slack- with CKTSO): the grid2op backend based on lightsim2grid that uses the 
  "Newton Raphson" algorithm coupled with the linear solver 
  "CKTSO". [**NB** CKTSO is a free software but not open source, in order to use
  it with lightsim2grid, you need to install lightsim2grid from source for such solver]
- **NR single (CKTSO\*)** (Newton Raphson -single slack- with CKTSO): same as above but this solver does not support distributed slack bus and
  can thus be slightly faster.
- **FDPF XB (SLU)** (Fast Decoupled Powerflow, XB variant - with SparseLU linear solver): It is the lightsim2grid 
  implementation of the Fast Decoupled powerflow (in its "XB" variant) that uses the native linear solver in 
  Eigen (called SparseLU in this documentation)
- **FDPF BX (SLU)** (Fast Decoupled Powerflow, BX variant - with SparseLU linear solver): It is the lightsim2grid 
  implementation of the Fast Decoupled powerflow (in its "BX" variant) that uses the native linear solver in 
  Eigen (called SparseLU in this documentation)
- **FDPF XB (KLU)** (Fast Decoupled Powerflow, XB variant - with KLU linear solver) same as `FDPF XB (SLU)` but using KLU instead 
  of SparseLU
- **FDPF BX (KLU)** (Fast Decoupled Powerflow, BX variant - with KLU linear solver) same as `FDPF BX (SLU)` but using KLU instead 
  of SparseLU
- **FDPF XB (NICSLU\*)** (Fast Decoupled Powerflow, XB variant - with NICSLU linear solver) same as `FDPF XB (SLU)` but using NICSLU instead 
  of SparseLU
- **FDPF BX (NICSLU\*)** (Fast Decoupled Powerflow, BX variant - with NICSLU linear solver) same as `FDPF BX (SLU)` but using NICSLU instead 
  of SparseLU
- **FDPF XB (CKTSO\*)** (Fast Decoupled Powerflow, XB variant - with CKTSO linear solver) same as `FDPF XB (SLU)` but using CKTSO instead 
  of SparseLU
- **FDPF BX (CKTSO\*)** (Fast Decoupled Powerflow, BX variant - with CKTSO linear solver) same as `FDPF BX (SLU)` but using CKTSO instead 
  of SparseLU

**NB** all backends above (except pandapower) are implemented in lightsim2grid.

**NB** solver with \* are available provided that lightsim2grid is installed from source and following the instructions 
in the documentation. Some license might be needed.

All benchmarks where done with all the customization (for speed, *eg* `-O3` and `-march=native` for linux). 
See the readme for more information.

.. warning::
  At time of writing only a development version of the powsybl backend was available. We will update these figures when 
  the first version will be available.


Computation time
~~~~~~~~~~~~~~~~~~~

In this first subsection we compare the computation times (detailed explanation on page :ref:`benchmark-deep-dive`):

- **grid2op speed** from a grid2op point of view
  (this include the time to compute the powerflow, plus the time to modify 
  the powergrid plus the
  time to read back the data once the powerflow has run plus the time to update 
  the environment and
  the observations etc.). It is reported in "iteration per second" (`it/s`) and 
  represents the number of grid2op "step"
  that can be computed per second.
- **grid2op 'backend.runpf' time** corresponds to the time the grid2op backend take 
  to perform a powerflow
  as seen from grid2op (counting the resolution time of the powerflow solver and some time to check 
  the validity of the results but
  not the time to update the grid nor the grid2op environment), for lightsim2grid 
  it includes the time to read back the data
  from c++ to python. It is reported in milli seconds (ms).
- **solver powerflow time** corresponds only to the time spent in the solver 
  itself. It does not take into
  account any of the checking, nor the transfer of the data python side, nor the 
  computation of the initial state (done through DC approximation) etc. 
  It is reported in milli seconds (ms) as well.

There are two major differences between **grid2op 'backend.runpf' time** and **solver powerflow time**. In **grid2op 'backend.runpf' time**
the time to initialize the solver (usually with the DC approximation) is counted (it is not in **solver powerflow time**). Secondly,
in **grid2op 'backend.runpf' time** the time to read back the data is also included. This explain why **grid2op 'backend.runpf' time** is
stricly greater, for all benchmarks, than **solver powerflow time** (the closer it is, the better the implementation of the LightSimBackend)


First on an environment based on the IEEE case 14 grid:

============================  ======================  ===================================  ==========================
case14_sandbox                  grid2op speed (it/s)    grid2op 'backend.runpf' time (ms)    time in 'algo' (ms / pf)
============================  ======================  ===================================  ==========================
PP                                              80.8                              11                          3.03
PP (no numba)                                   64.2                              14.1                        6.13
PP (with lightsim)                              79.2                              11.3                        1.65
pypowsybl                                      361                                 2.43                       2.08
GS                                            2190                                 0.19                       0.131
GS synch                                      1620                                 0.348                      0.289
NR single (SLU)                               2720                                 0.0936                     0.0331
NR (SLU)                                      2680                                 0.0953                     0.0343
NR single (KLU)                               2980                                 0.0668                     0.00854
NR (KLU)                                      2960                                 0.068                      0.00903
NR single (KLU static pivot)                  3000                                 0.0658                     0.00739
NR (KLU static pivot)                         3010                                 0.0652                     0.00732
NR single (NICSLU\*)                          2940                                 0.0673                     0.00807
NR (NICSLU\*)                                 3000                                 0.0659                     0.0081
NR single (CKTSO\*)                           2990                                 0.0662                     0.00757
NR (CKTSO\*)                                  3010                                 0.0655                     0.00764
FDPF XB (SLU)                                 2930                                 0.0712                     0.0123
FDPF BX (SLU)                                 2840                                 0.0778                     0.0176
FDPF XB (KLU)                                 2970                                 0.0679                     0.00959
FDPF BX (KLU)                                 2950                                 0.0716                     0.0137
FDPF XB (NICSLU\*)                            2990                                 0.0674                     0.00969
FDPF BX (NICSLU\*)                            2950                                 0.0716                     0.0137
FDPF XB (CKTSO\*)                             2980                                 0.0677                     0.00948
FDPF BX (CKTSO\*)                             2960                                 0.0712                     0.0133
============================  ======================  ===================================  ==========================

From a grid2op perspective, lightsim2grid allows to compute up to ~3014 steps each second (column `grid2op speed`, row `NR (KLU static pivot)`) on the case14_sandbox and "only" ~81 for the default PandaPower Backend (column `grid2op speed`, row `PP`), leading to a speed up of **~37** (3014 / 81) in this case (lightsim2grid Backend is ~37 times faster than pandapower Backend when comparing grid2op speed).

When compared to powsybl (with the pypowsybl backend), lightsim2grid (with newton raphson) is around **~8.3** times faster (361 vs 3014).

For this environment there is no sensible difference in using `KLU` linear solver (rows `NR single (KLU)` or `NR (KLU)`) compared to using the SparseLU solver of Eigen (rows `NR single (SLU)` or `NR (SLU)`) (2685 vs 2960 iterations on the reported runs, might slightly vary across runs).

Linear solvers `KLU`, `NICSLU` and `CKTSO` achieve almost identical performances, at least we think the observed differences are within error margins.

The KLU static-pivot refactorization (row `NR (KLU static pivot)`) runs at 1.02x the speed of the corresponding plain KLU row (3014 vs 2960 iterations on the reported runs).

The KLU static-pivot refactorization (row `NR single (KLU static pivot)`) runs at 1.00x the speed of the corresponding plain KLU row (2999 vs 2985 iterations on the reported runs).

There are also very little differences between non distributed slack (`NR Single` rows) and distributed slack (`NR` rows) for the tested linear solvers.

Finally, the "fast decoupled" methods also lead to equivalent performances (compared to the Newton Raphson one) for almost all linear solvers.

For this environment, for lightsim2grid backend (and if we don't take into account the "agent time"), the computation time is vastly dominated by factor external to the powerflow solver. Indeed, doing a 'env.step' (column `grid2op speed (it/s)`) takes 0.332ms (`1. / 3014. * 1000.`) on average and on this 332 µs (or 0.332ms), only 7 µs are spent in the backend (column `time in 'algo' (ms / pf)`). Meaning that ~325 µs are spent in the grid2op extra layer or in the backend implementation in this case (`98%` of the computation time - `=325 / 332`- is external to the powerflow algorithm)


Then on an environment based on the IEEE case 118:

============================  ======================  ===================================  ==========================
neurips_2020_track2             grid2op speed (it/s)    grid2op 'backend.runpf' time (ms)    time in 'algo' (ms / pf)
============================  ======================  ===================================  ==========================
PP                                              72.4                               12.3                        4.14
PP (no numba)                                   57.5                               16                          7.78
PP (with lightsim)                              71.9                               12.5                        2.11
pypowsybl                                      196                                  4.68                       4.19
GS                                              93.8                               10.3                       10.2
GS synch                                        42.4                               23.2                       23.1
NR single (SLU)                               1260                                  0.461                      0.38
NR (SLU)                                      1260                                  0.458                      0.377
NR single (KLU)                               2310                                  0.121                      0.0492
NR (KLU)                                      2290                                  0.125                      0.0534
NR single (KLU static pivot)                  2380                                  0.112                      0.0404
NR (KLU static pivot)                         2410                                  0.109                      0.039
NR single (NICSLU\*)                          2370                                  0.113                      0.0418
NR (NICSLU\*)                                 2350                                  0.114                      0.0426
NR single (CKTSO\*)                           2380                                  0.111                      0.0408
NR (CKTSO\*)                                  2380                                  0.112                      0.04
FDPF XB (SLU)                                 2140                                  0.161                      0.0902
FDPF BX (SLU)                                 2100                                  0.171                      0.1
FDPF XB (KLU)                                 2250                                  0.142                      0.072
FDPF BX (KLU)                                 2210                                  0.15                       0.0797
FDPF XB (NICSLU\*)                            2240                                  0.141                      0.0698
FDPF BX (NICSLU\*)                            2230                                  0.147                      0.0778
FDPF XB (CKTSO\*)                             2260                                  0.139                      0.0695
FDPF BX (CKTSO\*)                             2240                                  0.146                      0.0769
============================  ======================  ===================================  ==========================

From a grid2op perspective, lightsim2grid allows to compute up to ~2408 steps each second (column `grid2op speed`, row `NR (KLU static pivot)`) on the neurips_2020_track2 and "only" ~72 for the default PandaPower Backend (column `grid2op speed`, row `PP`), leading to a speed up of **~33** (2408 / 72) in this case (lightsim2grid Backend is ~33 times faster than pandapower Backend when comparing grid2op speed).

When compared to powsybl (with the pypowsybl backend), lightsim2grid (with newton raphson) is around **~12.3** times faster (196 vs 2408).

For this environment there is a sensible difference in using `KLU` linear solver (rows `NR single (KLU)` or `NR (KLU)`) compared to using the SparseLU solver of Eigen (rows `NR single (SLU)` or `NR (SLU)`) (1261 vs 2286 iterations on the reported runs, might slightly vary across runs).

Linear solvers `KLU`, `NICSLU` and `CKTSO` achieve almost identical performances, at least we think the observed differences are within error margins.

The KLU static-pivot refactorization (row `NR (KLU static pivot)`) runs at 1.05x the speed of the corresponding plain KLU row (2408 vs 2286 iterations on the reported runs).

The KLU static-pivot refactorization (row `NR single (KLU static pivot)`) runs at 1.03x the speed of the corresponding plain KLU row (2377 vs 2309 iterations on the reported runs).

There are also very little differences between non distributed slack (`NR Single` rows) and distributed slack (`NR` rows) for the tested linear solvers.

Finally, the "fast decoupled" methods also lead to equivalent performances (compared to the Newton Raphson one) for almost all linear solvers.

For this environment, for lightsim2grid backend (and if we don't take into account the "agent time"), the computation time is vastly dominated by factor external to the powerflow solver. Indeed, doing a 'env.step' (column `grid2op speed (it/s)`) takes 0.415ms (`1. / 2408. * 1000.`) on average and on this 415 µs (or 0.415ms), only 39 µs are spent in the backend (column `time in 'algo' (ms / pf)`). Meaning that ~376 µs are spent in the grid2op extra layer or in the backend implementation in this case (`91%` of the computation time - `=376 / 415`- is external to the powerflow algorithm)


.. note:: The "solver powerflow time" reported for pandapower is obtained by summing, over the 1000 powerflow performed
    the `pandapower_backend._grid["_ppc"]["et"]` (the "estimated time" of the pandapower newton raphson computation)

    For the lightsim backend, the "solver powerflow time" corresponds to the average of the results of
    `LSGrid.get_computation_time()` function that, for each powerflow, returns the time spent in the algorithm
    uniquely (*eg* time inside the `nr_solver_klu.compute_pf()` function. In particular it do not count the time
    to initialize the vector `V` with the DC approximation nor the time taken to convert the lightsim2grid external modeling 
    to something that can be processed by the powerflow algorithm). This is a behaviour similar to the one of pandapower.

    For pypowsybl backend, the column `solver powerflow time (ms)` also counts the time to convert the data from the 
    iidm modeling to the data model used by the "Open Load Flow" powerflow solver.

More information
~~~~~~~~~~~~~~~~~

For all the benchmarks, the stopping criteria (of the solver, for each steps) is based on the maximum discrepency (at each bus) of the Kirchhoff Current Law's. 
The solver stops if this `tolerance` is under `1e-8` MVA (the unit of the `tol` argument of
:class:`lightsim2grid.lightSimBackend.LightSimBackend`).

For all "steps", the model is intialized with the "DC" (direct current) approximation before the AC powerflow is run. In these benchmark, only the timings
of the AC powerflow is reported in the column "`solver powerflow time (ms)`". This time is however included in the other columns.

These benchmarks mimic a typical behaviour in grid2op where in most cases the "agent" does nothing: between two consecutive steps, 
there is no modification of the topology. Only the injection (active and reactive power consumed and active generation as well as target voltage 
setpoint of generators are modified between two steps). The topology does not change, the tap of the transformers stay the same etc.

Finally, as opposed to pandapower Backend, lightsim2grid Backend is able to "recycle" partially some of its comptuation. Concretely this means, in this 
case, that the Ybus matrix is not recomputed at each steps (but computed only at the first one) for example. This can lead to some time savings in these
cases.

.. warning::
  For more information about what is actually done and the wordings used in this section, 
  you can consult the page :ref:`benchmark-deep-dive`


Differences
~~~~~~~~~~~~~~~~~~~
Using the same command, we report the maximum value of the differences when compared with the reference 
implementation which in this case is pandapower (this explain why pandapower always have a difference of 0.) for different 
output values :

- `aor` : the current flow (in Amps) at the origin side of each powerline
- `gen_p` : the generators active production values
- `gen_q`: the generators reactive production values

Note that only the maximum values (of the absolute differences) across all the steps (1000 for the IEEE case 14 and
1000 for the IEEE case 118)
and across all the lines (or generators) is displayed.

We report only the difference compared with the baseline which is pandapower (PP).

Here are the results for the IEEE case 14 (max over 1000 powerflows):

============================  ==============  ==============  ================
case14_sandbox (1000 iter)      Δ aor (amps)    Δ gen_p (MW)    Δ gen_q (MVAr)
============================  ==============  ==============  ================
PP (ref)                            0               0                 0
GS                                  0.000122        7.63e-06          7.63e-06
GS synch                            0.000122        7.63e-06          7.63e-06
NR single (SLU)                     0.000122        7.63e-06          7.63e-06
NR (SLU)                            0.000122        7.63e-06          7.63e-06
NR single (KLU)                     0.000122        7.63e-06          7.63e-06
NR (KLU)                            0.000122        7.63e-06          7.63e-06
NR single (KLU static pivot)        0.000122        7.63e-06          7.63e-06
NR (KLU static pivot)               0.000122        7.63e-06          7.63e-06
NR single (NICSLU\*)                0.000122        7.63e-06          7.63e-06
NR (NICSLU\*)                       0.000122        7.63e-06          7.63e-06
NR single (CKTSO\*)                 0.000122        7.63e-06          7.63e-06
NR (CKTSO\*)                        0.000122        7.63e-06          7.63e-06
FDPF XB (SLU)                       0.000122        7.63e-06          7.63e-06
FDPF BX (SLU)                       0.000122        7.63e-06          7.63e-06
FDPF XB (KLU)                       0.000122        7.63e-06          7.63e-06
FDPF BX (KLU)                       0.000122        7.63e-06          7.63e-06
FDPF XB (NICSLU\*)                  0.000122        7.63e-06          7.63e-06
FDPF BX (NICSLU\*)                  0.000122        7.63e-06          7.63e-06
FDPF XB (CKTSO\*)                   0.000122        7.63e-06          7.63e-06
FDPF BX (CKTSO\*)                   0.000122        7.63e-06          7.63e-06
============================  ==============  ==============  ================

.. note::

    Flows are here measured in amps (and not kA). The maximum difference of flows is approximately 0.1mA
    or 1e-4 A. This difference is totally neglectible on power transportation side where the current is usually
    around 1kA (1e3 A).

Here are the results for the IEEE case 118 (max over 1000 powerflows):

=================================  ==============  ==============  ================
neurips_2020_track2 (1000 iter)      Δ aor (amps)    Δ gen_p (MW)    Δ gen_q (MVAr)
=================================  ==============  ==============  ================
PP (ref)                                  0              0                 0
GS                                        6.1e-05        3.81e-06          3.05e-05
GS synch                                  6.1e-05        3.81e-06          3.05e-05
NR single (SLU)                           6.1e-05        0                 1.91e-06
NR (SLU)                                  6.1e-05        0                 1.91e-06
NR single (KLU)                           6.1e-05        0                 1.91e-06
NR (KLU)                                  6.1e-05        0                 1.91e-06
NR single (KLU static pivot)              6.1e-05        0                 1.91e-06
NR (KLU static pivot)                     6.1e-05        0                 1.91e-06
NR single (NICSLU\*)                      6.1e-05        0                 1.91e-06
NR (NICSLU\*)                             6.1e-05        0                 1.91e-06
NR single (CKTSO\*)                       6.1e-05        0                 1.91e-06
NR (CKTSO\*)                              6.1e-05        0                 1.91e-06
FDPF XB (SLU)                             6.1e-05        1.91e-06          1.91e-06
FDPF BX (SLU)                             6.1e-05        0                 3.81e-06
FDPF XB (KLU)                             6.1e-05        1.91e-06          1.91e-06
FDPF BX (KLU)                             6.1e-05        0                 3.81e-06
FDPF XB (NICSLU\*)                        6.1e-05        1.91e-06          1.91e-06
FDPF BX (NICSLU\*)                        6.1e-05        0                 3.81e-06
FDPF XB (CKTSO\*)                         6.1e-05        1.91e-06          1.91e-06
FDPF BX (CKTSO\*)                         6.1e-05        0                 3.81e-06
=================================  ==============  ==============  ================

As we can see on all the tables above, the difference when using lightsim and pandapower is rather
small, even when using a different algorithm to solve the powerflow (LS + GS corresponds to
using Gauss Seidel as opposed to using Newton Raphson solver)

When using Newton Raphson solvers, the difference in absolute values when using lightsim2grid compared
with using PandaPowerBackend is neglectible: less than 1e-06 in all cases (and 0.00 when comparing the
flows on the powerline for both environments).

.. note::
  The differences reported here are in comparison with pandapower. This is why there is 0. to 
  all the columns corresponding to the `PP (ref)` row.

Other benchmark
----------------

We have at our disposal different computers with different software / hardware.

From time to time, we benchmark grid2op and lightsim2grid. 
The results can be found in:

.. toctree::
  :maxdepth: 1
  :caption: For a laptop with a i7 of 2015 with a frequency of 2.70 GHz

  benchmark_solver/ubuntu_2004_dell/ls0.8.1_glop1.10.1
  benchmark_solver/ubuntu_2004_dell/ls0.8.0_glop1.10.0
  benchmark_solver/ubuntu_2004_dell/ls0.8.0_glop1.9.8

.. toctree::
  :maxdepth: 1
  :caption: For a laptop with a i7 of 2014 with a frequency of 3.0 GHz

  benchmark_solver/ubuntu_2004_server/ls0.8.1_glop1.10.1
  benchmark_solver/ubuntu_2004_server/ls0.8.1_glop1.10.1_py311
  benchmark_solver/ubuntu_2004_server/ls0.8.1_glop1.10.1_py312

.. toctree::
  :maxdepth: 1
  :caption: For a laptop with a ryzen 7 of 2020 with a frequency of 4.2 GHz

  benchmark_solver/windows_10_portable/ls0.8.1_glop1.9.7_py38
  benchmark_solver/windows_10_portable/ls0.8.1_glop1.9.6_py38
  benchmark_solver/windows_10_portable/ls0.8.1_glop1.9.5_py38
  
.. toctree::
  :maxdepth: 1
  :caption: For a desktop with a i7 of 2014 with a frequency of 4.00GHz

  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.10.0_py3.8
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.10.0_py3.9
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.10.1_py3.8
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.10.1_py3.9
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.9.0_py3.8
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.9.0_py3.9
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.9.1_py3.8
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.9.1_py3.9
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.9.2_py3.8
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.9.2_py3.9
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.9.3_py3.8
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.9.3_py3.9
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.9.4_py3.8
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.9.4_py3.9
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.9.5_py3.8
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.9.5_py3.9
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.9.6_py3.8
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.9.6_py3.9
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.9.7_py3.8
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.9.7_py3.9
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.9.8_py3.8
  benchmark_solver/ubuntu_2004_desktop/ls0.8.2_glop1.9.8_py3.9


.. note::
  Any contribution here is more than welcomed. You can write a github discussion here 
  https://github.com/Grid2Op/lightsim2grid/discussions/new?category=show-and-tell 
  and describe rapidly your setup and we'll make sure to include your benchmark in future release.

  Thanks !


Benchmarks of other lightsim2grid functions
--------------------------------------------

With lightsim2grid 0.5.5 some new feature has been introduced, which are the "security analysis" and the "comptuation 
of time series". 

The respective benchmarks are put in their respective section :ref:`sa_benchmarks` and :ref:`ts_benchmarks`. These 
classes allow to achieve a *15x* and even *100x* speed ups over grid2op (using lightsim2grid), for example 
allowing to perform 186 powerflow on the IEEE 118 in less than 3 ms.
