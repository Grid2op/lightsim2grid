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

- date: 2026-12-17 10:44  CET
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
- lightsim2grid version: 1.4.0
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
PP                                              81.6                              10.9                        3.03
PP (no numba)                                   65                                14                          6.07
PP (with lightsim)                              78.2                              11.4                        1.7
pypowsybl                                      402                                 2.15                       1.8
GS                                            2150                                 0.198                      0.134
GS synch                                      1580                                 0.363                      0.298
NR single (SLU)                               2640                                 0.102                      0.0337
NR (SLU)                                      2610                                 0.103                      0.0349
NR single (KLU)                               2920                                 0.0729                     0.00851
NR (KLU)                                      2890                                 0.0743                     0.00891
NR single (KLU static pivot)                  2940                                 0.0716                     0.00748
NR (KLU static pivot)                         2940                                 0.0716                     0.00784
NR single (NICSLU\*)                          2960                                 0.0718                     0.00825
NR (NICSLU\*)                                 2910                                 0.0726                     0.00829
NR single (CKTSO\*)                           2940                                 0.0719                     0.00794
NR (CKTSO\*)                                  2950                                 0.0713                     0.0078
FDPF XB (SLU)                                 2900                                 0.0772                     0.0126
FDPF BX (SLU)                                 2850                                 0.0826                     0.0183
FDPF XB (KLU)                                 2920                                 0.0744                     0.00998
FDPF BX (KLU)                                 2870                                 0.079                      0.0144
FDPF XB (NICSLU\*)                            2920                                 0.0741                     0.0101
FDPF BX (NICSLU\*)                            2900                                 0.0781                     0.0145
FDPF XB (CKTSO\*)                             2940                                 0.0737                     0.01
FDPF BX (CKTSO\*)                             2880                                 0.0785                     0.0142
============================  ======================  ===================================  ==========================

From a grid2op perspective, lightsim2grid allows to compute up to ~2956 steps each second (column `grid2op speed`, row `NR single (NICSLU\*)`) on the case14_sandbox and "only" ~82 for the default PandaPower Backend (column `grid2op speed`, row `PP`), leading to a speed up of **~36** (2956 / 82) in this case (lightsim2grid Backend is ~36 times faster than pandapower Backend when comparing grid2op speed).

When compared to powsybl (with the pypowsybl backend), lightsim2grid (with newton raphson) is around **~7.3** times faster (402 vs 2956).

For this environment there is no sensible difference in using `KLU` linear solver (rows `NR single (KLU)` or `NR (KLU)`) compared to using the SparseLU solver of Eigen (rows `NR single (SLU)` or `NR (SLU)`) (2611 vs 2886 iterations on the reported runs, might slightly vary across runs).

Linear solvers `KLU`, `NICSLU` and `CKTSO` achieve almost identical performances, at least we think the observed differences are within error margins.

The KLU static-pivot refactorization (row `NR (KLU static pivot)`) runs at 1.02x the speed of the corresponding plain KLU row (2944 vs 2886 iterations on the reported runs).

The KLU static-pivot refactorization (row `NR single (KLU static pivot)`) runs at 1.01x the speed of the corresponding plain KLU row (2938 vs 2924 iterations on the reported runs).

There are also very little differences between non distributed slack (`NR Single` rows) and distributed slack (`NR` rows) for the tested linear solvers.

Finally, the "fast decoupled" methods also lead to equivalent performances (compared to the Newton Raphson one) for almost all linear solvers.

For this environment, for lightsim2grid backend (and if we don't take into account the "agent time"), the computation time is vastly dominated by factor external to the powerflow solver. Indeed, doing a 'env.step' (column `grid2op speed (it/s)`) takes 0.338ms (`1. / 2956. * 1000.`) on average and on this 338 µs (or 0.338ms), only 8 µs are spent in the backend (column `time in 'algo' (ms / pf)`). Meaning that ~330 µs are spent in the grid2op extra layer or in the backend implementation in this case (`98%` of the computation time - `=330 / 338`- is external to the powerflow algorithm)


Then on an environment based on the IEEE case 118:

============================  ======================  ===================================  ==========================
neurips_2020_track2             grid2op speed (it/s)    grid2op 'backend.runpf' time (ms)    time in 'algo' (ms / pf)
============================  ======================  ===================================  ==========================
PP                                              72.6                               12.2                        4.14
PP (no numba)                                   57.1                               16.1                        7.84
PP (with lightsim)                              71.4                               12.6                        2.13
pypowsybl                                      195                                  4.7                        4.21
GS                                             100                                  9.64                       9.56
GS synch                                        44.3                               22.2                       22.1
NR single (SLU)                               1240                                  0.472                      0.382
NR (SLU)                                      1250                                  0.465                      0.378
NR single (KLU)                               2240                                  0.129                      0.0499
NR (KLU)                                      2220                                  0.134                      0.0538
NR single (KLU static pivot)                  2310                                  0.119                      0.0406
NR (KLU static pivot)                         2300                                  0.119                      0.0412
NR single (NICSLU\*)                          2280                                  0.122                      0.0419
NR (NICSLU\*)                                 2270                                  0.126                      0.0479
NR single (CKTSO\*)                           2330                                  0.118                      0.0404
NR (CKTSO\*)                                  2320                                  0.119                      0.0418
FDPF XB (SLU)                                 2070                                  0.173                      0.0936
FDPF BX (SLU)                                 2030                                  0.185                      0.106
FDPF XB (KLU)                                 2200                                  0.148                      0.0706
FDPF BX (KLU)                                 2150                                  0.157                      0.079
FDPF XB (NICSLU\*)                            2180                                  0.147                      0.069
FDPF BX (NICSLU\*)                            2170                                  0.154                      0.0775
FDPF XB (CKTSO\*)                             2220                                  0.145                      0.0681
FDPF BX (CKTSO\*)                             2170                                  0.154                      0.0764
============================  ======================  ===================================  ==========================

From a grid2op perspective, lightsim2grid allows to compute up to ~2333 steps each second (column `grid2op speed`, row `NR single (CKTSO\*)`) on the neurips_2020_track2 and "only" ~73 for the default PandaPower Backend (column `grid2op speed`, row `PP`), leading to a speed up of **~32** (2333 / 73) in this case (lightsim2grid Backend is ~32 times faster than pandapower Backend when comparing grid2op speed).

When compared to powsybl (with the pypowsybl backend), lightsim2grid (with newton raphson) is around **~11.9** times faster (195 vs 2333).

For this environment there is a sensible difference in using `KLU` linear solver (rows `NR single (KLU)` or `NR (KLU)`) compared to using the SparseLU solver of Eigen (rows `NR single (SLU)` or `NR (SLU)`) (1249 vs 2219 iterations on the reported runs, might slightly vary across runs).

Linear solvers `KLU`, `NICSLU` and `CKTSO` achieve almost identical performances, at least we think the observed differences are within error margins.

The KLU static-pivot refactorization (row `NR (KLU static pivot)`) runs at 1.04x the speed of the corresponding plain KLU row (2302 vs 2219 iterations on the reported runs).

The KLU static-pivot refactorization (row `NR single (KLU static pivot)`) runs at 1.03x the speed of the corresponding plain KLU row (2305 vs 2244 iterations on the reported runs).

There are also very little differences between non distributed slack (`NR Single` rows) and distributed slack (`NR` rows) for the tested linear solvers.

Finally, the "fast decoupled" methods also lead to equivalent performances (compared to the Newton Raphson one) for almost all linear solvers.

For this environment, for lightsim2grid backend (and if we don't take into account the "agent time"), the computation time is vastly dominated by factor external to the powerflow solver. Indeed, doing a 'env.step' (column `grid2op speed (it/s)`) takes 0.429ms (`1. / 2333. * 1000.`) on average and on this 429 µs (or 0.429ms), only 40 µs are spent in the backend (column `time in 'algo' (ms / pf)`). Meaning that ~388 µs are spent in the grid2op extra layer or in the backend implementation in this case (`91%` of the computation time - `=388 / 429`- is external to the powerflow algorithm)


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
