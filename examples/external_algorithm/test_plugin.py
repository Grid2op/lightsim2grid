#!/usr/bin/env python3
"""Smoke-test for the DummyExternal solver plugin.

Build the plugin first:
    cd examples/external_algorithm
    mkdir build && cd build
    cmake ..
    make  (or: cmake --build . --config Release on Windows)

The plugin's CMakeLists.txt automatically matches whatever -march=native /
-O3 the installed lightsim2grid_core was built with (see
examples/cmake/MatchLightsim2gridBuildFlags.cmake and
docs/solver_plugin.rst) -- this is required, not just a performance nicety:
lightsim2grid_core and this plugin are separate shared libraries, and a
mismatched -march=native changes Eigen's alignment assumptions, so an Eigen
object allocated in one and freed in the other silently corrupts the heap.
Nothing to do here unless you're hand-rolling your own build system instead
of the provided CMakeLists.txt.

Then run:
    python test_plugin.py
"""
import platform
import pathlib

import lightsim2grid
from lightsim2grid.lightsim2grid_cpp import LSGrid, AlgorithmType


def find_plugin():
    build = pathlib.Path(__file__).parent / "build"
    if platform.system() == "Windows":
        candidates = [
            build / "Release" / "dummy_solver.dll",
            build / "dummy_solver.dll",
        ]
    else:
        candidates = [build / "libdummy_solver.so"]
    for p in candidates:
        if p.exists():
            return str(p)
    raise FileNotFoundError(
        f"Plugin not found (tried {[str(c) for c in candidates]}). "
        "Build it first (see CMakeLists.txt)."
    )


# ------------------------------------------------------------------
# Load the plugin
# ------------------------------------------------------------------
plugin_path = find_plugin()
lightsim2grid.load_algorithm_plugin(plugin_path)
print("Plugin loaded successfully.")

# ------------------------------------------------------------------
# Verify registration
# ------------------------------------------------------------------
gm = LSGrid()
names = gm.available_algorithm_names()
assert "DummyExternal" in names, f"DummyExternal not in {names}"
print(f"Registered solvers: {sorted(names)}")

# ------------------------------------------------------------------
# Change to the plugin solver
# ------------------------------------------------------------------
gm.change_algorithm("DummyExternal")
assert gm.get_algo_type() == AlgorithmType.Custom, \
    f"Expected AlgorithmType.Custom, got {gm.get_algo_type()}"
print("change_algorithm('DummyExternal') OK — solver type is Custom as expected.")

# ------------------------------------------------------------------
# An outer-loop resume point (LSGrid.set_outer_resume_point) and a plugin
# that runs no outer loop: none to get, none to set, and one set before the
# plugin was selected is dropped by its solve
# ------------------------------------------------------------------
import warnings  # noqa: E402

import numpy as np  # noqa: E402
import pandapower.networks as pn  # noqa: E402
from lightsim2grid.network import init_from_pandapower  # noqa: E402

with warnings.catch_warnings():
    warnings.filterwarnings("ignore")
    grid = init_from_pandapower(pn.case14())
grid.change_algorithm("NROuter_SparseLU")
V0 = np.full(grid.total_bus(), 1.04 + 0j)
V = grid.ac_pf(V0, 30, 1e-8)
assert V.size > 0, grid.get_algo().get_error()
point = grid.get_outer_resume_point()
assert point is not None

grid.set_outer_resume_point(point)
grid.change_algorithm("DummyExternal")
assert not grid.get_algo().supports_outer_loops()
assert grid.get_outer_resume_point() is None
assert grid.has_outer_resume_point()  # the selection keeps it, the solve drops it
try:
    grid.set_outer_resume_point(point)
except RuntimeError:
    pass
else:
    raise AssertionError("set_outer_resume_point accepted a point for an algorithm without outer loops")
grid.set_outer_resume_point(None)  # clearing is always fine
assert not grid.has_outer_resume_point()

# a point set before the plugin was selected: its solve drops it
grid.change_algorithm("NROuter_SparseLU")
grid.set_outer_resume_point(point)
grid.change_algorithm("DummyExternal")
V_dummy = grid.ac_pf(V0, 30, 1e-8)
assert V_dummy.size > 0
assert not grid.has_outer_resume_point()
assert grid.get_outer_resume_point() is None
print("resume point with an algorithm without outer loops OK.")

print("All checks passed.")
