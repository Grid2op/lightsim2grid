# Copyright (c) 2026, RTE (https://www.rte-france.com)
# See AUTHORS.txt
# This Source Code Form is subject to the terms of the Mozilla Public License, version 2.0.
# If a copy of the Mozilla Public License, version 2.0 was not distributed with this file,
# you can obtain one at http://mozilla.org/MPL/2.0/.
# SPDX-License-Identifier: MPL-2.0
# This file is part of LightSim2grid, LightSim2grid implements a c++ backend targeting the Grid2Op platform.

"""The detailed topology (switches inside each substation) of
`init_from_pypowsybl`: read pypowsybl's node-breaker view and hand it to the
C++ model.

Two passes. `_aux_scan_detailed_topology` runs BEFORE the buses are numbered:
it reads the nodes, busbar sections and switches of every node-breaker voltage
level, which node every element terminal stands on there, and two things `_aux_add_buses` needs --
the capacity of each substation (the most buses any switch configuration can
make there) and the order in which the C++ projection will number the buses of
each voltage level, so that the bus-view buses get those local ids up front.
`_aux_add_detailed_topology` runs AFTER every element phase: it declares the
topology on the model, sets the node of every terminal, projects the switches
and checks that nothing moved -- the model's own reading of the switches must
put every element exactly where pypowsybl's bus view had put it.

A bus-breaker voltage level has no nodes: its substation is declared without
any, so it is BUS_BREAKER in the model too (its elements say on which bus they
are), and its switches, if it has some, are not read.
"""

import numpy as np
import pandas as pd

from ...lightsim2grid_cpp import SwitchKind  # type: ignore

_KIND_OF = {
    "BREAKER": int(SwitchKind.BREAKER),
    "DISCONNECTOR": int(SwitchKind.DISCONNECTOR),
    "LOAD_BREAK_SWITCH": int(SwitchKind.LOAD_BREAK_SWITCH),
}
_INTERNAL_CONNECTION = int(SwitchKind.INTERNAL_CONNECTION)

# (key, pypowsybl getter, side suffix, is a branch terminal)
_TERMINAL_TABLES = [
    ("gen", "get_generators", "", False),
    ("load", "get_loads", "", False),
    ("shunt", "get_shunt_compensators", "", False),
    ("svc", "get_static_var_compensators", "", False),
    ("storage", "get_batteries", "", False),
    ("line1", "get_lines", "1", True),
    ("line2", "get_lines", "2", True),
    ("trafo1", "get_2_windings_transformers", "1", True),
    ("trafo2", "get_2_windings_transformers", "2", True),
    ("vsc", "get_vsc_converter_stations", "", True),
    ("lcc", "get_lcc_converter_stations", "", True),
]


def _aux_detailed_topology_wanted(net, detailed_topology, buses_for_sub,
                                  fuse_zero_impedance_branches, convert_dangling_lines):
    """Resolve `init(..., detailed_topology=...)` to a bool, refusing the
    combinations the first version does not support."""
    if detailed_topology is None or detailed_topology is False:
        return False
    if isinstance(detailed_topology, str):
        if detailed_topology != "auto":
            raise ValueError(f"init_from_pypowsybl: detailed_topology must be True, False or \"auto\", "
                             f"not {detailed_topology!r}")
        if buses_for_sub or fuse_zero_impedance_branches or convert_dangling_lines:
            return False
        return _has_node_breaker(net)
    if detailed_topology is not True:
        raise ValueError(f"init_from_pypowsybl: detailed_topology must be True, False or \"auto\", "
                         f"not {detailed_topology!r}")
    if buses_for_sub:
        raise RuntimeError("init_from_pypowsybl: detailed_topology=True is not compatible with "
                           "buses_for_sub=True (legacy mode): a voltage level's switches span several "
                           "bus-view buses, so the substation must be the voltage level.")
    if fuse_zero_impedance_branches:
        raise RuntimeError("init_from_pypowsybl: detailed_topology=True is not compatible with "
                           "fuse_zero_impedance_branches=True (not supported yet).")
    if convert_dangling_lines:
        raise RuntimeError("init_from_pypowsybl: detailed_topology=True is not compatible with "
                           "convert_dangling_lines=True (not supported yet).")
    if not _has_node_breaker(net):
        raise RuntimeError("init_from_pypowsybl: detailed_topology=True, but no voltage level of this network is "
                           "node-breaker: it has no detailed topology to read. Use detailed_topology=\"auto\" "
                           "to read it only when there is one.")
    return True


def _has_node_breaker(net):
    vls = net.get_voltage_levels(all_attributes=True)
    return bool((vls["topology_kind"].astype(str) == "NODE_BREAKER").any())


class _DetailedTopologyScan:
    """What `_aux_scan_detailed_topology` read off the network. Every id here
    is what the C++ model will speak: substations in voltage-level order
    (`vl_pos`), nodes local to their voltage level, switches and busbar
    sections in their grid-wide order."""

    def __init__(self):
        self.vl_ids = None               # voltage level ids, in substation order
        self.nb_nodes = None             # one per voltage level
        self.bbs = None                  # DataFrame: vl_pos, node, name, bus (bus-view bus or "")
        self.switches = None             # DataFrame: vl_pos, node1, node2, kind, open, retained, fictitious, name
        self.terminals = {}              # key -> DataFrame indexed by element id: vl_pos, node, bus
        self.bus_key = None              # DataFrame indexed by bus-view bus id: key_group, key_idx
        self.bound_per_vl = None         # Series indexed by voltage level id


def _aux_scan_detailed_topology(net, sort_index):
    """Read the node-breaker view of every voltage level (see the module docstring)."""
    scan = _DetailedTopologyScan()

    vls = net.get_voltage_levels(all_attributes=True)
    if sort_index:
        vls = vls.sort_index()
    scan.vl_ids = list(vls.index)
    n_vl = len(scan.vl_ids)
    vl_pos = pd.Series(np.arange(n_vl), index=vls.index)
    is_nb = vls["topology_kind"].astype(str) == "NODE_BREAKER"
    nb_vls = set(vls.index[is_nb.values])
    nb_nodes = np.zeros(n_vl, dtype=int)

    # ---- node-breaker voltage levels: node count and internal connections ----
    # (the one per-voltage-level call; everything else is a bulk table)
    ic_rows = []
    for vl in vls.index[is_nb.values]:
        topo = net.get_node_breaker_topology(vl)
        if topo.nodes.shape[0] > 0:
            nb_nodes[vl_pos[vl]] = int(topo.nodes.index.max()) + 1
        for n1, n2 in topo.internal_connections[["node1", "node2"]].itertuples(index=False):
            ic_rows.append((int(vl_pos[vl]), int(n1), int(n2)))

    # ---- the terminals: which node each element end stands on ----
    branch_count = pd.Series(0, index=vls.index)
    feeder_count = pd.Series(0, index=vls.index)
    for key, getter, side, is_branch in _TERMINAL_TABLES:
        try:
            df = getattr(net, getter)(all_attributes=True)
        except TypeError:  # legacy pypowsybl
            df = getattr(net, getter)()
        if sort_index:
            df = df.sort_index()
        vl_col, node_col, bus_col = f"voltage_level{side}_id", f"node{side}", f"bus{side}_id"
        term = pd.DataFrame(index=df.index)
        term["vl_pos"] = vl_pos.reindex(df[vl_col].values).values
        term["bus"] = df[bus_col].astype(str).values if bus_col in df.columns else ""
        term["node"] = -1
        in_nb = df[vl_col].isin(nb_vls).values
        if node_col in df.columns:
            node = df[node_col].to_numpy(int)
            term.loc[in_nb & (node >= 0), "node"] = node[in_nb & (node >= 0)]
        scan.terminals[key] = term
        described = term["node"].values >= 0
        vl_of = df[vl_col].values[described]
        if described.any():
            per_vl = pd.Series(1, index=vl_of).groupby(level=0).sum()
            feeder_count[per_vl.index] += per_vl.values
            if is_branch:
                branch_count[per_vl.index] += per_vl.values

    # ---- busbar sections, in grid-wide order ----
    bbs_nb = net.get_busbar_sections(all_attributes=True)
    if sort_index:
        bbs_nb = bbs_nb.sort_index()
    bbs_nb = bbs_nb[bbs_nb["voltage_level_id"].isin(nb_vls)]
    bbs = pd.DataFrame({
        "vl_pos": vl_pos.reindex(bbs_nb["voltage_level_id"].values).values,
        "node": bbs_nb["node"].to_numpy(int),
        "name": bbs_nb.index.astype(str),
        "bus": bbs_nb["bus_id"].astype(str).values,
    })
    bbs["order"] = np.arange(bbs.shape[0])
    bbs = bbs.sort_values(["vl_pos", "order"], kind="mergesort").reset_index(drop=True)
    scan.bbs = bbs[["vl_pos", "node", "name", "bus"]]

    # ---- switches, in grid-wide order ----
    sw = net.get_switches(all_attributes=True)
    if sort_index:
        sw = sw.sort_index()
    rows = []
    for sw_id, r in sw[sw["voltage_level_id"].isin(nb_vls).values].iterrows():
        kind = _KIND_OF.get(str(r["kind"]))
        if kind is None:
            raise RuntimeError(f"init_from_pypowsybl: switch '{sw_id}' has an unknown kind {r['kind']!r}.")
        rows.append((int(vl_pos[r["voltage_level_id"]]), int(r["node1"]), int(r["node2"]), kind,
                     bool(r["open"]), bool(r["retained"]), bool(r["fictitious"]), str(sw_id), 0))
    for vp, n1, n2 in ic_rows:
        rows.append((vp, n1, n2, _INTERNAL_CONNECTION, False, False, False, "", 1))
    switches = pd.DataFrame(rows, columns=["vl_pos", "node1", "node2", "kind", "open", "retained",
                                           "fictitious", "name", "seq"])
    switches["order"] = np.arange(switches.shape[0])
    switches = switches.sort_values(["vl_pos", "seq", "order"], kind="mergesort").reset_index(drop=True)
    scan.switches = switches[["vl_pos", "node1", "node2", "kind", "open", "retained", "fictitious", "name"]]

    # a switch or a terminal may reference a node past the nodes table: the
    # count is whatever the highest reference needs
    highest = pd.Series(-1, index=np.arange(n_vl))
    for frame, cols in ((scan.switches, ["node1", "node2"]), (scan.bbs, ["node"])):
        if frame.shape[0] > 0:
            m = frame.groupby("vl_pos")[cols].max().max(axis=1)
            highest[m.index] = np.maximum(highest[m.index].values, m.values)
    for term in scan.terminals.values():
        t = term[term["node"] >= 0]
        if t.shape[0] > 0:
            m = t.groupby("vl_pos")["node"].max()
            highest[m.index] = np.maximum(highest[m.index].values, m.values)
    scan.nb_nodes = np.maximum(nb_nodes, highest.values + 1).astype(int)

    # ---- the projection order of the bus-view buses, and each substation's capacity ----
    # A component holding a busbar section is numbered first, by the section's
    # position; the others by the lowest node one of their terminals stands on
    # (exactly SubstationTopology::label's rule).
    with_bbs = scan.bbs[scan.bbs["bus"] != ""]
    key_bbs = with_bbs.reset_index().groupby("bus")["index"].min()
    term_all = pd.concat([t[(t["node"] >= 0) & (t["bus"] != "")][["bus", "node"]] for t in scan.terminals.values()])
    key_term = term_all.groupby("bus")["node"].min() if term_all.shape[0] > 0 else pd.Series(dtype=int)
    all_buses = key_bbs.index.union(key_term.index)
    bus_key = pd.DataFrame(index=all_buses)
    bus_key["key_group"] = 1
    bus_key["key_idx"] = key_term.reindex(all_buses).fillna(0).astype(int)
    bus_key.loc[key_bbs.index, "key_group"] = 0
    bus_key.loc[key_bbs.index, "key_idx"] = key_bbs.values
    # a bus-breaker voltage level has no projection to agree with: in the order of its
    # bus-breaker buses, of which there are as many as buses it can hold
    bbv = net.get_bus_breaker_view_buses()
    if sort_index:
        bbv = bbv.sort_index()
    bbv = bbv[~bbv["voltage_level_id"].isin(nb_vls)]
    bbv = bbv.assign(key_group=0, key_idx=np.arange(bbv.shape[0]))
    in_bus = bbv[bbv["bus_id"].astype(str) != ""].drop_duplicates("bus_id").set_index("bus_id")
    scan.bus_key = pd.concat([bus_key.drop(index=in_bus.index, errors="ignore"), in_bus[["key_group", "key_idx"]]])

    # every bus holds a busbar section or a branch terminal, and a feeder
    n_bbs_per_vl = scan.bbs.groupby("vl_pos").size().reindex(np.arange(n_vl)).fillna(0).astype(int)
    bound = np.minimum(n_bbs_per_vl.values + branch_count.values, feeder_count.values)
    n_bb_buses = bbv.groupby("voltage_level_id").size().reindex(vls.index).fillna(0).astype(int)
    scan.bound_per_vl = pd.Series(np.maximum(np.where(is_nb.values, bound, n_bb_buses.values), 1), index=vls.index)
    return scan


def _aux_terminal_state(model):
    """(connected, bus) of every terminal, to check a projection against."""
    res = {}
    res["load"] = [(el.connected, el.bus_id) for el in model.get_loads()]
    res["gen"] = [(el.connected, el.bus_id) for el in model.get_generators()]
    res["shunt"] = [(el.connected, el.bus_id) for el in model.get_shunts()]
    res["svc"] = [(el.connected, el.bus_id) for el in model.get_svcs()]
    res["storage"] = [(el.connected, el.bus_id) for el in model.get_storages()]
    res["line"] = [(el.connected1, el.bus1_id, el.connected2, el.bus2_id) for el in model.get_lines()]
    res["trafo"] = [(el.connected1, el.bus1_id, el.connected2, el.bus2_id) for el in model.get_trafos()]
    res["hvdc"] = [(el.connected1, el.bus1_id, el.connected2, el.bus2_id) for el in model.get_dclines()]
    return res


def _aux_add_detailed_topology(model, scan, df_gen, df_load, df_line, df_trafo, df_shunt, df_svc,
                               df_dc, df_batt, hvdc_sub_from_id, hvdc_sub_to_id,
                               olf_rules=False):
    """Declare the scanned topology on `model`, set every terminal's node,
    project the switches and check that nothing moved.

    `olf_rules`: the loader applied OpenLoadFlow's rules (the lines and transformers with both ends on
    one bus are out), the projections have to do the same."""
    sw = scan.switches
    bbs = scan.bbs
    model.init_detailed_topology(
        np.asarray(scan.nb_nodes, dtype=np.int32),
        bbs["vl_pos"].to_numpy(np.int32), bbs["node"].to_numpy(np.int32),
        sw["vl_pos"].to_numpy(np.int32), sw["node1"].to_numpy(np.int32), sw["node2"].to_numpy(np.int32),
        [int(k) for k in sw["kind"].values],
        [bool(o) for o in sw["open"].values],
        [bool(r) for r in sw["retained"].values],
        [bool(f) for f in sw["fictitious"].values])
    model.set_switch_names([str(n) for n in sw["name"].values])
    model.set_busbar_section_names([str(n) for n in bbs["name"].values])

    def nodes_of(key, index):
        return scan.terminals[key]["node"].reindex(index).fillna(-1).to_numpy(np.int32)

    model.set_gen_to_node_id(nodes_of("gen", df_gen.index))
    model.set_load_to_node_id(nodes_of("load", df_load.index))
    model.set_shunt_to_node_id(nodes_of("shunt", df_shunt.index))
    model.set_svc_to_node_id(nodes_of("svc", df_svc.index))
    model.set_storage_to_node_id(nodes_of("storage", df_batt.index))
    model.set_line_to_node1_id(nodes_of("line1", df_line.index))
    model.set_line_to_node2_id(nodes_of("line2", df_line.index))
    model.set_trafo_to_node1_id(nodes_of("trafo1", df_trafo.index))
    model.set_trafo_to_node2_id(nodes_of("trafo2", df_trafo.index))
    if df_dc.shape[0] > 0:
        stations = pd.concat([scan.terminals["vsc"], scan.terminals["lcc"]])["node"]
        model.set_dcline_to_sub1_id(np.asarray(hvdc_sub_from_id, dtype=np.int32))
        model.set_dcline_to_sub2_id(np.asarray(hvdc_sub_to_id, dtype=np.int32))
        model.set_dcline_to_node1_id(stations.reindex(df_dc["converter_station1_id"].values).fillna(-1).to_numpy(np.int32))
        model.set_dcline_to_node2_id(stations.reindex(df_dc["converter_station2_id"].values).fillna(-1).to_numpy(np.int32))

    # the model's own reading of the switches must put every element exactly
    # where pypowsybl's bus view put it: that is the check of the rule
    model.set_projection_discards_same_bus_branches(olf_rules)
    before = _aux_terminal_state(model)
    model.project_switches()
    after = _aux_terminal_state(model)
    diffs = []
    for key in before:
        for el_id, (b, a) in enumerate(zip(before[key], after[key])):
            if b != a:
                diffs.append(f"{key} {el_id}: bus view {b} but switches {a}")
    if diffs:
        shown = "\n  ".join(diffs[:10])
        raise RuntimeError(
            f"init_from_pypowsybl: the switch positions of the grid put {len(diffs)} element(s) "
            "on a different bus than pypowsybl's bus view (connected, bus id); the loader and "
            "pypowsybl disagree on which components are buses, please report it with the grid:\n  "
            f"{shown}")
