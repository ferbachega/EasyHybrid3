"""Tests for the pure decision logic of Adaptive Umbrella Sampling
(src/ehbackend/p_methods/adaptive_umbrella_sampling.py -- see the plan for
full context). These exercise _adequate_bins/_new_force_constant/_decide_actions
against small synthetic stats()/overlap_1d() snapshots (plain dicts/tuples,
no real MD, no file I/O) -- fast and deterministic. The orchestration class
itself (AdaptiveUmbrellaSampling.run(), which drives real UmbrellaSampling
MD runs) is exercised live, not here -- see the case-study script.

Importing the module needs pDynamo3 (umbrella_sampling.py/wham.py import
pBabel/pMolecule at module level, even though the three functions tested
below never touch them), so this follows the same pDynamo3-import-guard
convention as the rest of this project's p_methods-level tests.
"""
import os
import sys

import pytest

_PDYNAMO = os.environ.get("PDYNAMO3_HOME", os.path.expanduser("~/programs/pDynamo3"))
if _PDYNAMO not in sys.path:
    sys.path.insert(0, _PDYNAMO)
if not os.getenv("PDYNAMO3_PARAMETERS"):
    os.environ["PDYNAMO3_PARAMETERS"] = os.path.join(_PDYNAMO, "parameters")
if not os.getenv("PDYNAMO3_SCRATCH"):
    os.environ["PDYNAMO3_SCRATCH"] = os.path.join(_PDYNAMO, "scratch")

pytest.importorskip("pCore")

from ehbackend.p_methods.adaptive_umbrella_sampling import (  # noqa: E402
    _adequate_bins, _apply_raise_cap, _build_restraint, _decide_actions, _decide_deviations_2d,
    _decide_insertions_2d, _new_force_constant, _plan_renumbered_insertions,
)
from ehbackend.us_data import USRun  # noqa: E402


# ============================================================================ _adequate_bins

def test_adequate_bins_starts_at_base_when_already_fine():
    # . range 10, base 60 bins -> bin width ~0.167; half the (coarse) std
    # . 1.0 is 0.5, well above the bin width already -- no doubling needed.
    assert _adequate_bins(lo=0.0, hi=10.0, min_std=1.0, base=60) == 60


def test_adequate_bins_doubles_for_a_sharp_distribution():
    # . A narrow window (std 1.0) over a wide range (0-100) needs a much
    # . finer histogram than the base to resolve its overlap with a
    # . neighbour meaningfully -- chosen so the cap itself isn't the
    # . binding constraint (bins ~200 comfortably clears a 2000 cap).
    bins = _adequate_bins(lo=0.0, hi=100.0, min_std=1.0, base=60, cap=2000)
    assert bins > 60
    assert (100.0 - 0.0) / bins <= 0.5 * 1.0 + 1e-9


def test_adequate_bins_respects_the_cap():
    bins = _adequate_bins(lo=0.0, hi=1000.0, min_std=1e-6, base=60, cap=256)
    assert bins == 256


def test_adequate_bins_handles_degenerate_input():
    assert _adequate_bins(lo=0.0, hi=0.0, min_std=1.0) == 60  # . hi <= lo
    assert _adequate_bins(lo=0.0, hi=10.0, min_std=0.0) == 60  # . std <= 0
    assert _adequate_bins(lo=0.0, hi=10.0, min_std=None) == 60  # . no data yet


# ============================================================================ _new_force_constant

def test_new_force_constant_matches_the_worked_example():
    # . The user's own Section 2 example: xi0=2.00, mean=2.30, sigma=0.15,
    # . k_old=100 -> D=2.0 -> k_new = 100*[1+0.5*(2.0-0.5)] = 175.
    D_i = abs(2.30 - 2.00) / 0.15
    k_new = _new_force_constant(k_old=100.0, D_i=D_i, d_tolerance=0.5, alpha=0.5, k_max_factor=10.0)
    assert D_i == pytest.approx(2.0, abs=1e-9)
    assert k_new == pytest.approx(175.0, abs=1e-6)


def test_new_force_constant_never_raises_below_tolerance():
    # . D_i at or under D_tolerance -> max(0, D_i - D_tol) == 0 -> factor 1.
    assert _new_force_constant(k_old=50.0, D_i=0.3, d_tolerance=0.5, alpha=0.5, k_max_factor=1.5) == 50.0
    assert _new_force_constant(k_old=50.0, D_i=0.5, d_tolerance=0.5, alpha=0.5, k_max_factor=1.5) == 50.0


def test_new_force_constant_is_capped_per_update():
    # . A huge D_i would ask for a much bigger factor than k_max_factor
    # . allows -- capped at k_max_factor * k_old exactly.
    k_new = _new_force_constant(k_old=10.0, D_i=100.0, d_tolerance=0.5, alpha=0.5, k_max_factor=1.5)
    assert k_new == pytest.approx(15.0, abs=1e-9)


# ============================================================================ _apply_raise_cap
#
# Reproduces the real failure a live run exposed: a window whose production
# phase never got to equilibrate (equilibrationSteps=0 for that user's run)
# kept drifting from its target regardless of k -- each iteration's D_i was
# still above d_tolerance, so _decide_actions kept flagging it, and k_max_factor
# compounded every single iteration (1000 -> 7593.75 after 5 iterations,
# exactly 1000*1.5**5) without ever converging. _apply_raise_cap is the
# safeguard: once a window's (or, in 2D, a window+component's) lifetime raise
# count hits the cap, drop it from what gets acted on and warn once instead of
# escalating forever.

def test_apply_raise_cap_passes_through_items_under_the_cap():
    items = [("w0", 1.2), ("w1", 0.9)]
    actionable, newlyCapped = _apply_raise_cap(items, lambda it: it[0], raiseCounts={"w0": 2}, cappedWarned=set(), maxRaises=4)
    assert actionable == items
    assert newlyCapped == []


def test_apply_raise_cap_drops_an_item_at_the_cap_and_warns_once():
    raiseCounts = {"w0": 4}
    cappedWarned = set()
    actionable, newlyCapped = _apply_raise_cap([("w0", 2.0), ("w1", 0.9)], lambda it: it[0],
                                                raiseCounts, cappedWarned, maxRaises=4)
    assert actionable == [("w1", 0.9)]
    assert newlyCapped == ["w0"]
    assert cappedWarned == {"w0"}

    # . Same window flagged again next iteration (still drifting) -- dropped
    # . again, but NOT re-reported (cappedWarned already has it).
    actionable2, newlyCapped2 = _apply_raise_cap([("w0", 2.1)], lambda it: it[0], raiseCounts, cappedWarned, maxRaises=4)
    assert actionable2 == []
    assert newlyCapped2 == []


def test_apply_raise_cap_does_not_mutate_raise_counts():
    # . _apply_raise_cap only decides; incrementing the count for items
    # . actually acted on is the caller's job (some actionable items can
    # . still be dropped later downstream, e.g. by a budget check).
    raiseCounts = {"w0": 3}
    _apply_raise_cap([("w0", 1.0)], lambda it: it[0], raiseCounts, set(), maxRaises=4)
    assert raiseCounts == {"w0": 3}


def test_apply_raise_cap_keys_2d_items_by_window_and_component():
    # . 2D's count key is (window, component) -- RC1 and RC2 of the same
    # . window are capped independently.
    raiseCounts = {(("w0",), 0): 4}
    actionable, newlyCapped = _apply_raise_cap(
        [(("w0",), 0, 2.0), (("w0",), 1, 1.5)], lambda it: (it[0], it[1]), raiseCounts, set(), maxRaises=4)
    assert actionable == [(("w0",), 1, 1.5)]
    assert newlyCapped == [(("w0",), 0)]


# ============================================================================ _decide_actions

def _stats(entries):
    """ entries: { key: (n, mean, std, target) } -> USRun.stats()-shaped dict. """
    return { key: {"n": n, "mean": [mean], "std": [std], "target": [target]}
             for key, (n, mean, std, target) in entries.items() }


def test_decide_actions_flags_a_mis_centred_window():
    stats = _stats({ (0,): (50, 2.30, 0.15, 2.00) })  # . D = 2.0, well above 0.5
    toRaise, toInsert = _decide_actions(stats, targets={(0,): 2.00}, forces={(0,): 100.0},
                                         overlap_pairs=[], d_tolerance=0.5, overlap_tolerance=0.03)
    assert len(toRaise) == 1
    assert toRaise[0][0] == (0,)
    assert toRaise[0][1] == pytest.approx(2.0, abs=1e-9)
    assert toInsert == []


def test_decide_actions_ignores_a_well_centred_window():
    stats = _stats({ (0,): (50, 2.02, 0.15, 2.00) })  # . D ~ 0.13, under tolerance
    toRaise, _ = _decide_actions(stats, targets={(0,): 2.00}, forces={(0,): 100.0},
                                  overlap_pairs=[], d_tolerance=0.5, overlap_tolerance=0.03)
    assert toRaise == []


def test_decide_actions_skips_windows_with_no_samples_yet():
    stats = _stats({ (0,): (0, 0.0, 0.0, 2.00) })
    toRaise, _ = _decide_actions(stats, targets={(0,): 2.00}, forces={(0,): 100.0},
                                  overlap_pairs=[], d_tolerance=0.5, overlap_tolerance=0.03)
    assert toRaise == []


def test_decide_actions_inserts_a_window_at_the_midpoint_of_a_low_overlap_pair():
    stats = _stats({ (0,): (50, 0.0, 1.0, 0.0), (1,): (50, 10.0, 1.0, 10.0) })
    targets = {(0,): 0.0, (1,): 10.0}
    forces = {(0,): 100.0, (1,): 140.0}
    _, toInsert = _decide_actions(stats, targets, forces, overlap_pairs=[((0,), (1,), 0.01)],
                                   d_tolerance=0.5, overlap_tolerance=0.03)
    assert len(toInsert) == 1
    a, b, targetMid, kNew = toInsert[0]
    assert (a, b) == ((0,), (1,))
    assert targetMid == pytest.approx(5.0, abs=1e-9)
    assert kNew == pytest.approx(120.0, abs=1e-9)  # . average of the two neighbours' own k


def test_decide_actions_leaves_well_overlapping_pairs_alone():
    stats = _stats({ (0,): (50, 0.0, 1.0, 0.0), (1,): (50, 2.0, 1.0, 2.0) })
    targets = {(0,): 0.0, (1,): 2.0}
    forces = {(0,): 100.0, (1,): 100.0}
    _, toInsert = _decide_actions(stats, targets, forces, overlap_pairs=[((0,), (1,), 0.5)],
                                   d_tolerance=0.5, overlap_tolerance=0.03)
    assert toInsert == []


def test_decide_actions_both_triggers_fire_independently_in_one_snapshot():
    """ A gap AND a mis-centred window, unrelated to each other -- both
    actions are returned from the same snapshot (independent, complementary
    triggers; see the module docstring). """
    stats = _stats({
        (0,): (50, 0.0, 1.0, 0.0),      # . well centred
        (1,): (50, 12.0, 1.0, 10.0),    # . D = 2.0 -> needs raising
    })
    targets = {(0,): 0.0, (1,): 10.0}
    forces = {(0,): 100.0, (1,): 100.0}
    toRaise, toInsert = _decide_actions(stats, targets, forces, overlap_pairs=[((0,), (1,), 0.0)],
                                         d_tolerance=0.5, overlap_tolerance=0.03)
    assert len(toRaise) == 1 and toRaise[0][0] == (1,)
    assert len(toInsert) == 1 and toInsert[0][:2] == ((0,), (1,))


# ============================================================================ 2D: grid_axes

class _FakeRun:
    """ Minimal stand-in for USRun -- grid_axes() only reads .keys and
    .target(key), so this avoids needing real files on disk (a synthetic,
    possibly non-contiguous-index window set, same as an adaptively-grown
    2D run would have). """
    def __init__(self, targetsByKey):
        self._targets = targetsByKey
        self.keys = list(targetsByKey)

    def target(self, key):
        return self._targets.get(key)


def test_grid_axes_dense_grid_groups_by_value():
    # . A plain 2x3 grid: RC1 in {0.0, 10.0}, RC2 in {0.0, 5.0, 10.0}.
    targets = { (i, j): (float(i * 10), float(j * 5)) for i in range(2) for j in range(3) }
    run = _FakeRun(targets)
    constantRC1, constantRC2 = USRun.grid_axes(run)
    assert sorted(constantRC1.keys()) == [0.0, 10.0]
    assert sorted(constantRC2.keys()) == [0.0, 5.0, 10.0]
    assert len(constantRC1[0.0]) == 3  # . one row, 3 windows varying RC2
    assert len(constantRC2[0.0]) == 2  # . one column, 2 windows varying RC1
    # . rows/columns are sorted along the OTHER axis.
    assert [targets[k][1] for k in constantRC1[0.0]] == [0.0, 5.0, 10.0]


def test_grid_axes_non_contiguous_index_still_groups_correctly():
    # . Same 2x2 grid as a normal scan, PLUS one point inserted with a fresh,
    # . non-contiguous index (5, 7) at RC1=0.0 (same row as (0,0)/(0,1)) --
    # . the whole point of value-based (not index-based) grouping.
    targets = {
        (0, 0): (0.0, 0.0), (0, 1): (0.0, 10.0),
        (1, 0): (10.0, 0.0), (1, 1): (10.0, 10.0),
        (5, 7): (0.0, 5.0),
    }
    run = _FakeRun(targets)
    constantRC1, _ = USRun.grid_axes(run)
    row0 = constantRC1[0.0]
    assert set(row0) == {(0, 0), (5, 7), (0, 1)}
    assert [targets[k][1] for k in row0] == [0.0, 5.0, 10.0]  # . sorted along RC2


# ============================================================================ 2D: _decide_deviations_2d

def test_decide_deviations_2d_flags_only_the_drifting_component():
    stats = { (0, 0): {"n": 50, "mean": [0.0, 12.0], "std": [1.0, 1.0], "target": [0.0, 10.0]} }
    out = _decide_deviations_2d(stats, d_tolerance=0.5, dims=2)
    assert len(out) == 1
    key, component, D_i = out[0]
    assert key == (0, 0) and component == 1  # . RC2 (index 1) is the one that drifted
    assert D_i == pytest.approx(2.0, abs=1e-9)


def test_decide_deviations_2d_can_flag_both_components():
    stats = { (0, 0): {"n": 50, "mean": [3.0, -3.0], "std": [1.0, 1.0], "target": [0.0, 0.0]} }
    out = _decide_deviations_2d(stats, d_tolerance=0.5, dims=2)
    assert {c for _k, c, _d in out} == {0, 1}


# ============================================================================ 2D: _decide_insertions_2d

def _grid_2x2():
    targets = {(0, 0): (0.0, 0.0), (0, 1): (0.0, 10.0), (1, 0): (10.0, 0.0), (1, 1): (10.0, 10.0)}
    forces = {k: (100.0, 100.0) for k in targets}
    return targets, forces


def test_decide_insertions_2d_point_mode_inserts_exactly_the_gap():
    targets, forces = _grid_2x2()
    pairs = [((0, 0), (0, 1), 0.01)]  # . low overlap along RC2, within row RC1=0.0
    actions = _decide_insertions_2d(targets, forces, pairs, {}, {}, overlap_tolerance=0.03, insertion_mode="point")
    assert len(actions) == 1
    a = actions[0]
    assert a["mode"] == "point"
    assert a["target"] == pytest.approx((0.0, 5.0))
    assert a["k"] == pytest.approx((100.0, 100.0))
    assert a["start"] in ((0, 0), (0, 1))


def test_decide_insertions_2d_ignores_pairs_at_or_above_tolerance():
    targets, forces = _grid_2x2()
    pairs = [((0, 0), (0, 1), 0.5)]
    actions = _decide_insertions_2d(targets, forces, pairs, {}, {}, overlap_tolerance=0.03, insertion_mode="point")
    assert actions == []


def test_decide_insertions_2d_row_column_spans_every_existing_column():
    targets, forces = _grid_2x2()
    run = _FakeRun(targets)
    constantRC1, constantRC2 = USRun.grid_axes(run)
    # . Gap along RC1 (same RC2=0.0) between the two rows -> a whole new ROW.
    pairs = [((0, 0), (1, 0), 0.01)]
    actions = _decide_insertions_2d(targets, forces, pairs, constantRC1, constantRC2,
                                     overlap_tolerance=0.03, insertion_mode="row_column")
    assert len(actions) == 1
    action = actions[0]
    assert action["mode"] == "row_column" and action["axis"] == 0
    assert action["value"] == pytest.approx(5.0)
    # . one point per EXISTING distinct RC2 value (0.0 and 10.0), not just the
    # . one column that triggered it.
    assert sorted(p["target"][1] for p in action["points"]) == pytest.approx([0.0, 10.0])
    assert all(p["target"][0] == pytest.approx(5.0) for p in action["points"])


def test_decide_insertions_2d_row_column_deduplicates_same_boundary():
    """ Both columns (RC2=0.0 and RC2=10.0) flag the SAME RC1 gap (the
    expected case on a uniform grid: spacing is the same regardless of the
    other coordinate) -- must collapse into ONE new row, not two. """
    targets, forces = _grid_2x2()
    run = _FakeRun(targets)
    constantRC1, constantRC2 = USRun.grid_axes(run)
    pairs = [((0, 0), (1, 0), 0.01), ((0, 1), (1, 1), 0.02)]
    actions = _decide_insertions_2d(targets, forces, pairs, constantRC1, constantRC2,
                                     overlap_tolerance=0.03, insertion_mode="row_column")
    assert len(actions) == 1
    assert len(actions[0]["points"]) == 2  # . still one point per existing column


def test_decide_insertions_2d_row_column_column_case():
    targets, forces = _grid_2x2()
    run = _FakeRun(targets)
    constantRC1, constantRC2 = USRun.grid_axes(run)
    # . Gap along RC2 (same RC1=0.0) -> a whole new COLUMN.
    pairs = [((0, 0), (0, 1), 0.01)]
    actions = _decide_insertions_2d(targets, forces, pairs, constantRC1, constantRC2,
                                     overlap_tolerance=0.03, insertion_mode="row_column")
    assert len(actions) == 1
    action = actions[0]
    assert action["mode"] == "row_column" and action["axis"] == 1
    assert sorted(p["target"][0] for p in action["points"]) == pytest.approx([0.0, 10.0])
    assert all(p["target"][1] == pytest.approx(5.0) for p in action["points"])


# ============================================================================ 2D: _build_restraint

def test_build_restraint_dihedral():
    from pMolecule import RestraintDihedral
    rc = {"rc_type": "dihedral", "ATOMS": [0, 1, 2, 3]}
    restraint = _build_restraint(rc, target=123.4, forceConstant=0.05)
    assert isinstance(restraint, RestraintDihedral)
    assert restraint.energyModel.lowEquilibriumValue == pytest.approx(123.4)


def test_build_restraint_simple_distance():
    from pMolecule import RestraintDistance
    rc = {"rc_type": "simple_distance", "ATOMS": [0, 1]}
    restraint = _build_restraint(rc, target=2.5, forceConstant=600.0)
    assert isinstance(restraint, RestraintDistance)
    assert restraint.energyModel.lowEquilibriumValue == pytest.approx(2.5)


def test_build_restraint_advanced_rc_list():
    from pMolecule import RestraintMultipleDistance
    rc = {"RC": [["C1", 0, "C2", 1, 1.0, 1.5], ["C2", 1, "C3", 2, -1.0, 1.5]]}
    restraint = _build_restraint(rc, target=0.0, forceConstant=50.0)
    assert isinstance(restraint, RestraintMultipleDistance)


def test_build_restraint_unknown_type_raises():
    with pytest.raises(ValueError):
        _build_restraint({"rc_type": "nonsense", "ATOMS": [0, 1]}, target=0.0, forceConstant=1.0)


# ============================================================================ _plan_renumbered_insertions

def _apply_plan(orderedKeys, renameOps, newWindowOps):
    """ Simulates executing a plan against a dict {index: "label"} (the
    on-disk "files", one per window) the same way _shift_window_index/
    _mini_run would -- renameOps in the exact order given (never
    reordered: this is the part that actually proves the order is safe,
    not just that the final bookkeeping is right), then newWindowOps.
    Returns the final {index: label} layout. """
    disk = { k[0]: "orig{}".format(k[0]) for k in orderedKeys }
    for oldIndex, newIndex in renameOps:
        assert newIndex not in disk or newIndex == oldIndex, (
            "collision: index {} already occupied when renaming {} -> {}".format(newIndex, oldIndex, newIndex))
        disk[newIndex] = disk.pop(oldIndex)
    for newIndex, payload in newWindowOps:
        assert newIndex not in disk, "collision: index {} already occupied by a new window".format(newIndex)
        disk[newIndex] = "new:{}".format(payload)
    return disk


def test_plan_renumbered_insertions_single_gap_in_the_middle():
    ordered = [(0,), (1,), (2,), (3,), (4,)]
    renameOps, newWindowOps = _plan_renumbered_insertions(ordered, [((1,), "A")])
    disk = _apply_plan(ordered, renameOps, newWindowOps)
    # . the new window must be window 2 (strictly between 1 and the old 2,
    # . which must become 3) -- the whole point of this feature.
    assert disk == {0: "orig0", 1: "orig1", 2: "new:A", 3: "orig2", 4: "orig3", 5: "orig4"}


def test_plan_renumbered_insertions_at_the_end_needs_no_renames():
    ordered = [(0,), (1,), (2,)]
    renameOps, newWindowOps = _plan_renumbered_insertions(ordered, [((2,), "A")])
    assert renameOps == []
    assert newWindowOps == [(3, "A")]


def test_plan_renumbered_insertions_multiple_gaps_one_iteration():
    # . 6 windows (0..5), gaps after window 1 AND after window 3.
    ordered = [(0,), (1,), (2,), (3,), (4,), (5,)]
    renameOps, newWindowOps = _plan_renumbered_insertions(ordered, [((1,), "A"), ((3,), "B")])
    disk = _apply_plan(ordered, renameOps, newWindowOps)
    assert disk == {
        0: "orig0", 1: "orig1", 2: "new:A", 3: "orig2", 4: "orig3",
        5: "new:B", 6: "orig4", 7: "orig5",
    }


def test_plan_renumbered_insertions_adjacent_gaps_same_iteration():
    # . gaps immediately next to each other (after window 1 AND after the
    # . window that is about to become window 2) -- the offset bookkeeping
    # . must still land both new windows correctly, back to back.
    ordered = [(0,), (1,), (2,), (3,)]
    renameOps, newWindowOps = _plan_renumbered_insertions(ordered, [((1,), "A"), ((2,), "B")])
    disk = _apply_plan(ordered, renameOps, newWindowOps)
    assert disk == {0: "orig0", 1: "orig1", 2: "new:A", 3: "orig2", 4: "new:B", 5: "orig3"}


def test_plan_renumbered_insertions_rename_order_is_descending_by_new_index():
    ordered = [(0,), (1,), (2,), (3,), (4,)]
    renameOps, _ = _plan_renumbered_insertions(ordered, [((1,), "A")])
    newIndices = [newIndex for _old, newIndex in renameOps]
    assert newIndices == sorted(newIndices, reverse=True)


def test_plan_renumbered_insertions_no_insertions_is_a_no_op():
    ordered = [(0,), (1,), (2,)]
    renameOps, newWindowOps = _plan_renumbered_insertions(ordered, [])
    assert renameOps == [] and newWindowOps == []
