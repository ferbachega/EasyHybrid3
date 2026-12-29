import math
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
from util import interactions as IX


def build(atoms):
    """atoms: list of dicts with pos, el, name, res (e.g. 'ASP 45 A'), prot, charge."""
    coords = [a["pos"] for a in atoms]
    res_names = [a["res"].split()[0] for a in atoms]
    res_nums = [a["res"].split()[1] for a in atoms]
    return IX.Structure(coords, [a["el"] for a in atoms], [a["name"] for a in atoms],
                        [a["res"] for a in atoms], res_names, res_nums,
                        [a["res"].split()[2] if len(a["res"].split()) > 2 else "" for a in atoms],
                        [a["prot"] for a in atoms], [a.get("charge", 0) for a in atoms])


def lig(pos, el, name, charge=0):
    return {"pos": pos, "el": el, "name": name, "res": "LIG 301 A", "prot": False, "charge": charge}


def prot(pos, el, name, res="ASP 45 A", charge=0):
    return {"pos": pos, "el": el, "name": name, "res": res, "prot": True, "charge": charge}


def ligand_mask(s):
    return np.array([rk == "LIG 301 A" for rk in s.residue_keys])


def hbond_pair(h_angle_offset=0.0):
    # ligand OH donor at origin, H pointing along +x; protein acceptor O at 3.0 A
    h = (1.0, h_angle_offset, 0.0)
    return [lig((0, 0, 0), "O", "O1"), lig(h, "H", "H1"),
            prot((3.0, 0, 0), "O", "OD1", res="ASP 45 A")]


def test_linear_hbond_is_found_with_angle():
    s = build(hbond_pair())
    r = IX.analyse(s, ligand_mask(s))
    hb = [c for c in r["contacts"] if c["type"] == "hbond"]
    assert len(hb) == 1
    assert hb[0]["residue"] == "ASP 45 A"
    assert hb[0]["distance"] == pytest.approx(3.0)
    assert hb[0]["angle"] == pytest.approx(180.0, abs=0.5)
    assert hb[0]["note"] == "ligand donor"


def test_bent_hbond_is_rejected():
    # H far off the D...A line: D-H...A about 90 degrees
    s = build(hbond_pair(h_angle_offset=1.0))
    r = IX.analyse(s, ligand_mask(s))
    assert not [c for c in r["contacts"] if c["type"] == "hbond"]


def test_salt_bridge_replaces_hbond():
    atoms = [lig((0, 0, 0), "N", "N1", charge=1), prot((3.2, 0, 0), "O", "OD1", res="ASP 45 A")]
    s = build(atoms)
    r = IX.analyse(s, ligand_mask(s))
    kinds = [c["type"] for c in r["contacts"]]
    assert kinds == ["salt_bridge"]


def test_lys_with_negative_ligand_is_a_salt_bridge():
    atoms = [lig((0, 0, 0), "O", "O1", charge=-1), prot((3.5, 0, 0), "N", "NZ", res="LYS 12 A")]
    s = build(atoms)
    r = IX.analyse(s, ligand_mask(s))
    assert [c["type"] for c in r["contacts"]] == ["salt_bridge"]


def test_hydrophobic_contact_between_apolar_carbons():
    atoms = [lig((0, 0, 0), "C", "C1"), prot((3.8, 0, 0), "C", "CD1", res="LEU 30 A")]
    s = build(atoms)
    r = IX.analyse(s, ligand_mask(s))
    hp = [c for c in r["contacts"] if c["type"] == "hydrophobic"]
    assert len(hp) == 1 and hp[0]["residue"] == "LEU 30 A"
    assert hp[0]["distance"] == pytest.approx(3.8)


def benzene(center_z, radius=1.39, names=("CG", "CD1", "CD2", "CE1", "CE2", "CZ"), prot_side=True, shift=0.0):
    atoms = []
    for k, name in enumerate(names):
        ang = 2 * math.pi * k / 6
        pos = (radius * math.cos(ang) + shift, radius * math.sin(ang), center_z)
        atoms.append(prot(pos, "C", name, res="PHE 60 A") if prot_side else lig(pos, "C", "C{}".format(k + 1)))
    return atoms


def test_pi_stacking_between_ligand_ring_and_phe():
    ligand = benzene(0.0, prot_side=False)
    phe = benzene(3.6, prot_side=True)
    s = build(ligand + phe)
    r = IX.analyse(s, ligand_mask(s))
    pi = [c for c in r["contacts"] if c["type"] == "pi_stacking"]
    assert len(pi) == 1
    assert pi[0]["residue"] == "PHE 60 A"
    assert pi[0]["distance"] == pytest.approx(3.6, abs=0.05)
    assert r["rings"]["ligand"] == 1


def test_non_planar_ring_is_not_a_ring():
    # a cyclohexane-like puckered ring: alternate atoms out of the mean plane by 0.25 A
    atoms = []
    for k in range(6):
        ang = 2 * math.pi * k / 6
        z = 0.25 if k % 2 else -0.25
        atoms.append(lig((1.5 * math.cos(ang), 1.5 * math.sin(ang), z), "C", "C{}".format(k + 1)))
    s = build(atoms + [prot((5.0, 0, 0), "C", "CD1", res="LEU 30 A")])
    assert IX.ligand_rings(s, ligand_mask(s)) == []


def test_report_lists_the_findings():
    s = build(hbond_pair() + [prot((3.8, 3.8, 0), "C", "CD1", res="LEU 30 A")])
    r = IX.analyse(s, ligand_mask(s))
    text = IX.report_text(r, {"system": "sys", "object": "obj", "frame": 0, "date": "2026-11-27"})
    assert "LIGAND INTERACTIONS REPORT" in text
    assert "HYDROGEN BONDS" in text and "ASP 45 A" in text
    assert "Hydrogen bonds: 1 contact(s)" in text
    assert "Date:       2026-11-27" in text


def test_report_with_no_contacts():
    s = build([lig((0, 0, 0), "C", "C1"), prot((12.0, 0, 0), "N", "N", res="ALA 1 A")])
    r = IX.analyse(s, ligand_mask(s))
    assert "No interaction was found" in IX.report_text(r)


def test_missing_hydrogen_is_stated_in_the_notes():
    s = build([lig((0, 0, 0), "O", "O1"), prot((3.0, 0, 0), "O", "OD1")])
    r = IX.analyse(s, ligand_mask(s))
    assert any("no hydrogens" in n for n in r["notes"])


def test_errors():
    s = build([lig((0, 0, 0), "C", "C1"), prot((3.0, 0, 0), "C", "CA", res="ALA 1 A")])
    with pytest.raises(ValueError):
        IX.analyse(s, np.zeros(2, dtype=bool))
    s2 = build([lig((0, 0, 0), "C", "C1")])
    with pytest.raises(ValueError):
        IX.analyse(s2, np.ones(1, dtype=bool))


def test_residue_groups_skip_protein_water_and_ions():
    atoms = [prot((0, 0, 0), "C", "CA", res="ALA 1 A"),
             lig((3, 0, 0), "C", "C1"), lig((3.5, 0, 0), "O", "O1"),
             {"pos": (9, 9, 9), "el": "NA", "name": "NA", "res": "NA 2 A", "prot": False, "charge": 1},
             {"pos": (5, 5, 5), "el": "O", "name": "O", "res": "HOH 3 A", "prot": False, "charge": 0},
             {"pos": (5, 5, 6), "el": "H", "name": "H1", "res": "HOH 3 A", "prot": False, "charge": 0}]
    s = build(atoms)
    assert IX.residue_groups(s) == {"LIG 301 A": 2}


class _Obj:
    def __init__(self, **kw):
        self.__dict__.update(kw)


def fake_vobject(atoms, frames):
    """Duck-typed EasyHybrid object: atoms keyed 1..N, residue/chain objects as in vismol."""
    objs = {}
    for k, a in enumerate(atoms, start=1):
        rname, rnum, chain = a["res"].split()[0], int(a["res"].split()[1]), (a["res"].split() + [""])[2]
        residue = _Obj(name=rname, index=rnum, is_protein=a["prot"], is_solvent=rname == "HOH")
        objs[k] = _Obj(symbol=a["el"], name=a["name"], residue=residue, chain=_Obj(name=chain),
                       formal_charge=a.get("charge", 0))
    return _Obj(atoms=objs, frames=np.asarray(frames, dtype=float))


def test_analyse_vobject_and_schematic():
    atoms = hbond_pair() + [prot((3.8, 3.8, 0), "C", "CD1", res="LEU 30 A")]
    coords = [a["pos"] for a in atoms]
    vo = fake_vobject(atoms, [coords, coords])
    result, s, mask = IX.analyse_vobject(vo, frame=None, ligand="LIG 301 A")
    assert result["frame"] == 1
    assert [c["type"] for c in result["contacts"]].count("hbond") == 1
    sch = IX.schematic(s, mask, result)
    assert [r["key"] for r in sch["residues"]] == sorted({c["residue"] for c in result["contacts"]})
    assert any(e["type"] == "hbond" and e["residue"] == "ASP 45 A" for e in sch["edges"])
    for r in sch["residues"]:
        assert abs(math.hypot(*r["xy"]) - 2.2) < 1e-9
    assert [a["name"] for a in sch["ligand_atoms"]] == ["O1"]   # H1 is not drawn


def test_analyse_vobject_needs_a_choice_with_two_ligands():
    atoms = hbond_pair() + [{"pos": (9, 9, 9), "el": "C", "name": "C9", "res": "ABC 5 A", "prot": False, "charge": 0},
                            {"pos": (9, 9, 10), "el": "C", "name": "C8", "res": "ABC 5 A", "prot": False, "charge": 0}]
    coords = [a["pos"] for a in atoms]
    vo = fake_vobject(atoms, [coords])
    with pytest.raises(ValueError, match="More than one ligand"):
        IX.analyse_vobject(vo)
    result, s, mask = IX.analyse_vobject(vo, ligand="ABC 5 A")
    assert result["ligand"]["name"] == "ABC 5 A"
    with pytest.raises(ValueError, match="No ligand"):
        IX.analyse_vobject(vo, ligand="XYZ 9 A")


def _traj_frames(acceptor_x, extra=()):
    """One frame per x: the protein acceptor moves to x (6.0 breaks the H-bond). `extra` atoms are
    appended unchanged to every frame."""
    frames = []
    for x in acceptor_x:
        atoms = hbond_pair()
        atoms[2]["pos"] = (x, 0.0, 0.0)
        frames.append([a["pos"] for a in atoms + list(extra)])
    return frames


def test_trajectory_frequency_and_mean_distance():
    atoms = hbond_pair()
    vo = fake_vobject(atoms, _traj_frames([3.0, 3.1, 6.0, 3.2]))
    traj = IX.analyse_trajectory(vo, ligand="LIG 301 A")
    assert traj["n_frames"] == 4
    hb = [c for c in traj["contacts"] if c["type"] == "hbond"]
    assert len(hb) == 1
    assert hb[0]["frequency"] == pytest.approx(0.75)
    assert hb[0]["mean_distance"] == pytest.approx((3.0 + 3.1 + 3.2) / 3, abs=0.01)
    assert traj["residues"]["ASP 45 A"] == pytest.approx(0.75)


def test_trajectory_average_structure_and_step():
    atoms = hbond_pair()
    frames = _traj_frames([3.0, 3.1, 6.0, 3.2])
    vo = fake_vobject(atoms, frames)
    traj = IX.analyse_trajectory(vo, ligand="LIG 301 A", first=0, last=3, step=2)
    assert traj["frames"] == [0, 2]
    avg = traj["structure"].coords
    expected = (np.asarray(frames[0]) + np.asarray(frames[2])) / 2
    assert np.allclose(avg, expected)


def test_trajectory_report_and_schematic():
    extra = [prot((3.8, 3.8, 0), "C", "CD1", res="LEU 30 A")]
    vo = fake_vobject(hbond_pair() + extra, _traj_frames([3.0, 3.0, 6.0, 3.0], extra))
    traj = IX.analyse_trajectory(vo, ligand="LIG 301 A")
    text = IX.trajectory_report_text(traj, {"date": "2026-11-27"})
    assert "AVERAGE OVER A TRAJECTORY" in text and "75.0 %" in text
    sch = IX.schematic(traj["structure"], traj["mask"], traj)
    edge = [e for e in sch["edges"] if e["type"] == "hbond"][0]
    assert edge["frequency"] == pytest.approx(0.75)


def test_trajectory_bad_range_is_an_error():
    vo = fake_vobject(hbond_pair(), _traj_frames([3.0, 3.0]))
    with pytest.raises(ValueError):
        IX.analyse_trajectory(vo, ligand="LIG 301 A", first=1, last=0)


def test_selection_as_ligand_frame_and_trajectory():
    atoms = hbond_pair() + [prot((3.8, 3.8, 0), "C", "CD1", res="LEU 30 A")]
    coords = [a["pos"] for a in atoms]
    vo = fake_vobject(atoms, [coords, coords])
    # . the user selects the ligand oxygen (index 0) and the leucine carbon is not part of it
    result, s, mask = IX.analyse_vobject(vo, atoms=[0])
    assert list(np.where(mask)[0]) == [0]
    assert [c["type"] for c in result["contacts"]] == ["hbond"]
    assert result["ligand"]["name"] == "LIG 301 A"        # one residue: its label
    traj = IX.analyse_trajectory(vo, atoms=[0, 1])        # O1 + H1 as the selection
    assert traj["ligand"]["name"] == "LIG 301 A"
    assert traj["contacts"][0]["frequency"] == pytest.approx(1.0)


def test_selection_out_of_range_and_empty():
    atoms = hbond_pair()
    vo = fake_vobject(atoms, [[a["pos"] for a in atoms]])
    with pytest.raises(ValueError, match="between 0"):
        IX.analyse_vobject(vo, atoms=[0, 9])
    with pytest.raises(ValueError, match="no atoms"):
        IX.analyse_vobject(vo, atoms=[])


def test_timeline_rows_follow_the_frames():
    extra = [prot((3.8, 3.8, 0), "C", "CD1", res="LEU 30 A")]
    vo = fake_vobject(hbond_pair() + extra, _traj_frames([3.0, 3.0, 6.0, 3.0], extra))
    traj = IX.analyse_trajectory(vo, ligand="LIG 301 A")
    hb = [c for c in traj["contacts"] if c["type"] == "hbond"][0]
    rows = IX.timeline_rows(traj)
    row = [r for r in rows if r["id"] == hb["id"]][0]
    assert row["frames"] == [0, 1, 3]                  # the frame with x=6.0 (index 2) has no H-bond
    assert row["distances"] == pytest.approx([3.0, 3.0, 3.0])
    assert [r["id"] for r in IX.timeline_rows(traj, shown=set())] == []
    only = IX.timeline_rows(traj, shown={hb["id"]})
    assert [r["id"] for r in only] == [hb["id"]]


def test_timeline_csv():
    extra = [prot((3.8, 3.8, 0), "C", "CD1", res="LEU 30 A")]
    vo = fake_vobject(hbond_pair() + extra, _traj_frames([3.0, 3.0, 6.0, 3.0], extra))
    traj = IX.analyse_trajectory(vo, ligand="LIG 301 A")
    rows = IX.timeline_rows(traj)
    text = IX.timeline_csv_text(traj, rows)
    lines = text.strip().split("\n")
    assert lines[0].startswith('"frame"')
    assert len(lines) == 1 + 4                          # header + four frames
    assert lines[3].split(",")[0] == "2" and lines[3].split(",")[1] == ""   # frame 2: no H-bond


def test_fingerprints_and_clusters():
    extra = [prot((3.8, 3.8, 0), "C", "CD1", res="LEU 30 A")]
    # the H-bond to ASP 45 is in frames 0,1,3; in frame 2 the protein acceptor moved away
    vo = fake_vobject(hbond_pair() + extra, _traj_frames([3.0, 3.0, 6.0, 3.0], extra))
    traj = IX.analyse_trajectory(vo, ligand="LIG 301 A")
    fps = IX.fingerprints(traj)
    assert len(fps) == 4
    assert IX.jaccard_distance(fps[0], fps[1]) == 0.0
    assert IX.jaccard_distance(fps[0], fps[2]) > 0.0
    cl = IX.cluster_frames(traj, threshold=0.5)
    assert cl["labels"] == [0, 0, 1, 0]
    assert cl["clusters"][0]["size"] == 3 and cl["clusters"][1]["size"] == 1
    assert cl["clusters"][0]["representative"] == 0
    assert cl["clusters"][0]["top"][0][1] == pytest.approx(1.0)


def test_residue_rows_union_and_shortest_distance():
    extra = [prot((3.8, 3.8, 0), "C", "CD1", res="LEU 30 A")]
    vo = fake_vobject(hbond_pair() + extra, _traj_frames([3.0, 3.0, 6.0, 3.0], extra))
    traj = IX.analyse_trajectory(vo, ligand="LIG 301 A")
    rows = {r["label"]: r for r in IX.residue_timeline_rows(traj)}
    assert rows["ASP 45 A"]["frames"] == [0, 1, 3]
    assert "LEU 30 A" not in rows              # the ligand O1 is polar: no hydrophobic contact with the leucine
    assert [r["id"] for r in IX.residue_timeline_rows(traj, shown={"res|ASP 45 A"})] == ["res|ASP 45 A"]


def test_window_fraction_and_cutoffs():
    assert IX.window_fraction([0, 1, 3], 4, 2) == pytest.approx([1.0, 1.0, 0.5, 0.5])
    assert IX.window_fraction([0], 3, 2) == pytest.approx([1.0, 0.5, 0.0])
    opts = dict(IX.DEFAULTS)
    assert IX.cutoff_for("hbond", opts) == 3.5
    assert IX.cutoff_for("hydrophobic", opts) == 4.5
    assert IX.cutoff_for("pi_stacking", opts) is None


def test_pair_distance_and_ligand_rmsd_series():
    extra = [prot((3.8, 3.8, 0), "C", "CD1", res="LEU 30 A")]
    vo = fake_vobject(hbond_pair() + extra, _traj_frames([3.0, 3.0, 6.0, 3.0], extra))
    d = IX.pair_distance_series(vo, 0, 2, [0, 1, 2, 3])
    assert d == pytest.approx([3.0, 3.0, 6.0, 3.0])
    mask = np.array([True, True, False, False])
    r = IX.ligand_rmsd_series(vo, mask, [0, 1, 2, 3])
    assert r[0] == pytest.approx(0.0) and r[1] == pytest.approx(0.0)


def test_extended_hbond_nh_to_chlorine_and_polar_contact():
    # ligand N-H pointing at a chloride (N-H...Cl, linear), and a bent O...O pair (polar contact)
    atoms = [lig((0, 0, 0), "N", "N1"), lig((1.0, 0, 0), "H", "H1"),
             prot((3.2, 0, 0), "CL", "CL1", res="CL 400 A"),
             lig((0, 3.0, 0), "O", "O2"), prot((2.9, 3.0, 0), "O", "O", res="GLY 9 A")]
    s = build(atoms)
    r = IX.analyse(s, ligand_mask(s))
    ext = [c for c in r["contacts"] if c["type"] == "hbond_extended"]
    assert len(ext) == 1 and ext[0]["note"] == "N-H...Cl"
    assert ext[0]["residue"] == "CL 400 A"
    polar = [c for c in r["contacts"] if c["type"] == "polar"]
    assert len(polar) == 1 and polar[0]["residue"] == "GLY 9 A"
    assert not [c for c in r["contacts"] if c["type"] == "hbond"]


def test_polar_contact_for_a_ligand_nitrogen_without_hydrogen():
    atoms = [lig((0, 0, 0), "N", "N1"), prot((3.0, 0, 0), "O", "O", res="ALA 2 A")]   # carbonyl O: acceptor only
    s = build(atoms)
    r = IX.analyse(s, ligand_mask(s))
    assert [c["type"] for c in r["contacts"]] == ["polar"]


def test_residue_composition_and_moving_stats():
    extra = [prot((3.8, 3.8, 0), "C", "CD1", res="LEU 30 A")]
    vo = fake_vobject(hbond_pair() + extra, _traj_frames([3.0, 3.0, 6.0, 3.0], extra))
    traj = IX.analyse_trajectory(vo, ligand="LIG 301 A")
    rows = {r["label"]: r for r in IX.residue_timeline_rows(traj)}
    comp = rows["ASP 45 A"]["composition"]
    assert comp["frames"] == {0: ["hbond"], 1: ["hbond"], 3: ["hbond"]}
    assert comp["types"] == {"hbond": 3}
    mean, sd, count = IX.moving_stats([0, 1, 3], [3.0, 3.2, 3.4], 4, 2)
    assert count == [1, 2, 1, 1]
    assert mean[1] == pytest.approx(3.1) and sd[1] == pytest.approx(0.1)
    assert mean[2] == pytest.approx(3.2) and sd[2] == pytest.approx(0.0)   # window 1..2: only position 1 has a value
    assert mean[3] == pytest.approx(3.4) and sd[3] == pytest.approx(0.0)
    empty_mean, _, empty_count = IX.moving_stats([0], [1.0], 3, 1)
    assert empty_mean == [1.0, None, None] and empty_count == [1, 0, 0]


def test_debounce_removes_short_flickers():
    assert IX.debounce_flags([True, False, True, True, True], 2) == [True, True, True, True, True]
    assert IX.debounce_flags([True, True, False, False, False], 2) == [True, True, False, False, False]
    assert IX.debounce_flags([False, True, False, False, True, True], 1) == [False, True, False, False, True, True]
    # a run of 2 with k=3 between two bound runs is noise; the edge runs are kept
    assert IX.debounce_flags([True, False, False, True, True, True], 3) == [True] * 6


def test_transitions_events_and_classes():
    frames = [10, 11, 12, 13, 14, 15, 16]
    n = 7
    # bound at positions 0,1 and 4,5,6 (broken at 2,3): formed at 4, broken at 2
    positions = [0, 1, 4, 5, 6]
    distances = [3.0, 3.2, 3.4, 3.6, 3.8]
    t = IX.transitions_for(positions, distances, frames, n, min_frames=2)
    kinds = [(e["frame"], e["direction"]) for e in t["events"]]
    assert kinds == [(12, "broken"), (14, "formed")]
    assert t["formed"] == 1 and t["broken"] == 1
    assert t["events"][0]["distance_before"] == pytest.approx(3.2)   # last bound frame before the break
    assert t["events"][1]["distance_after"] == pytest.approx(3.4)
    assert t["episodes"][0]["censored_start"] is True
    # both bound episodes touch an edge of the trajectory, so none is complete: no lifetime
    assert t["mean_lifetime"] is None
    assert t["episodes"][-1]["censored_end"] is True
    assert t["class"] == "intermittent"                   # 5 of 7 frames bound
    # a complete episode in the middle: bound 2..3 only, between unbound edges
    mid = IX.transitions_for([2, 3], [3.0, 3.1], frames, n, min_frames=2)
    assert mid["mean_lifetime"] == pytest.approx(2.0)
    assert [e["direction"] for e in mid["events"]] == ["formed", "broken"]


def test_transitions_absent_and_persistent_and_flicker():
    frames = list(range(5))
    absent = IX.transitions_for([], [], frames, 5, 2)
    assert absent["class"] == "absent" and absent["events"] == []
    full = IX.transitions_for(list(range(5)), [3.0] * 5, frames, 5, 2)
    assert full["class"] == "persistent" and full["events"] == []
    flicker = IX.transitions_for([0, 2, 4], [3.0, 3.1, 3.2], frames, 5, min_frames=2)
    assert flicker["events"] == []                        # single-frame flickers are debounced away


def test_transitions_on_a_trajectory_and_report():
    extra = [prot((3.8, 3.8, 0), "C", "CD1", res="LEU 30 A")]
    vo = fake_vobject(hbond_pair() + extra, _traj_frames([3.0, 3.0, 6.0, 3.0, 3.0], extra))
    traj = IX.analyse_trajectory(vo, ligand="LIG 301 A")
    items = IX.transitions(traj, min_frames=1)
    hb = [it for it in items if it["type"] == "hbond"][0]
    assert [e["direction"] for e in hb["events"]] == ["broken", "formed"]
    res = IX.transitions(traj, min_frames=1, by="residue")
    assert any(it["label"] == "ASP 45 A" for it in res)
    text = IX.transitions_text(items, traj["n_frames"], 1, traj["frames"])
    assert "frame      2  broken" in text and "frame      3  formed" in text


def test_disabled_family_is_not_computed_and_pair_falls_to_next_type():
    atoms = [lig((0, 0, 0), "N", "N1"), lig((1.0, 0, 0), "H", "H1"),
             prot((3.2, 0, 0), "CL", "CL1", res="CL 400 A")]
    s = build(atoms)
    base = IX.analyse(s, ligand_mask(s))
    assert [c["type"] for c in base["contacts"]] == ["hbond_extended"]
    off = IX.analyse(s, ligand_mask(s), {"disabled": ["hbond_extended"]})
    assert off["contacts"] == []


def test_extended_selection_by_id():
    atoms = [lig((0, 0, 0), "N", "N1"), lig((1.0, 0, 0), "H", "H1"),
             prot((3.2, 0, 0), "CL", "CL1", res="CL 400 A")]
    s = build(atoms)
    only_bromine = IX.analyse(s, ligand_mask(s), {"extended": ["N-H...Br"]})
    assert only_bromine["contacts"] == []
    chlorine = IX.analyse(s, ligand_mask(s), {"extended": ["N-H...Cl"]})
    assert [c["note"] for c in chlorine["contacts"]] == ["N-H...Cl"]


def test_custom_rule_with_and_without_hydrogen():
    # a ligand N without H to a protein S: only a custom rule with need_h=False finds it
    atoms = [lig((0, 0, 0), "N", "N1"), prot((3.3, 0, 0), "S", "SG", res="CYS 12 A")]
    s = build(atoms)
    none = IX.analyse(s, ligand_mask(s), {"custom_rules": [
        {"id": "N...S", "donors": ["N"], "acceptors": ["S"], "need_h": True, "distance": 3.5, "angle": 120}]})
    assert [c["type"] for c in none["contacts"]] == ["polar"]     # no H on the N: not a custom H-bond
    found = IX.analyse(s, ligand_mask(s), {"custom_rules": [
        {"id": "N...S", "donors": ["N"], "acceptors": ["S"], "need_h": False, "distance": 3.5, "angle": 120}]})
    kinds = [(c["type"], c["note"]) for c in found["contacts"]]
    assert ("custom", "N...S") in kinds
    disabled_rule = IX.analyse(s, ligand_mask(s), {"custom_rules": [
        {"id": "N...S", "donors": ["N"], "acceptors": ["S"], "need_h": False, "distance": 3.5, "enabled": False}]})
    assert not [c for c in disabled_rule["contacts"] if c["type"] == "custom"]


def test_residue_evolution_total_and_by_type():
    extra = [prot((3.8, 3.8, 0), "C", "CD1", res="LEU 30 A")]
    vo = fake_vobject(hbond_pair() + extra, _traj_frames([3.0, 3.0, 6.0, 3.0, 3.0], extra))
    traj = IX.analyse_trajectory(vo, ligand="LIG 301 A")
    evo = IX.residue_evolution(traj, "ASP 45 A")
    assert evo["frames"] == traj["frames"]
    assert len(evo["total"]) == traj["n_frames"]
    assert evo["total"] == [1 if k != 2 else 0 for k in range(traj["n_frames"])]
    assert evo["types"]["hbond"] == evo["total"]
    empty = IX.residue_evolution(traj, "NO SUCH 1 A")
    assert empty["total"] == [0] * traj["n_frames"] and empty["types"] == {} and empty["n_contacts"] == 0


def test_residue_parts_and_classes():
    p = IX.residue_parts("ASP 45 A")
    assert p["code"] == "D" and p["class"] == "negative" and p["number"] == "45"
    assert IX.residue_parts("HIE 12 A")["code"] == "H" and IX.residue_parts("HIE 12 A")["class"] == "positive"
    assert IX.residue_parts("LEU 7 A")["class"] == "hydrophobic"
    assert IX.residue_parts("SER 3 A")["class"] == "polar"
    assert IX.residue_parts("GLY 9 A")["class"] == "special"
    assert IX.residue_parts("HOH 1 A")["class"] is None


def test_frame_listing_and_block_averages():
    extra = [prot((3.8, 3.8, 0), "C", "CD1", res="LEU 30 A")]
    vo = fake_vobject(hbond_pair() + extra, _traj_frames([3.0, 3.0, 6.0, 3.0, 3.0], extra))
    traj = IX.analyse_trajectory(vo, ligand="LIG 301 A")
    text = IX.frame_listing_text(traj, block=2)
    assert "frame      0  " in text and "frame      2  0 contacts" in text
    assert "frames 0 - 1 (2 analysed)" in text and "frames 4 - 4 (1 analysed)" in text
    assert "100.0 %" in text
    assert "INTERACTIONS AVERAGED OVER BLOCKS OF 2 FRAMES" in text


def test_schematic_keeps_contact_atoms_and_residue_parts():
    extra = [prot((3.8, 3.8, 0), "C", "CD1", res="LEU 30 A")]
    vo = fake_vobject(hbond_pair() + extra, _traj_frames([3.0, 3.0, 6.0, 3.0, 3.0], extra))
    traj = IX.analyse_trajectory(vo, ligand="LIG 301 A")
    sch = IX.schematic(traj["structure"], traj["mask"], traj)
    residue = [r for r in sch["residues"] if r["key"] == "ASP 45 A"][0]
    assert residue["code"] == "D" and residue["number"] == "45"
    edge = [e for e in sch["edges"] if e["residue"] == "ASP 45 A"][0]
    assert edge["ligand_index"] and edge["receptor_index"]
    per_frame = IX.schematic_edges(sch, IX.contacts_at(traj, 0))
    assert any(e["residue"] == "ASP 45 A" for e in per_frame)
    assert all(e["frequency"] is None for e in per_frame)
    assert IX.schematic_edges(sch, IX.contacts_at(traj, 2)) == []   # the H-bond is broken at frame 2


def test_window_contacts_average_and_positions():
    extra = [prot((3.8, 3.8, 0), "C", "CD1", res="LEU 30 A")]
    vo = fake_vobject(hbond_pair() + extra, _traj_frames([3.0, 3.0, 6.0, 3.0, 3.0], extra))
    traj = IX.analyse_trajectory(vo, ligand="LIG 301 A")
    hb = [c for c in IX.window_contacts(traj, 0, 2) if c["type"] == "hbond"]
    assert len(hb) == 1
    assert hb[0]["frequency"] == pytest.approx(2 / 3.0)       # present at 0 and 1 of the window 0..2
    assert hb[0]["distance"] == pytest.approx(3.0)
    assert all(c["type"] != "hbond" for c in IX.window_contacts(traj, 2, 2))   # broken at position 2
    assert IX.positions_between(traj["frames"], 1, 3) == (1, 3)
    assert IX.positions_between(traj["frames"], 3, 1) == (1, 3)
    assert IX.positions_between(traj["frames"], 50, 60) == (None, None)


def _reactive_vobject(xs, dynamic=None):
    atoms = hbond_pair()
    vo = fake_vobject(atoms, _traj_frames(xs))
    if dynamic is not None:
        vo.dynamic_bond_orders = dynamic
    return vo


def test_reactive_contact_from_distance_formed_and_broken():
    # the protein O comes to 1.5 A (a bond by the covalent radii) at frames 2-3 and leaves at 4
    vo = _reactive_vobject([3.0, 2.8, 1.5, 1.5, 3.2])
    traj = IX.analyse_trajectory(vo, ligand="LIG 301 A")
    react = [c for c in traj["contacts"] if c["type"] == "reactive"]
    assert len(react) == 1
    c = react[0]
    assert [(e["frame"], e["kind"]) for e in c["events"]] == [(2, "formed"), (4, "broken")]
    assert c["bond_orders_known"] is False
    assert traj["series"][c["id"]]["positions"] == [2, 3]     # close approach (<= 2.5 A) at 2 and 3
    assert traj["series"][c["id"]]["distances"] == pytest.approx([1.5, 1.5])
    assert c["frequency"] == pytest.approx(2 / 5.0)


def test_reactive_contact_from_bond_orders_per_frame():
    # the object carries bonds per frame: none, none, order 1, order 2 (a change), none
    pair = np.array([0, 2])     # ligand O (0) and protein O (2) in hbond_pair()
    empty = (np.zeros(0, dtype=int), np.zeros(0, dtype=int))
    one = (pair, np.array([1]))
    two = (pair, np.array([2]))
    vo = _reactive_vobject([3.0, 2.8, 1.5, 1.5, 3.2], dynamic=[empty, empty, one, two, empty])
    traj = IX.analyse_trajectory(vo, ligand="LIG 301 A")
    c = [c for c in traj["contacts"] if c["type"] == "reactive"][0]
    kinds = [(e["frame"], e["kind"]) for e in c["events"]]
    assert kinds == [(2, "formed"), (3, "order"), (4, "broken")]
    assert c["events"][1]["from"] == 1 and c["events"][1]["order"] == 2
    assert c["bond_orders_known"] is True
    assert traj["series"][c["id"]]["orders"] == {0: 0, 1: 0, 2: 1, 3: 2, 4: 0}   # 0 = no bond in that frame


def test_always_bonded_pair_is_not_reactive():
    vo = _reactive_vobject([1.5, 1.5, 1.5])
    traj = IX.analyse_trajectory(vo, ligand="LIG 301 A")
    assert not [c for c in traj["contacts"] if c["type"] == "reactive"]


def test_reactive_can_be_disabled():
    vo = _reactive_vobject([3.0, 1.5, 3.2])
    traj = IX.analyse_trajectory(vo, ligand="LIG 301 A", options={"disabled": ["reactive"]})
    assert not [c for c in traj["contacts"] if c["type"] == "reactive"]


def test_relax_layout_removes_overlaps():
    # six ligand atoms piled up at one spot, a bond chain, and four residues on top of each other
    sch = {"ligand_atoms": [{"index": k, "name": "C%d" % k, "xy": [0.0, 0.0]} for k in range(6)],
           "bonds": [[k, k + 1] for k in range(5)],
           "residues": [{"key": "R%d 1 A" % k, "xy": [2.2, 0.01 * k]} for k in range(4)], "ring": 2.2}
    atoms, residues, stats = IX.relax_layout(sch, None, None, scale=60.0)
    assert stats["atoms"][0] > 0 and stats["atoms"][1] == 0
    assert stats["residues"][0] > 0 and stats["residues"][1] == 0
    assert stats["atom_residue"][1] == 0
    assert len(atoms) == 6 and len(residues) == 4


def test_relax_layout_benzene_ring_is_hexagon():
    import math
    # a six-membered ring starting as a squashed, irregular polygon
    sch = {"ligand_atoms": [{"index": k, "name": "C%d" % k, "xy": [0.0, 0.0]} for k in range(6)],
           "bonds": [[k, (k + 1) % 6] for k in range(6)],
           "residues": [{"key": "R1 1 A", "xy": [2.6, 0.0]}], "ring": 2.2}
    rng_pts = {k: (math.cos(k * 1.0) * (0.6 + 0.1 * (k % 2)), math.sin(k * 1.0) * 0.5) for k in range(6)}
    sch["ligand_atoms"] = [{"index": k, "name": "C%d" % k, "xy": list(rng_pts[k])} for k in range(6)]
    atoms, _, _ = IX.relax_layout(sch, None, None, scale=60.0)
    P = [atoms[k] for k in range(6)]
    angles = []
    for j in range(6):
        i, k = (j - 1) % 6, (j + 1) % 6
        u = (P[i][0] - P[j][0], P[i][1] - P[j][1])
        v = (P[k][0] - P[j][0], P[k][1] - P[j][1])
        cosang = (u[0] * v[0] + u[1] * v[1]) / (math.hypot(*u) * math.hypot(*v))
        angles.append(math.degrees(math.acos(max(-1.0, min(1.0, cosang)))))
    assert all(abs(a - 120.0) < 4.0 for a in angles), angles


def _phenol(with_h):
    """Phenol: a planar benzene ring (C0 carries the OH), the Kekule bond orders of the object."""
    import math
    coords, elements, names = [], [], []
    for k in range(6):
        ang = math.radians(60 * k)
        coords.append((1.39 * math.cos(ang), 1.39 * math.sin(ang), 0.0))
        elements.append("C")
        names.append("C%d" % k)
    coords.append((2.75, 0.0, 0.0))                       # O on C0
    elements.append("O")
    names.append("O1")
    orders = {}
    for k in range(6):
        orders[(min(k, (k + 1) % 6), max(k, (k + 1) % 6))] = 2 if k % 2 == 0 else 1
    orders[(0, 6)] = 1
    if with_h:
        for k in range(1, 6):                              # hydrogens on the carbons without O
            ang = math.radians(60 * k)
            coords.append((2.48 * math.cos(ang), 2.48 * math.sin(ang), 0.0))
            elements.append("H")
            names.append("H%d" % k)
        coords.append((3.23, 0.83, 0.0))                  # hydrogen of the OH
        elements.append("H")
        names.append("HO")
    n = len(coords)
    s = IX.Structure(coords, elements, names, ["LIG 1 A"] * n, ["LIG"] * n, [1] * n, ["A"] * n,
                     [False] * n, [0] * n)
    s.bond_orders = orders
    return s


def test_schematic_orders_aromatic_ring_and_labels():
    s = _phenol(with_h=True)
    mask = np.ones(len(s.elements), dtype=bool)
    sch = IX.schematic(s, mask, {"contacts": []})
    assert len(sch["rings"]) == 1 and sch["rings"][0]["aromatic"] is True
    orders = {(a, b): o for a, b, o in sch["orders"]}
    assert orders[(0, 1)] == 2 and orders[(1, 2)] == 1
    assert sch["labels"] == {6: "OH"}                    # carbons get no label, the oxygen gets OH


def test_schematic_implicit_hydrogens_without_h_atoms():
    s = _phenol(with_h=False)
    mask = np.ones(len(s.elements), dtype=bool)
    sch = IX.schematic(s, mask, {"contacts": []})
    assert sch["labels"] == {6: "OH"}                    # valence 2 minus the one C-O bond
    assert sch["rings"][0]["aromatic"] is True


def test_cyclohexadiene_is_not_aromatic():
    s = _phenol(with_h=False)
    s.bond_orders = {k: 1 for k in s.bond_orders}
    s.bond_orders[(0, 1)] = 2
    s.bond_orders[(2, 3)] = 2                            # two double bonds only
    mask = np.ones(len(s.elements), dtype=bool)
    sch = IX.schematic(s, mask, {"contacts": []})
    assert sch["rings"][0]["aromatic"] is False


def test_relax_layout_fixed_bond_length_in_pixels():
    import math
    sch = {"ligand_atoms": [{"index": k, "name": "C%d" % k, "xy": [0.4 * k, 0.1 * (k % 2)]} for k in range(4)],
           "bonds": [[k, k + 1] for k in range(3)], "residues": [], "ring": 2.2}
    atoms, _, _ = IX.relax_layout(sch, None, None, scale=50.0, bond_px=40.0)
    for k in range(3):
        d = math.dist(atoms[k], atoms[k + 1])
        assert abs(d - 40.0 / 50.0) < 0.02, d



def _angles_deg(pts, neighbours):
    import math
    out = []
    for i, j, k in neighbours:
        u = (pts[i][0] - pts[j][0], pts[i][1] - pts[j][1])
        v = (pts[k][0] - pts[j][0], pts[k][1] - pts[j][1])
        c = (u[0] * v[0] + u[1] * v[1]) / math.hypot(*u) / math.hypot(*v)
        out.append(math.degrees(math.acos(max(-1.0, min(1.0, c)))))
    return out


def test_depiction_ring_is_regular_hexagon_with_substituent():
    s = _phenol(with_h=False)
    mask = np.ones(len(s.elements), dtype=bool)
    sch = IX.schematic(s, mask, {"contacts": []})
    pts = {a["index"]: a["xy"] for a in sch["ligand_atoms"]}
    lengths = [np.hypot(pts[k][0] - pts[(k + 1) % 6][0], pts[k][1] - pts[(k + 1) % 6][1]) for k in range(6)]
    assert max(lengths) - min(lengths) < 1e-6, lengths
    angles = _angles_deg(pts, [((k - 1) % 6, k, (k + 1) % 6) for k in range(6)])
    assert all(abs(a - 120.0) < 1e-4 for a in angles), angles


def test_depiction_fused_rings_are_regular():
    # naphthalene-like: ring A = 0..5, ring B shares the bond 0-1 with ring A (atoms 6..9 new)
    import math
    ring_bonds = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0), (0, 6), (6, 7), (7, 8), (8, 9), (9, 1)]
    coords = [(1.39 * math.cos(math.radians(60 * k)), 1.39 * math.sin(math.radians(60 * k)), 0.0)
              for k in range(6)] + [(0.0, 0.0, 0.0)] * 4
    s = IX.Structure(coords, ["C"] * 10, ["C%d" % k for k in range(10)], ["LIG 1 A"] * 10, ["LIG"] * 10,
                     [1] * 10, ["A"] * 10, [False] * 10, [0] * 10)
    s.bonds = [[] for _ in range(10)]
    for a, b in ring_bonds:
        s.bonds[a].append(b)
        s.bonds[b].append(a)
    sch = IX.schematic(s, np.ones(10, dtype=bool), {"contacts": []})
    pts = {a["index"]: a["xy"] for a in sch["ligand_atoms"]}
    lengths = [math.dist(pts[a], pts[b]) for a, b in ring_bonds]
    assert max(lengths) - min(lengths) < 1e-6, lengths
    assert len(sch["rings"]) == 2


def test_depiction_keeps_the_handedness_of_a_stereocentre():
    # C0 with three different neighbours (1, 2, 3): the turn of 1 -> 2 -> 3 as seen in the depiction
    # must be the turn of the 3D projection on the same plane
    import math
    coords = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.4), (-0.5, 0.87, 0.4), (-0.5, -0.87, 0.4)]
    s = IX.Structure(coords, ["C", "C", "N", "O"], ["C0", "C1", "N2", "O3"], ["LIG 1 A"] * 4, ["LIG"] * 4,
                     [1] * 4, ["A"] * 4, [False] * 4, [0] * 4)
    s.bonds = [[1, 2, 3], [0], [0], [0]]
    sch = IX.schematic(s, np.ones(4, dtype=bool), {"contacts": []})
    pts = {a["index"]: np.array(a["xy"]) for a in sch["ligand_atoms"]}
    # the 3D projection on the principal plane, as the depiction uses it
    P = np.array(coords) - np.mean(coords, axis=0)
    e1, e2 = np.linalg.svd(P, full_matrices=False)[2][:2]
    proj = {k: np.array([P[k] @ e1, P[k] @ e2]) for k in range(4)}
    turn2d = np.sign(IX._cross(pts[2] - pts[1], pts[3] - pts[1]))
    turn3d = np.sign(IX._cross(proj[2] - proj[1], proj[3] - proj[1]))
    assert turn2d == turn3d, (turn2d, turn3d)
    assert math.isfinite(float(turn2d))


def test_fan_slots_group_contacts_of_one_atom_and_residue():
    pytest.importorskip("cairo")
    import importlib
    from gui.windows.analysis import ligplot_window as LW
    edges = [
        {"type": "hbond", "atom": 5, "residue": "SER 190 A", "receptor_names": ["OG"]},
        {"type": "hbond", "atom": 5, "residue": "SER 190 A", "receptor_names": ["N"]},
        {"type": "hbond", "atom": 6, "residue": "SER 190 A", "receptor_names": ["OG"]},
        {"type": "polar", "atom": 5, "residue": "SER 190 A", "receptor_names": ["OG"]},
        {"type": "pi_stacking", "atom": None, "ligand_index": [1, 2], "residue": "PHE 37 A"},
        {"type": "pi_stacking", "atom": None, "ligand_index": [1, 2], "residue": "PHE 37 A"},
    ]
    slots = LW.fan_slots(edges)
    assert slots[0][1] == 2 and slots[1][1] == 2
    assert {slots[0][0], slots[1][0]} == {0, 1}
    assert slots[2] == (0, 1) and slots[3] == (0, 1)
    assert slots[4][1] == 2 and slots[5][1] == 2
    importlib.import_module("gui.windows.analysis.ligplot_window")
