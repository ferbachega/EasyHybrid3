"""
atom_selection
==============

The selection criteria of EasyHybrid (the same ones as the Terminal's `select`, `show`, `hide`), for the
places that need atom indices, such as the atoms of a collective variable.

A criterion is a set of `key=value` filters, combined with AND:

    chain   chain name             chain=A  chain=A,B
    resi    residue index          resi=10-20  resi=1-5,8,12
    resn    residue name           resn=HIS
    name    atom name              name=CA
    symbol  chemical element       symbol=H,D
    not_*   exclude (any match)    not_symbol=H   not_resn=HOH

Text for atoms of a variable: slots separated by ";", one slot per atom (or per group of atoms):

    resi=1 name=CA ; resi=4 name=CA        two atoms, each slot must match exactly one atom
    resi=0-2 ; resi=9-10                   two groups (for centre-of-mass variables): each slot is all its atoms

Plain indices (0-based) still work: "1, 4" or "0-2; 9-10". The text is criteria when it contains "=".

Atoms are the VisMol atoms of an object: `atom.atom_id` is the index in the pDynamo system (0-based).
"""

import re

FIELDS = ("chain", "resi", "resn", "name", "symbol")
KEYS = FIELDS + tuple("not_" + f for f in FIELDS)


def match_field(value, spec):
    """ True when `value` matches `spec`: one value ("A"), a comma list ("A,B"), a range ("10-20") or
    both ("1-5,8,12"). Names are case-sensitive; ranges need an integer value. """
    value = str(value)
    for part in str(spec).split(","):
        part = part.strip()
        if "-" in part and part.replace("-", "").isdigit():
            lo, hi = part.split("-", 1)
            try:
                if int(lo) <= int(value) <= int(hi):
                    return True
            except ValueError:
                pass
        elif part == value:
            return True
    return False


def parse_criteria(text):
    """ "chain=A resi=10-20 name=CA" -> {"chain": "A", "resi": "10-20", "name": "CA"}. Raises ValueError. """
    text = re.sub(r"\s*=\s*", "=", str(text).strip())
    criteria = {}
    for token in text.split():
        if "=" not in token:
            raise ValueError("criterion '%s': write key=value (keys: %s)" % (token, ", ".join(KEYS)))
        key, value = token.split("=", 1)
        if key not in KEYS:
            raise ValueError("unknown criterion '%s' (keys: %s)" % (key, ", ".join(KEYS)))
        if not value:
            raise ValueError("criterion '%s' has no value" % key)
        criteria[key] = value
    if not criteria:
        raise ValueError("empty criterion")
    return criteria


def _attr(atom, field):
    if field == "chain":
        return getattr(getattr(atom, "chain", None), "name", None)
    if field == "resn":
        return getattr(getattr(atom, "residue", None), "name", None)
    if field == "resi":
        return getattr(getattr(atom, "residue", None), "index", None)
    if field == "name":
        return getattr(atom, "name", None)
    if field == "symbol":
        return getattr(atom, "symbol", None)
    return None


def select(atoms, criteria):
    """ The atoms that satisfy every include filter and none of the not_* filters, in atom_id order. """
    out = []
    for atom in atoms:
        ok = True
        for key, spec in criteria.items():
            field = key[4:] if key.startswith("not_") else key
            value = _attr(atom, field)
            hit = value is not None and match_field(value, spec)
            if key.startswith("not_"):
                if hit:
                    ok = False
                    break
            elif not hit:
                ok = False
                break
        if ok:
            out.append(atom)
    return sorted(out, key=lambda a: getattr(a, "atom_id", 0))


def parse_indices(text):
    """ "1, 4" / "0-2,7" -> [1, 4] / [0, 1, 2, 7]. Raises ValueError. """
    out = []
    for part in str(text).replace(" ", "").split(","):
        if not part:
            continue
        if "-" in part[1:]:
            lo, hi = part.split("-", 1)
            out.extend(range(int(lo), int(hi) + 1))
        else:
            out.append(int(part))
    return out


def resolve_slots(text, vobject):
    """ The text of a variable's atoms -> a list of slots, each a sorted list of pDynamo indices.

    Criteria slots are resolved against the atoms of `vobject` (a VisMol object). Raises ValueError with
    the slot that failed, and a slot with no atom is an error.
    """
    if vobject is None:
        raise ValueError("no object of the system to select the atoms from")
    atoms = list(vobject.atoms.values())
    slots = []
    for number, part in enumerate(str(text).split(";"), start=1):
        part = part.strip()
        if not part:
            continue
        try:
            if "=" in part:
                selected = select(atoms, parse_criteria(part))
                if not selected:
                    raise ValueError("matches no atom")
                slots.append([int(a.atom_id) for a in selected])
            else:
                slots.append(parse_indices(part))
        except ValueError as exc:
            raise ValueError("slot %d (%s): %s" % (number, part, exc))
    return slots


def picked_atoms(vm_session, vobject=None):
    """ The atoms of the picking selection (#1 to #4, in the order they were picked), as pDynamo indices.

    Raises ValueError when an atom belongs to another object than `vobject` (when it is given).
    """
    picked = [a for a in vm_session.picking_selections.picking_selections_list if a is not None]
    if vobject is not None and any(getattr(a, "vm_object", None) is not vobject for a in picked):
        raise ValueError("the picked atoms belong to another object than the active system")
    return [int(a.atom_id) for a in picked]


def viewing_atoms(vm_session, vobject=None):
    """ The atoms of the current viewing selection (the selected atoms in the 3D view), as pDynamo indices in
    index order. Raises ValueError when an atom belongs to another object than `vobject` (when it is given).
    """
    selection = vm_session.selections[vm_session.current_selection]
    atoms = list(selection.selected_atoms)
    if vobject is not None and any(getattr(a, "vm_object", None) is not vobject for a in atoms):
        raise ValueError("the selected atoms belong to another object than the active system")
    return sorted(int(a.atom_id) for a in atoms)
