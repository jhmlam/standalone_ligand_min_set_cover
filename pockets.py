"""Ligand-centred crystal pockets from measured X-ray coordinates."""

from itertools import combinations, product

import gemmi
import numpy as np
from scipy.spatial import cKDTree

CUTOFF = 4.5


def minimum_covers(contacts):
    """All smallest sets of copies covering the observed ligand atom indices."""
    atoms = set().union(*contacts)
    for size in range(len(contacts) + 1):
        solutions = [
            group
            for group in combinations(range(len(contacts)), size)
            if set().union(*(contacts[i] for i in group)) == atoms
        ]
        if solutions:
            return solutions


def transform(xyz, tr):
    return xyz @ np.asarray(tr.mat).T + list(tr.vec)


def crystal_images(st, protein, ligand):
    """Bound all possible lattice shifts in fractional space, including skew cells."""
    frac = st.cell.frac
    extent = CUTOFF * np.linalg.norm(np.asarray(frac.mat), axis=1)
    low, high = ligand.min(0) - extent, ligand.max(0) + extent
    for op in st.find_spacegroup().operations():
        moved = (protein @ np.asarray(op.rot).T + op.tran) / op.DEN
        first = np.ceil(low - moved.max(0)).astype(int)
        last = np.floor(high - moved.min(0)).astype(int)
        for shift in product(*(range(i, j + 1) for i, j in zip(first, last))):
            image = op.translated([int(n) * op.DEN for n in shift])
            yield image.triplet(), st.cell.op_as_transform(image)


def crystal_contacts(st, xyz, proteins):
    ligand = transform(xyz, st.cell.frac)
    images = [
        (key, name, tr)
        for key, (_, _, frac) in sorted(proteins.items())
        for name, tr in crystal_images(st, frac, ligand)
    ]
    return measure(proteins, xyz, images, contacting_only=True)


def measure(proteins, ligand, copies, contacting_only=False):
    """Move the ligand into each chain's coordinate frame for distance queries."""
    rows = []
    for key, name, tr in copies:
        tree, residue_ids, _ = proteins[key]
        query = transform(ligand, tr.inverse())
        distances = tree.query(query)[0]
        if contacting_only and distances.min() > CUTOFF:
            continue
        hits = tree.query_ball_point(query, CUTOFF)
        residues = sorted({residue_ids[i] for group in hits for i in group})
        atoms = np.flatnonzero(distances <= CUTOFF)
        rows.append((*key, name, round(distances.min(), 3), residues, atoms))
    return rows


def is_xray(st):
    return any("X-RAY" in ex.method.upper() for ex in st.meta.experiments)


def pocket_sites(st):
    """Return contact sets for every eligible ligand in the first model."""
    if not is_xray(st):
        return
    model = st[0].clone()
    model.remove_alternative_conformations()
    model.remove_hydrogens()
    proteins = {}
    ligands = []
    for chain in model:
        for span in chain.subchains():
            if span[0].entity_type != gemmi.EntityType.Polymer:
                continue
            if span.check_polymer_type() not in (
                gemmi.PolymerType.PeptideL,
                gemmi.PolymerType.PeptideD,
            ):
                continue
            sites = [(r, a) for r in span for a in r if a.occ > 0]
            if sites:
                points = np.array([list(a.pos) for _, a in sites])
                ids = [r.name + str(r.seqid) for r, _ in sites]
                proteins[chain.name, span[0].subchain] = (
                    cKDTree(points),
                    ids,
                    transform(points, st.cell.frac),
                )
        for r in chain.get_ligands():
            atoms = [a for a in r if a.occ > 0]
            if len(atoms) >= 10 and any(a.element.name == "C" for a in atoms):
                ligands.append((chain.name, r.subchain, str(r.seqid), r.name, atoms))
    for *site, atoms in ligands:
        xyz = np.array([list(a.pos) for a in atoms])
        crystal = crystal_contacts(st, xyz, proteins)
        contacts = [set(row[-1]) for row in crystal]
        solutions = minimum_covers(contacts)
        yield site, atoms, xyz, proteins, crystal, solutions, model
