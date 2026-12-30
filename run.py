"""Compare protein environments and calculate all minimum crystal covers."""

import csv
import sys
from collections import Counter
from pathlib import Path

import gemmi

from pockets import measure, pocket_sites, transform

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "result/pockets/compute"


def operators(assembly, chain, label):
    for gen in assembly.generators:
        if chain in gen.chains or label in gen.subchains:
            for op in gen.operators:
                yield op.name, op.transform


def environments(st, site, xyz, proteins, crystal):
    chain, label, *_ = site
    yield "crystal", "identity", crystal
    asu = [(key, "identity", gemmi.Transform()) for key in proteins]
    yield "asu", "identity", measure(proteins, xyz, asu)
    for assembly in st.assemblies:
        for lid, tr in operators(assembly, chain, label):
            copies = [
                (key, name, op)
                for key in proteins
                for name, op in operators(assembly, *key)
            ]
            yield (
                "assembly_" + assembly.name,
                lid,
                measure(proteins, transform(xyz, tr), copies),
            )


def examples():
    with (ROOT / "data/provenance.csv").open() as stream:
        for row in csv.DictReader(stream):
            yield ROOT / "data" / row["file"], row["ligand"]


def save_cover(st, model, site, copies, rank):
    """Write the measured ligand and whole protein images in the ligand's frame."""
    auth, label, number, ccd = site
    result = gemmi.Structure()
    result.name = f"{st.name}_{ccd}_{auth}{number}_cover{rank}"
    frame = gemmi.Model(1)
    mapping = []
    entities = {}
    parts = [(c, sub, op) for c, sub, op, *_ in copies]
    parts.append((auth, label, "x,y,z"))
    for i, (chain, sub, op) in enumerate(parts):
        ligand = i == len(copies)
        base = "L" if ligand else chain
        name = base
        suffix = 2
        while frame.find_chain(name):
            name = f"{base}{suffix}"
            suffix += 1
        part = gemmi.Chain(name)
        tr = st.cell.op_as_transform(gemmi.Op(op))
        for original in model[chain]:
            if original.subchain != sub:
                continue
            if ligand and (original.name != ccd or str(original.seqid) != number):
                continue
            residue = original.clone()
            residue.subchain = name
            for j in reversed(range(len(residue))):
                atom = residue[j]
                if atom.occ <= 0:
                    del residue[j]
                elif not ligand:
                    atom.pos = gemmi.Position(tr.apply(atom.pos))
                    atom.aniso = atom.aniso.transformed_by(tr.mat)
            if len(residue):
                part.add_residue(residue)
        frame.add_chain(part)
        entities.setdefault(part[0].entity_id, []).append(name)
        mapping.append([name, chain, sub, op])
    result.add_model(frame)
    for entity in st.entities:
        if entity.name in entities:
            result.entities.append(entity)
            result.entities[-1].subchains = entities[entity.name]
    groups = gemmi.MmcifOutputGroups(True)
    groups.cell = groups.symmetry = False
    doc = result.make_mmcif_document(groups)
    source = doc.sole_block().init_loop(
        "_pocket_copy.", ["chain", "source_chain", "source_label", "fractional_op"]
    )
    for row in mapping:
        source.add_row([gemmi.cif.quote(value) for value in row])
    doc.write_file(str(OUT / (result.name + ".cif")))


def report(path, wanted, writer):
    st = gemmi.read_structure(str(path))
    for site, atoms, xyz, proteins, crystal, solutions, model in pocket_sites(st):
        auth, label, number, ccd = site
        if wanted and ccd != wanted:
            continue
        universe = set().union(*(set(row[-1]) for row in crystal))
        print(
            f"\n{st.name}  {ccd}  {auth}{number}   {len(universe)}/{len(atoms)} ligand atoms contacted"
        )
        for n, solution in enumerate(solutions, 1):
            if not solution:
                continue
            copies = [crystal[i] for i in solution]
            save_cover(st, model, site, copies, n)
            selected = " + ".join(
                f"{c}({op}) [{len(rs)}]" for c, _, op, _, rs, _ in copies
            )
            total = sum(len(row[4]) for row in copies)
            print(
                f"  Cover {n}   {len(copies)} of {len(crystal)} copies   {selected}   {total} residues"
            )

        for view, lid, rows in environments(st, site, xyz, proteins, crystal):
            counts = Counter(i for *_, ids in rows for i in ids)
            missing = universe.difference(counts)
            if view != "crystal":
                details = "  ".join(
                    f"{c} [{len(rs)}] {d:.2f} A" for c, _, _, d, rs, _ in rows
                )
                total = sum(len(row[4]) for row in rows)
                lost = " ".join(atoms[i].name for i in sorted(missing))
                print(
                    f"  {view:<12} {details}   {total} residues   {len(missing)} uncovered"
                )
                if missing:
                    print(f"    Uncovered ligand atoms  {lost}")
            for index, (chain, sub, op, distance, residues, ids) in enumerate(rows):
                groups = [
                    str(n) for n, group in enumerate(solutions, 1) if index in group
                ]
                writer.writerow(
                    [
                        st.name,
                        auth,
                        label,
                        number,
                        ccd,
                        view,
                        lid,
                        chain,
                        sub,
                        op,
                        distance,
                        len(residues),
                        len(ids),
                        sum(counts[i] == 1 for i in ids),
                        " ".join(groups) if view == "crystal" else "",
                        " ".join(residues),
                        " ".join(atoms[i].name for i in ids),
                        " ".join(atoms[i].name for i in ids if counts[i] == 1),
                        " ".join(atoms[i].name for i in sorted(missing)),
                    ]
                )


if __name__ == "__main__":
    files = [(Path(p), None) for p in sys.argv[1:]] or examples()
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "contacts.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            "pdb ligand_chain ligand_label number ccd view ligand_op protein_chain "
            "protein_label protein_op nearest_A residues touching_atoms exclusive_atoms "
            "cover_ids residue_ids atom_ids exclusive_ids crystal_only_ids".split()
        )
        for path, wanted in files:
            report(path, wanted, writer)
