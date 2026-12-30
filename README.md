# Minimum set cover for crystallographic ligand pockets

Which smallest set of protein copies accounts for every contacted ligand atom?

## Run all three examples

With Python 3.12 in a fresh environment, run these commands in the extracted folder.

```bash
python3 -m pip install -r requirements.txt
bash run.sh
```

The run reads the three bundled RCSB mmCIF files and recomputes the contacts offline. The only external packages are Gemmi, NumPy and SciPy. The input manifest lists the selected ligand identifiers, original URLs and file checksums. It contains no selected chains, contacts or solutions.

## Expected results

Counts in brackets are contacting protein residues, counted separately for each copy. A prime marks a symmetry image. The program prints the exact fractional operation.

| PDB | Ligand | Deposited biological assembly | Minimum crystal cover | Ligand atoms covered |
|---|---|---|---|---:|
| 7ACF | R6W A203 | A [16], B [0] | A [16], D [16] | 50 of 50 |
| 7ACF | R6W C203 | C [16], D [0] | B [16], C [16] | 50 of 50 |
| 5JWM | 6ON A501 | A [14] | A [14], B [15], A′ [3] | 75 of 77 |
| 9R5N | A1JCU A201 | A [16], D [0] | A [16], D′ [14] | 68 of 74 |
| 9R5N | A1JCU B201 | B [16], C [0] | B [16], C′ [14] | 68 of 74 |

In 7ACF, chain D in assembly 2 is 38.58 Å from R6W C203. Chains B and C in the asymmetric unit contribute 16 residues each. In 5JWM the third copy adds coverage of just C16. These are geometric observations. Crystal packing can contribute contacts, and the minimum cover alone cannot establish a biological assembly.

## Method

1. Use the first X-ray model, Gemmi's alternate selection and positive-occupancy heavy atoms. Treat each ligand copy independently.
2. Enumerate every space-group operation and lattice translation that can approach that ligand. Measure distances in Cartesian coordinates. Separately measure the asymmetric unit and each declared assembly containing that ligand.
3. For each protein image, collect the ligand atom names within 4.5 Å of a protein atom. The union of these sets is the universe. Atoms without any protein contact are outside the universe.
4. Test subsets of contacting images in increasing size. Return every tie at the first size covering the universe. This exact search is intended for small numbers of contacting copies.

## Outputs

The default run writes five reconstructed mmCIF files and `contacts.csv` in `result/pockets/compute`. Each CIF contains the native ligand and the complete observed protein copies in one minimum cover. The files retain positive-occupancy heavy atoms in the ligand's original coordinate frame. No missing residues are modeled. Waters, ions and other ligands are omitted.

Filenames give the PDB entry, ligand code, author chain and residue number, and solution number. For example, `5JWM_6ON_A501_cover1.cif` contains A, B, symmetry copy A2, and ligand L. The `_pocket_copy` table in each CIF records the original chain, label and fractional operation for each output chain.

The solver is `minimum_covers` in `pockets.py`. In the CSV, crystal rows sharing a `cover_ids` number within a site form one solution. The `exclusive_ids` column lists ligand atoms contacted only by that copy in the given view.

To try another X-ray mmCIF file, use `bash run.sh myfile.cif.gz`. Explicit paths screen all carbon-containing nonpolymer candidates with at least ten positive-occupancy heavy atoms. Each run replaces the output CSV and any matching CIFs. The calculations use coordinates alone and require no bond perception, structure preparation, refinement or docking.

## Citation

Adapted from Ritz-1 StructurePrep by Jordy Homing Lam. Use CITATION.cff to cite this example. See AUTHORS.md for attribution and LICENSE for the software terms. Coordinates are from RCSB PDB entries 7ACF, 5JWM and 9R5N.
