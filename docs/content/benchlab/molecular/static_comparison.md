# A matched comparison on three molecular structures

Use the frozen PDB from each case and its first frame. The main
comparison supplies identical prepared atom coordinates, source
indices, van der Waals radii and a 1.4 Å probe to strict DFND and
OpenCASTp. DFND uses SciPy/Qhull and the stock Rust clipper.
OpenCASTp uses the `literature` definition and its Python backend.

| Structure | Retained atoms | DFND wet parents and hull openings | OpenCASTp features with a shared carrier |
| --- | ---: | --- | ---: |
| [1CRN](1crn/index.md) | 327 | 9 pockets, 1 void, 9 openings | 2 of 2 |
| [2LYZ](2lyz/index.md) | 1,001 | 22 pockets, 10 voids, 22 openings | 15 of 17 |
| [2PK4](2pk4/index.md) | 745 | 13 pockets, 3 voids, 13 openings | 19 of 19 |

A shared carrier is a tetrahedron with the same four original
source atoms. It identifies a location in both calculations. An
opening count describes a chosen boundary. A volume describes
the specified domain and probe model. Each comparison retains
these definitions alongside the reported values.

## Questions answered by fixed positions

- **1CRN.** A point in the common tetrahedron belongs to DFND's
  enclosed `VOI-1`. All selected atoms enter the fit check.
  Its local probe limit lies between 1.565562 and 1.565563 Å.
- **2LYZ.** A 1.4 Å sphere can follow the verified five-segment
  route between the two inner mouths and reach one opening of
  the hull. The straight segment collides. The route clearance
  bounds quantify the stated route. See the
  [lysozyme control](2lyz/index.md#bounds-along-the-verified-routes).
- **2PK4.** The largest chart set covers 66 hull planes around
  one opening. The archived CASTp output supplies original
  lining IDs. The protein-only control places probes at the
  nine deposited ACA atom centers at both 1.0 and 1.4 Å.
  See the [ligand-position control](2pk4/index.md#probe-fit-at-the-deposited-ligand).

## Reproduce the comparison

From the TopoMT checkout use the stock companion and a fresh
scratch directory. The original OpenCASTp source export must
match the recorded package hash. Select `1crn`, `2lyz` or
`2pk4`. Keep the coordinates, reference atom map and probe units
shown in each receipt.

```bash
out=$(mktemp -d)
revision=a5422a58f834b75d61711a02c2b76d03c849e967
git -C ../opencastp archive "$revision" src | tar -x -C "$out"
PYTHONPATH="$out/src${PYTHONPATH:+:$PYTHONPATH}" \
  python -m devtools.benchlab.static_molecular_panel 2pk4
```

The ligand-position control measures spherical probe fit and
connectivity on the protein from a deposited holo structure.
The reported access belongs to individual coordinates. Whole
ligand occupancy and prediction on held-out structures need
their own measurements.
