# When does a probe cross a finite cubic lattice?

**Reference fixed before DFND, 16 December 2026.** Take 27 equal spheres
on the full Cartesian product $\{-d,0,d\}^3$ with $d=5$ Å and radius
$a=1.25$ Å. The {download}`input <input_v1.json>` uses exact binary
fractions in nm, in lexicographic order with zero-based site IDs.
There is no random displacement. The SHA-256 of the file is
`ccff876837e7a36d4e1795426e55863adb7d65642904bf4a74dee32764ac85f7`.

For each axis select the two opposite faces of the original center
hull $[-d,d]^3$. Can the center enter on one, stay inside and leave
on the other? Require distance strictly greater than $R=a+r$ from
**every** site for probe radius $r$. No exterior shortcut or periodic
image is allowed. Count connected free regions inside the hull and
connected free openings on its entire surface separately.

## Three thresholds

Inside one elementary cube the squared distance to the nearest site
is the sum of the three squared distances to the nearest grid planes.
Moving toward the cube center never decreases any term. Thus every
free point can reach that center by a straight segment. The same
argument on a square connects its free points to the square center.

- Each grid edge has maximum clearance $d/2$ before subtracting $R$.
  For $R<d/2$ each square joins its neighbors at free edge midpoints.
  At equality the midpoints touch expanded atoms, separating the
  24 exterior squares under strict clearance.
- The greatest distance to a nearest site on a square is $d/\sqrt{2}$.
  Below that threshold every neighboring pair of free cell centers
  connects through a square center. Four lines per axis, with the
  other two coordinates fixed at $\pm d/2$, cross the whole block.
  At or above the threshold every square is covered, including the
  internal ones. There is no detour.
- The greatest distance inside a cube is $\sqrt{3}d/2$. At or above
  this value no free center remains.

| Probe (Å) | Expanded radius (Å) | Free regions | Hull openings | Passage along each axis |
| ---: | ---: | ---: | ---: | --- |
| 0.625 | 1.875 | 1 | 1 | Yes |
| 1.250 | 2.500 | 1 | 24 | Yes |
| 1.875 | 3.125 | 1 | 24 | Yes |
| 2.500 | 3.750 | 8 | 0 | No |
| 3.125 | 4.375 | 0 | 0 | No |

## What would refute the result?

Compare the analytic predictions with the independent power-cell
validator. Check the twelve straight lines against all atoms. On the
same model compare the strict DFND partition of all region and hull
patch witnesses with the checked partition. For each axis collect the
free patches carried by triangles on the two selected faces. A common
finite owner must exist exactly in the three crossing cases.

Record the family, wall count, public mouths and fully dry cells
separately. No family name or triangulation is an independent reference.
A partition, ownership or passage disagreement requires review before
changing DFND. The study makes no prediction of local confinement and
includes no third-party detector.
