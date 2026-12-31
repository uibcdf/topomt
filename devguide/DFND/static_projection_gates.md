# Static DFND-to-Topography acceptance checks

This checkpoint assesses the [static delivery route](../topography_implementation_route.md)
before starting new protein studies. The [geometric stage-six closeout](stage_6_closeout.md)
qualifies its original panel. The gates below concern which scientific
interpretations and spatial relations can be delivered publicly.

| Capability | Verified scope | Remaining acceptance |
| --- | --- | --- |
| Nested wet features and motifs | The certified axial chain supplies distinct rooms, original mouths, internal portals and re-readable `part_of` relations. The nonaxial query exposes competing measured extents on its parent. | A wider unique admission rule must justify a particular nonaxial extent. Equivalent choices remain on the parent. |
| Wet family interpretation | The [irregular transfer](../../docs/content/benchlab/synthetic/trench_and_recess/irregular_transfer.md) keeps the inferred bend ends open and recovers both oblique recess necks. The [inferred-window comparison](../../docs/content/benchlab/synthetic/tapered_oblique_trench/inferred_windows.md) recovers both middle reference cores in two partitions on the rectangular and pentagonal faces, leaves the transition unresolved and verifies two local fold crossings. | A fold crossing leaves the neighboring shape extents open. Keep multiple candidate starting mouths explicit. Require whole-extent and access evidence before assigning the family or independently delimit a child. |
| Spatial support and atom roles | A certified chamber and a wet parent recover their own support, wall and contactable atoms. The three-trench comparison checks the original IDs after a trusted save and reload. The [shape extent readback](../../docs/content/user/reading_topography.md#how-much-of-a-pocket-has-each-local-shape) adds bound volume, openings and source carrier atoms to local observations. | Apply physical wall and contact tests to newly admitted nonaxial or groove support. A site with physical wall area can be outside the support mesh. |
| Dry relief and mixed interface | The [dry relief and interface](relief_and_interface_admission.md) checks cover an exposed cap, a buried or wet-carrier rejection, competing extents and explicitly selected participant patches on dry support. A declared association and a realized geometric patch can be read separately. The mixed local wet-wall relation preserves each wet owner's support. | Extend direction-independent relief discovery and general mixed incidence only where an independent construction warrants the new scope. Existing explicit dry and mixed registration can be qualified separately. |
| Chemical and molecular use | The current synthetic scope covers wall grouping and weights, contacts and posed volume on identified supports. | The contribution of accessibility to observed fragment occupation belongs to the molecular phase. |

The local width and depth of a `Cleft` describe shape. The exact
control shows that a larger probe can be trapped on that same source
geometry even though its smaller-probe course is open above. The
shallow control gives a separate, stronger result. Its complete
checked uniform-power partition has no interior clearance maxima
above the base clearance, so it cannot trap a larger probe in the
finite hull. The supplied extension leaves 4–5% of parent volume
outside the measured slab. Both outermost bands lose all fit when
their cuts close. The rest of the residual volume includes bands
which still meet the original opening at the base radius. The
matched lateral and paired controls retain distal volume after
closure. Check both outcomes on automatically chosen supports
before changing DFND classification or admitting a new child.
The current inferred sections establish the contrast on this panel.
The terminal sectors retain a witnessed detour without forming
separate cut components. The recess sections recover their independent
reference planes and volumes. The bent and irregular controls qualify
two open end cuts and two oblique separations. The internal-neck
control needs a mesh direction because the hull supplies no
candidate. The bend accounting ties one unassigned group to the
elbow and another to each end. Agreement between two station
sets holds within each layout, while the subdivision itself
introduces a spurious groove claim at the narrow end. The
margin is evidence of sensitivity on this source. Holding the
physical measurement windows fixed avoids that assignment change
across both tested partitions on the original bend and the
oblique taper. Only the supplied straight windows were qualified.
This work belongs to [#178](https://git.uibcdf.org/MolI/topomt/issues/178)
and [#38](https://git.uibcdf.org/MolI/topomt/issues/38).

## BenchLab and catalogue inventory

The [31 December source inventory](../evidence/static_synthetic_inventory_2026_12_31.json)
records 73 packaged PDBs, 94 navigable BenchLab study indices and
84 pages linked in the first column of the synthetic case table.
These are different units. The 46 candidate catalogue-to-study
matches use a catalogue link, a source download on an indexed study
page, an equal centre-and-element multiset or a shared case name.
The study downloads recover the deep narrow well, long pore and
both pocket-intruder inputs. Twenty-seven entries lack those direct
matches, including the legacy `pathological_thin_tube.pdb` alias.
Its centres equal those of the
2.5 Å catalogue case, and its raw fixed-column element encoding
differs. Preserve both files and resolve radii and source mapping
before treating a comparison as physically identical.

This is the source reconciliation step. Confirm each candidate's
coordinates, atom mapping, radii, probe and execution policy before
using the family coverage table. Unlinked entries need input review
to establish whether they are variants, shared studies or distinct
uncovered controls. Cases produced in code can have complete
evidence without a packaged PDB. The reference, scientific result
and installed replay belong to the tested profile, independently
of the catalogue-to-study identity.

The [matched separated-gates comparison](../../docs/content/benchlab/synthetic/separated_gates/index.md#where-do-the-original-detectors-find-pockets)
completes the two-probe synthetic comparison on the six frozen sites.
OpenCASTp and the original AlphaSpace2 run provide lateral support matches.
The independent route and hull certificates verify the connection at 1.0 Å
and its loss at 1.4 Å. The strength of each conclusion follows from its
own observable.

```bash
out=$(mktemp -d)
python -m devtools.benchlab.synthetic_inventory "$out/static_synthetic_inventory.json"
```
