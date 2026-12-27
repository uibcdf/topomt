# Does the arm keep narrowing beyond the window?

Moving a cut between two identical sections of one arm can change
the size of a chamber while preserving all four exits. In the
[previous study](window_scales.md) the inner cut left out 21.8%
of the construction chamber. What happens if we look at the next
constriction along the arm?

## Read three constrictions together

Starting at the core, sample the free area for the probe center
every 0.625 Å along the supplied straight leg before the bend.
Measure the area inside a 2.5 Å square perpendicular to the leg.
A constriction here is a sampled minimum with less area than both
adjacent samples. The probe radius is 0.9375 Å.

Take a candidate with more connected space inward than outward
at both one and two probe diameters. Find the preceding and following
constrictions, even if they fail this volume test. Does the free area
decrease at both steps? If so, the middle section marks a transition
toward a narrower passage. Missing neighbors and overlapping bounds
can leave the answer unresolved. The [protocol](window_transition_protocol.md)
specifies how to compare several candidates.

In the two multiscale profiles used to develop this test, the interior
5 Å cut leads back into a wider space. The 10 Å cut in the single-window arm
leads into a narrower passage and wins the comparison. Repeating
the pattern still leaves both 10 and 20 Å in contention. The earlier
[paired apertures](paired_apertures.md) also remain ambiguous. In the
widened variant the bend still limits what we can see at 20 Å.

## Change four atoms outside a fixed chamber

In the reserved arms, the construction chamber ends 12.5 Å from
the core. The alternative section at 5 Å has exactly the same pattern
of disks cut from the probe-expanded atoms. A single measurement of
area there cannot distinguish the two. Change only the radii of four
atoms at 15 Å. Even after adding the probe radius, their largest
radius is 2.34375 Å, less than the 2.5 Å gap to the chamber box.
This leaves the space inside that box unchanged.

| Distance from core | Free area in contracting arm (Å²) | Free area in reopening arm (Å²) |
| ---: | ---: | ---: |
| 5 Å | 0.4060–0.4202 | 0.4060–0.4202 |
| 7.5 Å | 1.3312–1.3614 | 1.3312–1.3614 |
| 10 Å | 1.7969–1.8355 | 1.7969–1.8355 |
| **12.5 Å** | **0.4060–0.4202** | **0.4060–0.4202** |
| 15 Å | 0.0979–0.1045 | 1.7969–1.8355 |

The table shows rounded bounds. The comparisons use the exact
rational endpoints. The earlier area and persistence test abstains
in both arms. With the new condition, the **contracting arm selects
12.5 Å**. The **reopening arm remains ambiguous**. Its section at
12.5 Å has identical inward and outward volumes at one diameter,
although the inward side still has 0.412 Å³ more at two diameters.

## How much space does the choice affect?

An early cut leaves out accessible space. A prism 7.5 Å long and
0.5 Å wide in both transverse directions fits between the two cuts.
All expanded atoms clear the entire prism and a free segment connects
it to the core. This alone proves a loss of at least **1.875 Å³** in
either arm.

The independent all-atom checker measures the full difference.
After cutting all four arms, the central region separates from
four others, each with its original outlet. The four paths stay
free and the straight chord to the turned outlet remains blocked.
The public `Topography.evaluate_feature_chamber` query on `CHA-1`
returns `multiple_extents`. The two strict backends agree with
each other and their volume bounds overlap the reference bounds
in both arms.

| Probe-center space on the Channel | Contracting arm (Å³) | Reopening arm (Å³) |
| --- | ---: | ---: |
| Common to both cuts, through 5 Å | 32.62512 | 32.62512 |
| Possible extent, through 12.5 Å | 48.00643 | 48.00643 |
| Disputed space between the cuts | 15.38131 | 15.38131 |

Choosing the first section would omit **32.04%** of the construction
volume while preserving every outlet. Both cuts pass the physical
partition checks. Moving the boundary changes which space a reader
could attribute to a chamber inside the channel.

The contraction signal depends on the passage beyond the chamber.
It can help a reader choose a section for a question about narrowing.
A unique physical boundary would require additional evidence.
The experiment leaves the registered Channel and its alternatives
available for inspection.

## Could the sampling miss the window?

A supplementary check keeps the atoms fixed and offsets the area
samples by half a step. The two stations nearest the window,
12.1875 and 12.8125 Å, then see exactly the same expanded atoms.
Their centers lie in the 12.5 Å plane, so the two sections are
mirror copies. Each has more free area than the intervening window.
Neither sample can be a strict minimum against its neighbor.
This checks the section signal alone. The [interval search](window_localization.md)
examines the space between the samples and recovers this window
at all three tested offsets.

## Reproduce the experiment

Use a new output path for each command. Save both rankings before
checking either arm. For the paired backend check, set `dfn_clip`
to the compiled TopoMT Rust clipping library.

```sh
python -m devtools.benchlab.window_transition predictions.json.gz
python -m devtools.benchlab.window_transition contracting.json.gz --verify predictions.json.gz --case contracting --rust-library "$dfn_clip"
python -m devtools.benchlab.window_transition reopening.json.gz --verify predictions.json.gz --case reopening --rust-library "$dfn_clip"
```

{download}`Frozen profiles and rankings <window_transition_predictions_v1.json.gz>` ·
{download}`Checked contraction <window_transition_contracting_v1.json.gz>` ·
{download}`Checked reopening <window_transition_reopening_v1.json.gz>`

In the box check, `changed_atoms` counts eight atom records.
They are the old and new radii at the same four sites. The
[tests](https://git.uibcdf.org/MolI/topomt/src/branch/main/tests/test_window_transition.py)
also check the matching disks, the inscribed prism and the
supplementary half-step control.

[TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179) ·
[Chamber registration in TopoMT #38](https://git.uibcdf.org/MolI/topomt/issues/38)

```{toctree}
:hidden:

window_transition_protocol
window_localization
```
