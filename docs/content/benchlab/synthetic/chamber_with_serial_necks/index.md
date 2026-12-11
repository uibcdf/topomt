# A chamber with two necks in series

A four-mouth channel can contain a central chamber and more than one
constriction along a single arm. Where should the chamber end if the
second constriction is narrower than the first?

This 108-atom model extends the [four-window chamber](../chamber_with_four_windows/index.md).
Four wall atoms around the outer east neck have radius 1.40625 Å.
The coordinates, atom IDs and other radii match the long-arm control.
In the atomic construction, the four inner windows delimit the chamber
at 2.5 Å from the center. A narrower east neck sits 7.5 Å from the center.

## The two necks play different roles

At the 0.9375 Å probe, exact atom-to-segment tests admit a straight
path from the center to each of the four mouths. The independent
topology check finds one connected region with four openings in the hull
and one chamber with four separate windows inside the reference box.
The chamber holds about 16.555093 Å³ of accessible probe-center volume.

At a probe radius of 1.171875 Å, the proximal window is still reachable
from the center. A direct geometric coverage proof excludes every
probe center on the complete distal cross-section, including points
outside the square used for the candidate scan. The distal neck can
therefore block escape along the east arm while the proximal window
remains open. At the two sampled neck planes, the largest fitting
probe radii are bracketed by 1.249990–1.250024 Å and
1.093745–1.093779 Å, respectively.

## Two rules for locating the chamber boundary

The [registered scan](protocol.md) estimates the largest fitting probe
in slices along each arm. The table gives the east result, where the
experiments differ. Distances are measured from the chamber center.

| System | Reference window (Å) | First resolved local minimum (Å) | Tightest sampled section (Å) |
| --- | ---: | ---: | --- |
| Straight long arm | 2.5 | 2.5 | Tied at 2.5, 5.0 and 7.5 |
| Moved east neck | 5.0 | 2.5 | 5.0 |
| Two offset windows | 2.5 | 2.5 | Tied at 2.5, 5.0 and 7.5 |
| Two necks in series | 2.5 | 2.5 | 7.5 |

The first-minimum rule locates all four windows in the reserved case.
In the moved-neck control, the old east window leaves a shallow local
minimum at its original position. The tightest-section rule locates the
moved east window and picks the wrong neck in the reserved case. The
scan measures individual sections of known arm directions and can leave
tied positions unresolved.

## What the strict DFN can represent

The Python backend finds 57 local regions in the one wet component
and assigns the center and all four mouths to that component. `Topography`
registers one `Channel` and its four `Mouth` children. An independent
volume partition of the carriers shows that a connected union of 15
whole regions reproduces the reference chamber exactly in this geometry.
That union is derived from the reference, so it measures what the
graph can represent. The [offset-window comparison](../chamber_with_two_offset_windows/index.md)
has positive residual error even at its best whole-region selection,
where the physical plane can divide a local region. The next study
will test whether the extent of the wider chamber separates the
proximal neck from later restrictions along the arm.

[Inspect the radius profiles and carrier result in Jupyter](inspect.ipynb).
{download}`Exact model <model_v1.json>` ·
{download}`Frozen section predictions <sections_v1.json.gz>` ·
{download}`Independent checks and comparison <reference_v1.json.gz>`

Re-run the two stages from the repository root.

```sh
python -m devtools.benchlab.chamber_boundary_sections sections.json.gz
python -m devtools.benchlab.chamber_boundary_reference sections.json.gz reference.json.gz
```

```{toctree}
:hidden:

protocol
inspect
```
