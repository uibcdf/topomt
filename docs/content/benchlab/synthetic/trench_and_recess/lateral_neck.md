# Can we find the neck without its position?

The [lateral trench](lateral.md) has a straight exposed course
and a covered recess. The [transverse section study](lateral_support.md)
started from a known separator. Here the search starts from the
course, the atom centres and the wet component reached from the
course. The reference plane and the known recess centre are held
aside until the proposed cut has been selected.

## Propose and check a cut

Use the most distant wet witnesses in a lateral hull direction to
propose an axis from the course toward a possible recess. Sample
sections through the projected atom layers and between neighboring
layers. In each section, treat every connected free patch on the
original component as a separate candidate. Block one patch at a
time on the full component, reopening every other crossing.

A candidate must preserve the course and its original mouth on one
side. The outlying witnesses must be in a distinct piece with no
remaining route to any original opening. Every blocked crossing
must join those two pieces. Compare the area intervals of the
qualified patches and retain ties. The minimum describes the tested
sections and the supplied course.

## The open neck and what happens at contact

The two open probes each yielded nine candidate patches. Seven
passed the partition check at each radius. The smallest admissible
patch was unique at both radii and lay on the independently verified
plane at **y = 5 Å**. Its area and the isolated volume agree with the
independent measurements. The original mouth stays on the course
side, which retains the entire clear trench prism.

| Probe (Å) | Selected patch area (Å²) | Isolated recess volume (Å³) | Exposed side volume (Å³) |
| ---: | ---: | ---: | ---: |
| 0.9375 | 0.411648 | 80.295 | 303.177 |
| 1.09375 | 0.099944 | 62.478 | 264.202 |

The exposed side includes every region joined to the mouth after
the cut. It is larger than the course support measured using the
end planes in the [transverse-section study](lateral_support.md).

At 1.25 Å, the original recess is already an enclosed `Void` of
48.043 Å³. The search within the remaining `Pocket` can still find
a small separating cut on another part of the bank. The selected
plane there is at **y = 3.125 Å**. It isolates a piece of **0.762 Å³**
within the exposed parent. The original recess lies elsewhere. The
same geometric test can therefore find
different features as the probe changes. Following the same recess
across radii requires tracking the interior support that it encloses.
The [recess lineage study](recess_lineage.md) follows those supports
through exact contact.

## A narrow crossing can have a bypass

In the [two-depression control](../surface_depressions_with_interior_bypass/pass_restrictions.md),
the two low passes each fail the cut test. Closing them together
also leaves one connected component through a route above the wall.
An independent all-atom check confirms clearance along that upper
path. Closing the entire divider separates the two sides, and both
still have access to the original opening. Neither trial delineates
an interior that the probe can reach only through the candidate neck.

## Reproduce the experiment

Use the strict Python backend with SciPy/Qhull and one worker. Each
receipt contains the candidate ledger or split test, with the
original wet and dry signatures for the captured structure.

- {download}`0.9375 Å, open <lateral_12_inferred_neck_v1.json.gz>`
- {download}`1.09375 Å, open <lateral_14_inferred_neck_v1.json.gz>`
- {download}`1.25 Å, contact <lateral_16_inferred_neck_v1.json.gz>`
- {download}`Two depressions, bypass control <../surface_depressions_with_interior_bypass/neck_rejection_v1.json.gz>`

```bash
out=$(mktemp -d)
for case in 12 14 16 bypass; do
    python -m devtools.benchlab.lateral_neck_inference "$case" "$out/$case.json.gz"
done
```

```{toctree}
:hidden:

recess_lineage
```
