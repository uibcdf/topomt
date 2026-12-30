# Can transverse sections separate the course from a lateral recess?

The [lateral-recess case](lateral.md) has an exposed straight
trench and a covered recess connected through a neck in one
bank. At the two smaller probe radii, both regions have the
same exterior mouth. The recess becomes enclosed when the
probe reaches 1.25 Å.

The [unequal-arm bend](../bent_trench_width/transverse_support.md)
showed how to require support across repeated transverse
sections. Here the recess is a lateral branch of the same
connected component. Its centre lies between the two end
planes of the measured course.

## Compare the two partitions

Use the archived 233-atom structure and the same straight
course at all three radii. For the open radii first delimit a
slab with two planes through the ends of the course. Then add
the neck plane, whose location and separating patch were
established independently in the original study.

On each layout, read the complete free transverse section
that contains the course at each station. Compare a piece
that appears at any sampled station with a piece that appears
at every sampled station of its interval. The two station
sets are the same ones used on the unequal-arm bend. Extend
the course only through portals joining eligible parts. The
region past the independently verified neck supplies a
separate reference for the covered recess.

## The neck plane supplies the boundary

With only the two end planes, the exposed course and the
recess centre belong to the same connected piece. The direct
geometry explains this result. The independently clear path
through the neck stays between the end planes. Repeatedly
sampling that piece can therefore retain the recess.

With the neck plane present, a section through the middle of
the trench can reach the distal piece. Sections farther along
the trench lack that route within their planes. Requiring
presence at every sampled section separates the distal region
from the measured trench support. Both ends of the clear test
prism remain in the trench support.

| Probe (Å) | Course support (Å³) | Recess support (Å³) | Outside both (Å³) |
| ---: | ---: | ---: | ---: |
| 0.9375 | 190.672 | 80.295 | 112.505 |
| 1.09375 | 169.227 | 62.478 | 94.975 |

These volumes use the supplied separator and the repeated-section
rule. The two station sets agree at both probes, the entire test
prism is included, and the selected course and recess have
disjoint interiors. With a single qualifying section, the
three-station set includes the whole recess at both radii. The
four-station set misses that short connection because it leaves
out the middle section.

Without the neck plane, both repeated-section tests retain the
recess witness at both radii. Repeated observation proves that
the course persists within the measured interval. Delimiting the
recess also requires finding and verifying a transverse separator
through which the recess communicates with the exposed course.
The [inferred-neck experiment](lateral_neck.md) tests this step
with the same course and the original probe radii.

## Read the change when the opening closes

The centre of the neck is at exact contact at 1.25 Å. The
archived independent plane check excludes every possible
passage across the neck. The recess centre still fits and
`Topography` reports it inside a `Void` of 48.043 Å³. The
open trench remains a `Pocket` of 229.557 Å³ with its mouth on
the exposed side. The measured course gives a local groove
candidate at all three radii.

After saving and reloading, each support retains its source
atom identities and positive curved wall areas. The walls of
the proximal and distal regions share four source atoms,
96, 117, 118 and 139. Even after the regions separate, those
atoms carry distinct wall patches on both sides.

## Reproduce the comparison

The replay uses the strict Python backend with SciPy/Qhull
and one worker. It checks against the archived independent
geometry and the paired Python and Rust capture. The public
reader verifies the registered supports and source wall
atoms again after a trusted local save and reload.

- {download}`0.9375 Å, open <lateral_12_transverse_v1.json.gz>`
- {download}`1.09375 Å, open <lateral_14_transverse_v1.json.gz>`
- {download}`1.25 Å, contact <lateral_16_transverse_v1.json.gz>`

```bash
out=$(mktemp -d)
for n in 12 14 16; do
    python -m devtools.benchlab.lateral_recess_transverse "$n" "$out/lateral_${n}_transverse_v1.json.gz"
done
```

```{toctree}
:hidden:

lateral_neck
```
