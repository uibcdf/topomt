# Does the same recess survive when the neck closes?

The [lateral trench](lateral_neck.md) has a recess behind a side
wall. The [paired trench](paired.md) has one exposed course and two
equivalent recesses at its ends. In both models the smaller probes
can reach the interiors from the original mouth. At 1.25 Å, each
neck closes at contact and the recess behind it still admits the
probe.

## Follow fixed points inside each recess

Start with the inferred separator in the lateral trench and the two
previously verified separators in the paired trench. Use a single
fixed sphere model and the same triangulation at all three radii.
At 0.9375 Å, choose up to five well-cleared points in each bounded recess
from the wet DFN and spread them across the sampled interior. Use
the original positions again at each larger radius. Keep the centre
of the exposed course as a separate control. The original reference
recess centres are reserved for validating the result.

## Check the extent as well as the points

Between the two open radii the neck planes stay fixed and the
expanded atomic spheres grow. Each distal piece occupies exactly
the free space on its side of the relevant cut. At 1.25 Å there is
no free patch on the complete neck plane. A connected void on the
distal side, with a witness inside the original piece, therefore
lies wholly within that smaller-probe recess.

The native component split and the continuity of each cut-defined
recess are separate observations. In the paired case the original
component is shared by both ends, so its split alone cannot tell
which enclosed volume continues which interior.

## Recovered identities

The selection found two qualifying points in each of the three
interiors. All six remained free at every radius. Every recess point
was first in the common `Pocket`. At contact the two points in each
interior agreed on the same enclosed owner. The volume intervals
agreed with the independent references shown here.

| Interior | 0.9375 Å (Å³) | 1.09375 Å (Å³) | 1.25 Å (Å³) | Enclosed owner at 1.25 Å |
| --- | ---: | ---: | ---: | --- |
| Lateral | 80.295 | 62.478 | 48.043 | `VOI-1` |
| Paired, left | 80.295 | 62.478 | 48.043 | `VOI-1` |
| Paired, right | 80.295 | 62.478 | 48.043 | `VOI-2` |

The feature identifiers belong to each capture. The two paired
voids have equal volumes and distinct positions. The single mouth
remains on the exposed course in both models. In the lateral case
the alternative 0.762 Å³ cut still belongs to the exposed `Pocket`.
The traced recess belongs to the separate void.

This verifies which volumes persist as the necks close on these
fixed sphere models. The local shape of the exposed course and the
choice of a principal feature remain separate questions.
The [matched trench ends](../slotted_trench/trench_ends.md#closure-can-coincide-with-loss-of-fit)
give a control where closure of a supplied cut excludes all center
positions on its distal side.
The [subsequent inference](../slotted_trench/trench_end_inference.md#find-an-enclosed-interior-before-proposing-its-boundary)
chooses candidate cut positions from the sampled descendants before
comparing them with the reference necks in this study.
The [irregular transfer](irregular_transfer.md) repeats the inference
after changing the floor and receiving an oblique entrance.

## Reproduce the measurements

The replay uses the strict Python backend with SciPy/Qhull and one
worker. The receipts record witness positions and access by radius,
volumes, the native inclusions and the result of the multi-radius
public query.

- {download}`Lateral recess <lateral_radius_lineage_v1.json.gz>`
- {download}`Paired recesses <paired_radius_lineage_v1.json.gz>`

```bash
out=$(mktemp -d)
for case in lateral paired; do
    python -m devtools.benchlab.recess_radius_lineage "$case" "$out/$case.json.gz"
done
```
