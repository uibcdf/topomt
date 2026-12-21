# Which parts agree across plausible motif cuts?

For the [two-chamber tube](throat_volumes.md) and the
[paired junctions](../paired_channel_junctions/index.md), we
compare cuts with the required incidence. A region has a
stable assignment when every surviving cut gives it the same
role. A disputed region retains all its candidate roles. A region
with no assignment in any surviving cut has its volume recorded
separately.

## The two chambers on paired meshes

Both cut alternatives keep the original mouths on their
respective sides. On the 16-site mesh all assignments agree.
On the 20-site mesh at the starting probe, the two admissible
cuts disagree about **0.070524 Å³**. The independent split
places **0.035262 Å³** of this disputed support on each side.
Either whole-node assignment therefore misses or adds that
smaller volume on the left. The dispute survives at the last
open probe and vanishes when the passage closes and the carrier
has two disconnected wet pieces.

## The connector between the forks

The paired junctions retain four alternatives with two
degree-three junctions and the correct mouth incidence.
The two wider cuts merge both junctions and lose the connector,
so they fail the incidence criterion. Among the retained cuts,
about **2.701677 Å³** of support is disputed between the
junctions and the connector. The assigned connector can both
miss reference volume and include excess volume. The audit
retains those two errors per alternative, independently of
agreement about the four mouths.

In the four-arm crossing the accepted alternatives agree on
one degree-four junction. Their disputed volumes concern the
extent shared as candidates between junction and arm roles.
The records distinguish this from complete lack of assignment.

## Read the axial narrowing from the parent

The four-ring `throat_first` control has two physical openings.
The public [axial throat query](../../../user/reading_topography.md#where-does-a-straight-passage-narrow)
locates the clearance minimum at `(-0.25, 0, 0)` nm on both
meshes. The query returns the same limiting source atoms and
axial extent. The extent describes the connected interval on
that chord blocked by a stated, larger comparison probe.
The center-volume audit above describes three-dimensional
support and ownership of the rooms at the captured radius.
The [inferred chamber study](inferred_chambers.md) starts from
this public axial query and checks the actual volume and mouth
on each side of the derived plane.

From a TopoMT source checkout, construct the registered control and read the
motif on its parent. The BenchLab helpers receive the exact input centers and
radii. The last two lines use the same interface as a molecular result.

```python
from devtools.benchlab.mouth_competition import fixture
from devtools.benchlab.probe_access_volumes import native_result
from topomt.dfnd.api import _topography_from_dfnd_result

model = fixture('throat_first')
topography = _topography_from_dfnd_result(None, *native_result(model, backend='python'))
(parent,) = [feature for feature in topography.values() if feature.feature_type != 'mouth']
result = topography.get_feature_axial_throat(parent.feature_id)
print(result['throat']['position_nm'], result['throat']['extent']['length_interval'])
```

{download}`Assignment and volume audit <motif_extent_audit_v1.json.gz>`.

Run from a source checkout with a private output file.

```bash
python -m devtools.benchlab.motif_extent_audit extent.json.gz --backend python
python -m pytest -q tests/test_motif_extent_audit.py tests/test_feature_axial_throat.py
```
