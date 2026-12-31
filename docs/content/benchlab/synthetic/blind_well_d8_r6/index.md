# A blind well cut 8 Å deep

How far from the mouth can a probe center travel on the graph when the drill depth increases from [6 Å](../blind_well_d6_r6/index.md) to 8 Å?

{download}`Frozen argon PDB <../../../../../topomt/data/synthetic/blind_well_d8_r6.pdb>`.

## Check the complete well

The stored input has **172 argon atoms** of radius 1.88 Å. The drill
has a nominal radius of 6 Å. The independent [whole-hull reference](../reference_validator_report.md)
uses the exact decimal coordinates in the PDB and a 1.4 Å probe.
It finds one connected region reaching one connected hull opening.
The accessible volume for the **center** is approximately 0.373321 nm³.
This quantity excludes the additional space swept by the probe body.

Strict DFND on the same PDB gives one `Pocket` with one `Mouth`.
The public depth profile visits 60 local regions. A shortest
route from the deepest position to a region at the mouth crosses
**10 internal links**. Compare the three cuts at the same probe.

| Nominal drill depth | Local regions in the pocket | Maximum depth in crossings |
| --- | ---: | ---: |
| [6 Å](../blind_well_d6_r6/index.md) | 31 | 6 |
| [8 Å](../blind_well_d8_r6/index.md) | 60 | 10 |
| [12 Å](../blind_well_d12_r6/index.md) | 75 | 12 |

The number of crossings depends on the local mesh. It has no length
unit. The independent volume belongs to the exact decimal model.
The DFND check compares connectivity after reading the PDB into
floating-point coordinates.

## Read the depth from the pocket

Run this with the downloaded file in the working directory.

```python
import topomt as tpm

topo = tpm.get_topography(
    'blind_well_d8_r6.pdb', method='dfnd',
    probe_radius=tpm.pyunitwizard.quantity(1.4, 'angstroms'),
    connectivity_policy='shared_faces', min_size=0, workers=1,
)
(pocket,) = topo.get_features(by='type', value='pocket')
profile = topo.get_feature_depth_profile(pocket.feature_id)
print(len(profile['openings']), len(profile['regions']), profile['max_depth_hops'])
```
