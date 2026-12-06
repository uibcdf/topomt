# Read the evidence behind a feature

A method supplies a feature's location and classification using its own evidence. The same public operations let you inspect an imported finding and a native finding. The definition of a measurement travels with its source.

## Read a saved CASTp pocket

The distribution includes CASTp output files for 1TCD. This example reads the original measurements locally.

```python
import topomt as tpm
from topomt import pyunitwizard as puw

saved = tpm.io.load_CASTp(dir_path=tpm.demo['TcTIM']['CASTp_1tcd'])
pocket = next(f for f in saved.values() if f.source == 'CASTp' and f.source_id == 'Pocket 1')
area = puw.get_value(pocket.solvent_accessible_area, to_unit='angstroms**2')
print(pocket.source, pocket.source_id, area)
print(pocket.external_measurements['length'].source_artifact)
```

CASTp reports a solvent-accessible area of **283.364 Å²** for this pocket. The length measurement points back to `output/1tcd.pocInfo`. The source ID identifies CASTp's record, while `pocket.feature_id` selects its entry in `saved`. CASTp also reports a molecular-surface area using a different surface definition. Use the [provider guide](third_party_engines.md) when comparing measurements or interpreting a mouth record from another engine.

## Why is my result empty?

The [shell with one opening](../benchlab/synthetic/shell_with_opening/topography.md) illustrates two different reasons for an empty map. These are recorded results for the same full-precision shell and the DFND local-capacity query. Only the listed settings change.

| Probe | Reporting filter | Public features | Evidence |
| --- | --- | --- | --- |
| 1.4 Å | `min_size=0` | One `Pocket`, one `Mouth` | An independent check connects the interior to one exterior opening. |
| 1.4 Å | `min_size=36` | None | The size filter hides the same pocket and its mouth. |
| 5.0 Å | `min_size=0` | None | The independent [large-probe exclusion](../benchlab/synthetic/shell_with_opening/index.md) excludes every probe center inside the finite hull. |

When a list is empty, check the probe, method and reporting filters. When a quantity or geometry is unavailable, check which information the source actually supplied. For example, reading only the CASTp pocket-information file can retain a length measurement while leaving atom labels unavailable. A missing measurement has no numerical value.

A physical opening and a registered `Mouth` are also separate observations. The [paired cubic lattices](../dfnd/classification.md) both have one free region and 49 verified openings at 0.4 Å. The regular lattice yields a neutral `Percolating` with no mouth children. The displaced lattice yields a `Channel` with 49 `Mouth` children. This difference belongs to the native wall-face classification and its promotion rule.
