# Crambin and a common void support

Can a position identified in DFND be located in the coordinate system
used by another method? This control uses the archived 1CRN structure
with all 327 atoms in its coordinate records, one frame, the same
van der Waals radii and a spherical probe of 1.4 Å.

The OpenCASTp `literature` void has nine alpha-mesh carriers. One
shares the four source atom indices **93, 192, 227 and 232** with
a tetrahedron of strict DFND component 10. The free DFND witness lies
near $(9.4425,12.6038,6.0592)$ Å. An exact tetrahedron containment check
places it in that common carrier. The finite DFND graph gives it no
reachable hull opening. The match establishes a location for the two
measurements. Their void volumes still have separate definitions.

{download}`Archived 1CRN input <../../../../../topomt/data/CASTpFold_server/1crn.zip>` ·
{download}`Source identities and exact witness <mouth_pilot.json>` ·
[Replay for the molecular pilot](../2lyz/index.md#replay)

## Clearance and wall membership in the common void

The closest steric limit at the fixed point is between 1.565562
and 1.565563 Å after including every retained atom. At 1.4 Å
`Topography` gives the point to `VOI-1`. The captured void has
five tetrahedral support atoms and nine atoms with physical wall
patches. Its center volume at that radius is about **0.172 Å³**
within the atomic-center hull. These measurements also identify
the source atoms for reproducing the contact result.

{download}`Matched replay and atom roles <static_panel_v1.json>` ·
[Three-structure comparison](../static_comparison.md)

Save `1crn.zip` and `static_panel_v1.json` from the downloads.
Use the exact coordinate strings when retrieving the recorded feature.

```python
import json
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import topomt as tpm
from topomt import pyunitwizard as puw

receipt = json.loads(Path('static_panel_v1.json').read_text())
position = receipt['anchor_control']['points'][0]['position_nm']
with TemporaryDirectory() as folder, ZipFile('1crn.zip') as archive:
    pdb = Path(folder) / '1crn.pdb'
    pdb.write_bytes(archive.read('1crn.pdb'))
    topo = tpm.get_topography(
        str(pdb),
        method='dfnd',
        probe_radius=puw.quantity(1.4, 'angstroms'),
        connectivity_policy='shared_faces',
        min_size=0,
        workers=1,
    )
    query = topo.get_probe_access_profile(puw.quantity(list(map(Fraction, position)), 'nm'))
    (sample,) = query['samples']
    print(sample['feature_id'], sample['access'])
```

```text
VOI-1 enclosed
```

## Expanded molecular comparison

[Twenty-system comparison](../provider_comparison_20.md) ·
{download}`Matched provider receipt <provider_panel_v2.json.gz>`
