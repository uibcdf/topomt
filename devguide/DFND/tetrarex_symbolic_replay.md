# How much of DFND survives a different tie policy?

**15 December 2026 · [TetraRex #1, now T-Rux](https://git.uibcdf.org/MolI/trux/issues/1) ·
[TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180).**
The new TetraRex snapshot returned 77 ordinary meshes when symbolic
tie resolution was requested. In nine selected system and radius
combinations the observed counts of finite wet components, openings and
public feature types agreed with the SciPy route. Dry banks can change
even between two deterministic orders of the *same* provider.

## Which controls depend on the tie key?

On TopoMT `ac30335` use the [original receiving protocol](tetrarex_mesh_review.md#reproduce-the-snapshot)
and the new local source identified below. The 68 strict successes
reproduced the SciPy tetrahedron sets. The other nine now report
`GeometryError` with a category, code and five site indices. Treat these
as indices in the prepared coordinates. Translate them through the
selection to recover the molecular atoms. A conflict can occur during
construction even if the final triangulation is unique.

For each input we also requested two symbolic meshes, one ordered by XYZ
and one by increasing original selected row number. In the reversal test
each key travels with its site. We reversed the nine tied inputs for
both policies and recovered identical supports within each policy.
All returned meshes passed the earlier site, face, edge and reciprocal
neighbor checks. We used one CPU. The warning about legacy PDB bond
inference recurred. No bond information entered the mesh test.

| Strict tie | SciPy rows including flats | Cells in each symbolic mesh | Cells common to XYZ and row key |
| --- | ---: | ---: | ---: |
| argon_cube | 6 | 6 | 6 |
| pathological_perfect_cube | 160 | 140 | 140 |
| rough_surface | 252 | 237 | 141 |
| surface_cleft | 8814 | 7217 | 7217 |
| surface_funnel | 2677 | 2185 | 2185 |
| surface_groove | 913 | 745 | 745 |
| parallel_passages | 31 | 28 | 20 |
| separated_gates | 4 | 4 | 4 |
| twin_hexagonal_pores | 519 | 452 | 317 |

Of these nine, only `separated_gates` has the same complete set of
unordered tetrahedra as SciPy. This comparison includes any flat SciPy
rows. Within TetraRex, the choice of order changes the support in
three systems even though both orders give the same cell count.

## What reaches Topography?

Use the original packaged PDBs, `shared_faces`, `positive_area`,
`min_size=0` and one Python worker. Substitute only the ordinary mesh
construction in the process running the test. All counts below refer
to the received coordinates and radii. A pair of counts gives SciPy
then symbolic XYZ. A node is a connected local wet region. One wet
tetrahedron can contain several nodes.

| PDB and probe (Å) | Wet nodes | Dry tetrahedra | Dry banks | Wet components / openings, both | Topographic features, both |
| --- | ---: | ---: | ---: | ---: | --- |
| separated_gates 1.0 | 4 / 4 | 0 / 0 | 0 / 0 | 1 / 1 | 1 percolating |
| separated_gates 1.4 | 6 / 6 | 0 / 0 | 0 / 0 | 2 / 2 | 2 pockets, 2 mouths |
| argon_cube 1.4 | 6 / 4 | 0 / 2 | 0 / 2 | 1 / 0 | 1 void |
| parallel_passages 1.4 | 42 / 42 | 0 / 0 | 0 / 0 | 2 / 2 | 2 pockets, 2 mouths |
| surface_groove 1.4 | 64 / 64 | 675 / 682 | 1 / 1 | 1 / 1 | 1 pocket, 1 mouth |
| surface_groove 2.2 | 33 / 34 | 704 / 711 | 1 / 1 | 1 / 1 | 1 pocket, 1 mouth |
| pathological_perfect_cube 0.4 | 160 / 186 | 0 / 0 | 0 / 0 | 1 / 49 | 1 percolating |
| pathological_perfect_cube 1.4 | 73 / 80 | 55 / 60 | 1 / 1 | 1 / 1 | 1 pocket, 1 mouth |
| rough_surface 1.4 | 163 / 160 | 80 / 83 | 19 / 38 | 36 / 8 | 28 voids, 8 pockets, 8 mouths |

The [whole-hull checker](../../devtools/benchlab/check_shared_faces.py)
independently verified region and boundary witness partitions on the
first four rows. For the other five we ran the frozen
[catalogue checks](../../devtools/benchlab/catalog_topology.py), including
the opening planes, admissibility of witnesses, public ownership and,
where specified, the locations of the cubic windows. These cover
different claims. Shared labels alone cannot settle morphology.

For `parallel_passages` and `rough_surface` we also ran the row keys.
The former kept its counts. In the latter the 83 dry cells formed **39**
banks. We mapped every local wet witness between SciPy and each symbolic
mesh in both directions, preserving exact rational coordinates. All
36 wet components matched bijectively. This tests correspondence on
the sampled witnesses, with the native point locator.

At 1.4 Å the geometric volume of wholly dry cells in `argon_cube` goes
from 0 to about 18.118 Å³. At 2.2 Å in `surface_groove` it goes from
3469.5 to 3456.0 Å³. This changes the integration domain for
[past-beach volume](strict_contact_contract.md#body-reach-and-contact).
Keep each sum tied to its mesh. Cross-provider comparisons should
integrate over the same physical target and match parents by positions.
A number of dry banks alone cannot define confinement.

## Decision

Keep the SciPy implementation and frozen evidence. The next receiving
test needs an identifiable published source, explicit provider and
tie metadata in cache and attribution, an agreed failure policy and
end-to-end timings. Compare immutable construction, first query,
repeated probes and reuse across frames. The independent runs here
do not establish a speedup. Row keys in this test simulate stable
identities on a single system. For changing selections or frames the
caller must preserve unique identities explicitly.

## Replay

The sibling checkout still had no commit. The original source identity
recipe gave `5b5a720a1bec9f06c97a3054bfd27f27a5e2a667a49c1db3bc5e4e2015d88489`.
The isolated release extension SHA-256 was
`04f294f5927439990e994c001b9a579214c2b44d8102ed4f496482bb8caecdc3`.
Both match the provider report. Locate `libtetrarex.so` directly in
the release directory for the configured Rust target. Keep the temporary
package on the import path of the experiment alone.

Use the [first replay](tetrarex_mesh_review.md#reproduce-the-snapshot)
up to and including `baseline = supports(Delaunay(p).simplices)`.
Finish that loop with the following block. The combined digest remained
`7b3caf8693cbb082fc4983b1ccd7b79cae92f31c5561befaae38e88ab6f2a3fe`.

```python
    tie = False
    opts = dict(profile='topology', threads=1)
    try:
        strict, report = trx.triangulate_with_report(p, **opts)
    except trx.GeometryError as err:
        assert (err.category, err.code) == ('degeneracy', 'exact_power_tie')
        assert len(set(err.site_indices)) == 5
        assert all(0 <= i < len(p) for i in err.site_indices)
        assert tuple(err.site_indices) == (*err.generating_sites, err.tested_site)
        tie = True
    else:
        check(strict, len(p))
        assert supports(strict.simplices) == baseline and report.events.shape == (0, 6)
        results['strict'] += 1
    answers = []
    keys = np.arange(len(p), dtype=np.uint64)
    for key in (None, keys):
        mesh, report = trx.triangulate_with_report(
            p, **opts, tie_policy='symbolic', site_keys=key)
        check(mesh, len(p))
        assert not report.weighted and report.threads == 1
        assert report.tie_key == ('coordinates' if key is None else 'site_keys')
        cells = supports(mesh.simplices)
        answers.append(cells)
        if not tie:
            assert cells == baseline
            continue
        perm = np.arange(len(p))[::-1]
        reversed_mesh, _ = trx.triangulate_with_report(
            p[perm], **opts, tie_policy='symbolic',
            site_keys=None if key is None else key[perm])
        check(reversed_mesh, len(p))
        assert supports(perm[reversed_mesh.simplices]) == cells
    if tie:
        a, b = answers
        print(path.stem, len(baseline), len(a), len(b), len(a & b),
              a == baseline, b == baseline)
        results['changed_ordering'] += a != b
        results['tie'] += 1
print(results, digest.hexdigest())
```

In a fresh process the following temporary test double intercepts the
mesh call only. The normal Qhull attribution wrapper is bypassed for
that substitution. Discard the experimental objects after inspection.
They have no supported provider provenance for export or reuse.

```python
from collections import Counter
from contextlib import nullcontext
from pathlib import Path
from unittest.mock import patch
import numpy as np
import tetrarex as trx
import topomt as tpm
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery

def probe_query(case, radius, order):
    paths = [p for d in ('synthetic', 'systems/synthetic')
             for p in (Path('topomt/data') / d).glob(case + '.pdb')]
    path, = paths
    q = DFNDQuery(probe_radius=puw.quantity(radius, 'angstroms'),
                  connectivity_policy='shared_faces', dry_adjacency='positive_area')
    called = []
    def mesh_only(name, function, points):
        assert name == 'qhull' and function.__name__ == 'Delaunay'
        keys = np.arange(len(points), dtype=np.uint64) if order == 'rows' else None
        mesh, info = trx.triangulate_with_report(
            np.ascontiguousarray(points), threads=1, profile='topology',
            tie_policy='symbolic', site_keys=keys)
        called.append(info)
        return mesh
    hook = (nullcontext() if order == 'scipy'
            else patch('topomt.delaunay_mesh.scientific_call', mesh_only))
    with hook:
        topo = tpm.get_topography(str(path.resolve()), method='dfnd', query=q,
                                  min_size=0, backend='python', workers=1)
    assert len(called) == int(order != 'scipy')
    return topo

def summarize(topo):
    data = topo.dfnd
    graph = data.dfn.region_graph
    dry = [i for b in data.dfn.components.dry for i in b.node_indices]
    pairs = sorted(len(c['opening_ids']) for c in graph['components'])
    features = dict(Counter(f.feature_type for f in topo.values()))
    print(len(graph['cells']),len(graph['nodes']), len(dry),
          len(data.dfn.components.dry), pairs, features)

from hashlib import sha256
from devtools.benchlab.check_shared_faces import reference_partition
from devtools.benchlab import catalog_topology as catalog
from devtools.reference_validator.model import Tetrahedron, point
from devtools.reference_validator.verify.geometry import volume
for case, radius in (('separated_gates',1.0), ('separated_gates',1.4), ('argon_cube',1.4),
                     ('parallel_passages',1.4),('surface_groove',2.2)):
    for order in (('scipy','xyz','rows') if case=='parallel_passages' else ('scipy','xyz')):
        print(case,radius,order,end=' ')
        topo=probe_query(case,radius,order)
        summarize(topo)
        net=topo.dfnd.network
        total=sum(volume(Tetrahedron(tuple(point(net.atom_coords[j].tolist())
            for j in net.tetra_atoms[i]))) for b in topo.dfnd.dfn.components.dry
            for i in b.node_indices)
        print('dry volume A3',float(total*1000))
        if case=='surface_groove':
            rec=catalog.read_reference(case)
            print(catalog.inspect(topo,rec,rec['profiles'][1]))
        else:
            path, = Path('topomt/data').rglob(case+'.pdb')
            print(reference_partition(topo,sha256(path.read_bytes()).hexdigest()))

for case, profile in [('pathological_perfect_cube',0),('pathological_perfect_cube',1),
                      ('rough_surface',0),('surface_groove',0)]:
    rec = catalog.read_reference(case)
    reference = rec['profiles'][profile]
    radius = float(reference['probe_angstroms'])
    for order in (('scipy','xyz','rows') if case=='rough_surface' else ('scipy','xyz')):
        print(case,radius,order,end=' ')
        topo=probe_query(case,radius,order)
        summarize(topo)
        print(catalog.inspect(topo,rec,reference))

from fractions import Fraction as F
from topomt.dfnd._anchor import locate_anchor
def locate(a, b):
    nodes = a.dfnd.dfn.region_graph['nodes']
    pairs = set()
    for node in nodes:
        x = tuple(map(F, node['witness_nm']))
        call = locate_anchor(b.dfnd, puw.quantity(list(x), 'nm'), backend='python')
        assert tuple(map(F, call['anchor_nm'])) == x
        assert call['fit']=='free' and call['component_id'] is not None, call
        pairs.add((node['component_id'], call['component_id']))
    assert len(set(x for x,y in pairs)) == len(pairs) == len(a.dfnd.dfn.components.wet)
    assert len(set(y for x,y in pairs)) == len(pairs) == len(b.dfnd.dfn.components.wet)
    return pairs
a = probe_query('rough_surface', 1.4, 'scipy')
for key in ('xyz','rows'):
    b = probe_query('rough_surface', 1.4, key)
    pairs = locate(a,b)
    assert pairs == {(y,x) for (x,y) in locate(b,a)}
    print(key,'matched components',len(pairs))
```
