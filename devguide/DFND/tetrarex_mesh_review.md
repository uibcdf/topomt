# TetraRex as an ordinary mesh provider for DFND

**15 December 2026 · [TetraRex #1, now T-Rux](https://git.uibcdf.org/MolI/trux/issues/1)
· [TopoMT #197](https://git.uibcdf.org/MolI/topomt/issues/197).**
TetraRex's `topology` profile is a good candidate for initializing
DFND. Adoption remains deferred. The current public route uses SciPy.
This receiving experiment used an isolated temporary build. No installed
dependency, provider selection, default or public attribution changed.

**Follow-up on the second local snapshot.** The
[symbolic replay](tetrarex_symbolic_replay.md) covers all 77 inputs
and traces nine system and radius combinations through DFND. The
strict refusals below remain reproducible under the strict policy.

## What passed and what stopped

On the 77 packaged synthetic PDB files at TopoMT `47a8fdc`, SciPy
Delaunay returned a mesh on every input. TetraRex in serial ordinary
mode returned **68 meshes** and declined **9 exact power ties**.
Every returned mesh had the same unordered four-atom supports as
SciPy. All 68 also passed the lookup and reciprocal incidence checks
below. These 77 files include synthetic inputs outside published
BenchLab units. They do not represent a sample of proteins.

| Explicit tie | Selected sites |
| --- | ---: |
| separated_gates | 6 |
| argon_cube | 8 |
| parallel_passages | 16 |
| pathological_perfect_cube | 61 |
| rough_surface | 75 |
| twin_hexagonal_pores | 128 |
| surface_groove | 240 |
| surface_funnel | 557 |
| surface_cleft | 1583 |

The jittered cube, regular tetrahedron and narrow tube passed.
The rejection is consistent with the snapshot's documented strict
tie policy. SciPy's choice on a tie is one observation. Our
[diagonal controls](strict_contact_contract.md#what-survives-retriangulation)
explain why a different valid triangulation can change dry supports
even with the same physical openings. A reproducible tie policy,
the affected input indices and the effective provider must be visible.
Never jitter molecular coordinates silently.

## What we would consume

The TetraRex developers' initial `devguide/results.md` reports a
2.76× basic mesh ratio on 5CNA and 3.61× on 8GLV chain QN. Their
separate 1024-site 5CNA experiment replaced only the triangulator and
measured median graph times of 863.5 ms with SciPy and 869.5 ms with
TetraRex. The measured TopoMT source hashes for `delaunay_mesh.py` and
`dfnd/graph.py` match `47a8fdc`. Those measurements used an earlier
TetraRex build. This replay evaluates compatibility. A speedup of the
complete DFN remains unestablished.

- Pass prepared ordinary site coordinates in nm. TopoMT owns source
  indices, radii, probe, selection and frame. A separate weighted
  triangulation has a different meaning. Preserve SciPy for independent
  comparison and the other 2D and higher-dimensional hull operations.
- [DelaunayMesh](../../topomt/delaunay_mesh.py) needs the oriented
  tetrahedra and their opposite-face neighbor columns. Preserve a
  sorted copy for residence and unordered atom supports. Keep the
  snapshot immutable, retaining int32 only where the consumer allows it.
- In [DFN construction](../../topomt/dfnd/graph.py), use the supplied
  reciprocal slots in place of searching each destination row. Evaluate
  gates on `faces.vertices` and gather via `faces.ids - 1`. The current
  code already evaluates each unique gate once. The potential saving is
  in identifying the faces, edges and owners. Check intrusion, split
  regions, shared polygons and strict clipping independently.
- The six pairs refer to sorted local sites. Preserve the one-based
  first-appearance convention within a mesh and verify each lookup.
  [The edge correction](../archive/dfnd_edge_identity.md) fixes a
  mismatch in the existing consumer that surfaced during this review.
  Match across meshes by source atoms and physical evidence.
- Test explicit recovery on ties, failure and the snapshot's 40,000-site
  limit. Include the triangulator, version and tie policy in provenance
  and cache decisions. Credit the provider actually used. Measure time
  to immutable substrate, first strict query, repeated probes and
  successive frames separately. Neither a single mesh nor matching
  cells qualifies the full DFND or public feature comparison.

## Reproduce the snapshot

The sibling checkout had no commit at inspection. On Ixtlilton in
`MolI_dev@3.14` the command below in the TetraRex root identified the
inputs as `2af19603c12f298627bf5bf9e9782b15bc4003bb9089460ad86fcb1e85ea065b`.

```bash
export LC_ALL=C
sha256sum Cargo.toml Cargo.lock src/*.rs python/tetrarex/__init__.py | sha256sum
```

Copy only these sources into managed scratch. Build there with
`cargo build --offline --frozen --release --features python --lib --jobs 1`
and the active Python interpreter. In the temporary package, expose
the resulting `libtetrarex.so` as `python/tetrarex/_native.so`.
The tested binary SHA-256 was
`766bcb595998c853ed2951d4ad5fb78b372a99eb04087c51c20be422e4dc6736`.
Use that temporary `python` directory on the module search path of
one process in the TopoMT root. Keep numerical thread pools at one.

This check follows the DFND coordinate reader. MolSysMT reported a
legacy PDB bond inference warning. The test uses selected coordinates
only. Its combined path, PDB and coordinate digest was
`7b3caf8693cbb082fc4983b1ccd7b79cae92f31c5561befaae38e88ab6f2a3fe`.
The replay took 5.65 s and peaked at 278220 KiB RSS including loading
both providers, reading inputs and testing arrays.

```python
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import molsysmt as msm
import numpy as np
from scipy.spatial import Delaunay
import tetrarex as trx
from topomt import pyunitwizard as puw
from topomt.dfnd.graph import DelaunayFlowNetwork as DFN

def read(pdb):
    system = msm.convert(str(pdb.resolve()), to_form='molsysmt.MolSys',
                         structure_indices=0)
    ids = DFN._select_atoms(system, 'all', 'exclude')
    xyz = msm.get(system, selection=ids, coordinates=True)
    return np.ascontiguousarray(puw.get_value(xyz, to_unit='nm')[0], dtype=np.float64)

def check(mesh, n):
    cells, nbr, slots = mesh.simplices, mesh.neighbors, mesh.neighbor_slots
    assert np.array_equal(np.unique(cells), np.arange(n))
    r, s = np.where(nbr >= 0)
    j, k = nbr[r,s], slots[r,s]
    assert np.all(nbr >= -1) and np.all(slots[nbr == -1] == -1) and np.all(k >= 0)
    assert np.array_equal(nbr[j,k], r) and np.array_equal(slots[j,k], s)
    assert np.array_equal(mesh.faces.ids[j,k], mesh.faces.ids[r,s])
    faces = np.sort(cells[:, [[1,2,3],[0,2,3],[0,1,3],[0,1,2]]], axis=2)
    edges = np.sort(cells, axis=1)[:, list(combinations(range(4), 2))]
    for table, expected in ((mesh.faces, faces), (mesh.edges, edges)):
        assert table.ids.min() == 1
        assert np.array_equal(table.vertices[table.ids-1], expected)
        flat = expected.reshape(-1,expected.shape[-1])
        _, first = np.unique(flat, axis=0, return_index=True)
        assert np.array_equal(flat[np.sort(first)], table.vertices)
    counts = np.bincount(mesh.faces.ids.ravel())
    assert np.array_equal(counts[mesh.faces.ids], 1+(nbr >= 0))

def supports(cells):
    result = set(map(tuple, np.sort(cells, axis=1).tolist()))
    assert len(result) == len(cells)
    return result

folders = ('topomt/data/synthetic', 'topomt/data/systems/synthetic')
files = sorted(p for folder in folders for p in Path(folder).glob('*.pdb'))
digest = sha256()
results = Counter()
for path in files:
    p = read(path)
    digest.update(path.as_posix().encode() + b'\0' + sha256(path.read_bytes()).digest()
                  + sha256(p.tobytes()).digest())
    baseline = supports(Delaunay(p).simplices)
    try:
        mesh = trx.triangulate(p, profile='topology', threads=1)
    except ValueError as exc:
        if str(exc) != 'exact power tie':
            raise
        print(path.stem, str(exc))
        results['tie'] += 1
    else:
        check(mesh, len(p))
        assert supports(mesh.simplices) == baseline
        results['same'] += 1
print(results, digest.hexdigest())
```

Repeating this against a later snapshot requires a new source identity
and review of any changed acceptance or tie policy. Keep the refusal
list and physical controls separate from timing results.
