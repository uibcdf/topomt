# The query graph and its decomposition

A mesh says which cells touch. A DFND query determines which of those contacts
are admitted for a probe, and which cells participate in the finite transit
graph. Connectivity is calculated from that graph rather than from a family name.

(shared-face-dfn)=
## Follow the probe through a shared face

Suppose the probe can cross from tetrahedron A to B and from B to C. Can
it travel from A to C inside those three cells? The answer depends on where
the probe enters B. In the six-carbon BenchLab control at 1.4 Å, two faces
of B each have two separate openings. The AB and BC gates lead to different
regions. At 1.0 Å a detour inside B connects them.
[Six-carbon geometry and analytical threshold](../benchlab/synthetic/separated_gates/index.md)

Use the shared-face query to ask this physical question. A node is one
connected region of probe **centers** in a solid tetrahedron. An internal
face patch gives an edge between the two local regions that meet there. A
free region with no exit still has a node. On the hull, adjacent free patches
form one opening when they meet along a free interval of their common edge.
A point on a shared triangular patch has positive clearance to every atom.
It therefore has a free neighborhood extending into both solid cells. Both
can accommodate a probe center. The local partition determines which other
patches the probe can reach after crossing. Hull openings retain their owning finite component. A path through the
outside solvent never joins two finite components.

Consider placing the center of the probe at a specified position. Its fit
depends on all atomic balls. If it fits on a shared face, both adjacent
tetrahedra contain that position, and the shared patch identifies the passage.
If it fits inside a chamber, the openings of its finite component tell us
where it can escape. For example, at the origin of the shell a 1.4 Å probe
reaches one opening, while a 3 Å probe fits there with no exit.
[Shell with an opening](../benchlab/synthetic/shell_with_opening/index.md)

```python
import topomt as tpm
from topomt import pyunitwizard as puw

system = str(tpm.systems['separated_gates']['separated_gates.pdb'])
topo = tpm.get_topography(
    system, method='dfnd', probe_radius=puw.quantity(1.4, 'angstroms'),
    connectivity_policy='shared_faces',
)
dfn = topo.dfnd.dfn
regions = dfn.region_graph
print([(len(c['region_ids']), len(c['opening_ids'])) for c in regions['components']])
# [(3, 1), (3, 1)]
```

The `cells` table retains every source tetrahedron and its local region IDs.
Each `nodes` entry identifies its tetrahedron, a strictly free witness in
rational nm, its incident patch IDs and its finite component. Each `patches`
entry identifies the three source atoms, a witness, its incident regions
and whether it lies on the hull. Use `dfn.graph.region_neighbors(region_id)`
to walk this network. The existing `dfn.graph.neighbors(tetrahedron_id)`
inspects mesh adjacency. Promoted public features carry `region_ids` and
`component_key`; on a promoted Mouth, `patch_ids` recovers the contributing
pieces of faces. Tetrahedron and source-atom support can overlap between
separate public features.

### When does the calculation need the interior?

For each atom DFND uses its own expanded radius, $r_i+p$. Its closed ball
excludes the probe center, including tangency. Input binary64 lengths in nm
define the model exactly. DFND evaluates signs and constructs intersections
with integer and rational arithmetic. The requested strict query uses zero
residence and permeability tolerances.

The four vertex atoms give an equal-power point and a bound that can certify
an empty tetrahedron. Under a checked condition on every additional ball
that could intersect the cell, an interior equal-power point connects the
free region. For an exterior point, radial projection onto the visible
faces determines which patches connect through the volume. These two cases
account for interior detours and for enclosed regions. If a nearby atom
invalidates the radial argument, DFND clips the full three-dimensional
power diagram to that tetrahedron and follows the strictly free vertices
and edges in each clipped cell.

The external-atom check also admits an exact search bound. Let $q$ be the
equal-power point, $P$ the common power of the four vertex atoms there, and
$R_{\max}$ the largest expanded atomic radius in the selection. Every atom
with strictly lower power has its centre within squared distance
$P+R_{\max}^2$ of $q$. The development Rust kernel searches the integer
coordinate ranges enclosing that sphere and checks the strict power inequality
on each candidate. The subsequent face-plane tests determine which candidates
can affect the tetrahedron. An exact power tie remains a tie.

The empty-cell tests need only the signs of powers and plane distances.
DFND can evaluate both from the integer numerators of the equal-power
point because its common denominator is positive. On an edge or a face,
an intersection created by clipping can have fractional coordinates even
when all original corners are integers. DFND carries a common denominator
through successive cuts and reconstructs the exact coordinates of the
surviving vertices. A face patch that shrinks to contact therefore closes
at the same radius, however small the last positive gap was.

The same intersections can be constructed in coordinates intrinsic to the
support. On an edge, each power bisector bounds a single interval parameter.
On a triangle, the difference of two atomic powers is affine, so its three
corner values define the entire cutting line in barycentric coordinates.
An edge of the clipped polygon lies on an original triangle side or a previous
cut. Intersecting that line with the next bisector gives the new vertex
exactly. Only the vertices of the surviving polygon need to be converted
back to Cartesian coordinates. The molecular BenchLab study measures this
construction in the development Rust kernel. [Protein study](../benchlab/molecular/index.md)

A blocked face can often be identified before constructing its power cells.
On an atomic edge, two expanded endpoint balls cover the segment as soon as
their radii sum to its length. On a triangle, even three covered edges can
surround a small free patch. DFND also bounds the minimum atom power throughout
the triangle before declaring the whole face covered. An inconclusive test
leads to the usual all-atom calculation, which can find several separate
patches. A blocked face prevents crossing there. The tetrahedron on either
side still receives an interior classification, including any enclosed free
region, and every solid dry tetrahedron remains in the [bank graph](dry_topography.md#bank-connectivity).

Two exact tests reduce the work on larger atom selections. At an equal-power
point, subtracting two atom powers cancels the squared length of the point.
DFND clears the common denominator once and compares the remaining integers
for every candidate atom. On an atomic edge, triangle or tetrahedron, DFND
chooses one vertex atom and bounds its power from above at **all** corners.
It discards any atom whose power exceeds that bound at **every** corner.
The difference of their powers is affine, so the discarded atom loses
everywhere on the simplex. Ties remain candidates. This works for unequal
radii and includes atoms outside the tetrahedron.
The [molecular pilot](../benchlab/molecular/index.md) applies these tests
to crambin and lysozyme.

Both routes reuse each computed face or edge across its incident cells.
Exactly flat tetrahedra contribute no volume. When opposite solid cells
triangulate a coplanar interface differently, DFND intersects the triangles,
checks exact coverage on both sides and joins regions through free pieces
of the overlap. These crossings live in the `seams` table. Incomplete
coverage, a fold or inconsistent patch incidence stops assembly with an error.
[Geometric derivation and controls](../benchlab/synthetic/isolated_tetrahedron_connectivity.md)

This query classifies finite regions by the catalog's topological family.
The number of openings and their ownership are physical results of the
stated hard-sphere model. A one-opening family alone supplies no evidence
of ligand binding. The strict query supplies witnesses and connectivity.
Centerline coordinates, curved opening areas, intra-region solvent volumes
and finer morphological descriptors need additional measurements. The gate-radius
summaries of a Mouth describe the local triangular carriers of its patches.
The whole-tetrahedron carrier volume can overlap between features that share
a tetrahedron. For the inclusive local capacities, morphological descriptors
and historical BenchLab comparisons, the default query is
`connectivity_policy='local_capacity'`. The remainder of this chapter
describes that default.

## Nodes and transit policy

Let $r_T$ denote the resident predicate and $k_T$ the number of locally admitted
faces of cell $T$, after the selected intrusion policy. The implemented rules are

| State | Predicate | Role |
| --- | --- | --- |
| Resident transit | $r_T$ | Participates in the transit graph and resident support. |
| Transit connector | $\neg r_T$ and $k_T\ge2$, when enabled | Participates in the graph, without resident volume. |
| Terminal contact | Nonresident, with one admitted contact | Contact information without through-connectivity. |
| Non-transit | Remaining nonresident cells | Outside the finite transit node set. |

`transit_policy='with_connectors'` enables the second row. Under
`resident_only`, finite transit nodes are the resident cells; nonresident
connector candidates are retained as terminal-contact diagnostics.

This distinction preserves the actual graph policy. It does not establish that
a physical probe passes through a cell in which its exact existential residence
capacity is insufficient. That {ref}`interpretation question <residence-and-paths>`
cannot be settled by naming the cell a connector.

## Edges and the common exterior

An internal transit edge requires both incident cells to be finite transit
nodes and **both incidences** of their shared face to be admitted. An incidence
is the face as seen from one of its two neighboring cells. Its cached capacity
is identical on both sides, but intrusion policy can give different admission
states: each cell has its own opposite apex. Under `block_suspect`, one side
can be blocked while the other passes. The edge then remains absent on both
records. Marginality does not impose a second, stricter capacity threshold.

OCEAN is a virtual exterior node, represented natively by `-1`. It has no finite
tetrahedral geometry, residence capacity or volume. An admitted hull contact of
a finite transit cell supplies a graph connection to that root.

This is an abstract exterior connection. A locally admitted hull face is not
automatically an all-atom-free boundary patch. The
[boundary chapter](exterior_and_boundaries.md) explains the stronger condition.

## The decomposition

Remove OCEAN and its incident edges, then compute connected components of the
remaining finite transit graph. For each component retain:

- the full transit support and its atom-defined tetrahedra;
- its resident subset and connector subset;
- resident subregions and local state diagnostics;
- its hull contacts, grouped into native exterior links;
- all relevant query, support and source identities.

Removing the root prevents the surrounding exterior from merging all accessible
components through one shared node. It is a finite-region construction, not a
proof that each result is a separate connected component of the complete
physical admissible set $F_p$.

Resident-only connectivity answers another question: how resident nodes group
when connector nodes are excluded. A transit component can contain several such
connected subsets. The current raw `residence_regions` field instead stores
**one resident aggregate per transit component with resident content**, with
connectors listed separately. It does not export one record per resident-only
connected subset. Use the recorded supports rather than inferring that count
from the length of the field.

## Follow a multi-cell graph by hand

```{figure} figures/finite_decomposition.svg
:alt: Before removing OCEAN, its edges join the A-C-B and D-E groups through the exterior. After removal these are separate finite components, alongside the isolated resident cell S. C is a connector.

An abstract policy illustration, not a geometrically certified arrangement of
atoms. Circles are resident cells; the diamond is a nonresident connector.
Lines stand for admitted graph contacts, not center trajectories.
```

Assume only the drawn contacts are admitted, and enable connectors. The three
finite components after removing OCEAN are $\{A,C,B\}$, $\{D,E\}$ and $\{S\}$.
The first contains two resident-only connected subsets, $\{A\}$ and $\{B\}$,
joined through connector $C$. Its current raw residence record would aggregate
$\{A,B\}$, retaining $C$ separately. The sealed resident cell $S$ remains a component despite
having no exterior contact. Keeping OCEAN would join the first two groups through
the root and hide their finite separation.

Switching to `resident_only` removes $C$ from the transit node set, yielding four
finite components: $\{A\}$, $\{B\}$, $\{D,E\}$ and $\{S\}$. By contrast,
`min_size=3` under the original connector policy leaves all three raw components
intact, but includes only $\{A,C,B\}$ in the compatibility reporting view: the
current size filter counts **transit cells**, including connectors.

The diagram establishes the consequences of the stated graph rules. It supplies
no atomic geometry realizing the nonresident connector, no count of physical
boundary patches, and no physical crossing certificate. Those require the
separate [local-capacity](local_capacities.md) and
[boundary](exterior_and_boundaries.md) arguments.

## What the result retains

The raw result includes all finite cell/face records, `wet_components`,
`residence_regions`, `external_links` and dry-side information. The historical
name `wet_components` includes finite transit components; it does not imply that
every constituent cell is locally resident. Inspect `resident_node_indices`
and `transit_connector_node_indices` in the typed view when that distinction
matters.

The bank graph uses the complement of finite transit nodes and is described in
[dry topography](dry_topography.md). Its node set differs from local nonresidence
when connectors are enabled.

## Decomposition, analysis and reporting

The component search precedes morphology and catalog naming. A reporting
threshold such as `min_size` can suppress a public/compatibility view without
removing the underlying raw component or changing its connectivity.

For the tetrahedron there is one finite cell. At 1.2 Å it is resident and all
four faces are admitted. At 1.4 Å it is still resident, with no admitted face.
At 1.7 Å neither resident nor connector conditions admit it into the finite
transit graph. Those outcomes follow before any Pocket/Void/Percolating name
is assigned.

**Reading check:** why can changing `min_size` remove a displayed finding without
changing the raw decomposition, while changing transit policy can change it?

```{dropdown} Check your reasoning
`min_size` filters an already decomposed result. Transit policy determines which
nodes enter that decomposition. In the diagram, filtering hides small groups;
removing connector C actually separates A from B. Neither operation changes
cached local capacities.
```

## Advanced inspection: one face, two owner states

The existing closed shell makes the distinction concrete. At 0.2 Å, face support
`[13, 23, 26]` has shared gate capacity 0.1198879391121351 nm. With `flag_only`
both incidences pass. Switching to `block_suspect` blocks one incidence; neither
record then has a transit edge. This describes the implemented graph policy,
without certifying a physical path through the face.

To reproduce it, save {download}`closed_shell.py <examples/closed_shell.py>` in
your working directory, and put the canonical
{download}`input.json <../benchlab/synthetic/closed_shell/artifacts/closed_shell_v1/input.json>`
and {download}`input.pdb <../benchlab/synthetic/closed_shell/artifacts/closed_shell_v1/input.pdb>`
in `shell_input/`. The script restores full-precision coordinates, checks the
frozen input hash/radii and runs the public molecular route. The PDB supplies
dummy topology; no new molecular system or external engine is downloaded.

```python
from pathlib import Path
from closed_shell import analyze_closed_shell
from topomt import pyunitwizard as puw

shell_topography = analyze_closed_shell(Path('shell_input'))
blocked = shell_topography.dfnd.at_probe(
    puw.quantity(0.2, 'angstroms'), gate_intrusion_policy='block_suspect'
)
face_pair = [f for f in blocked.raw['faces']
             if sorted(f['atom_indices']) == [13, 23, 26]]
assert len(face_pair) == 2
assert face_pair[0]['R_gate'] == face_pair[1]['R_gate']
assert {f['permeability_state'] for f in face_pair} == {'permeable', 'non_permeable'}
assert not any(f['transit_edge'] for f in face_pair)
assert any('blocked_by_intrusion_policy' in f['flags'] for f in face_pair)
baseline = [f for f in shell_topography.dfnd.raw['faces']
            if sorted(f['atom_indices']) == [13, 23, 26]]
assert all(f['permeability_state'] == 'permeable' for f in baseline)
```

The records keep their owner/neighbor IDs and source atoms. Locate the support
by its atoms rather than assuming a local face number survives another mesh
revision. [Local capacities](local_capacities.md#the-apex-intrusion-policy)
define the exact heuristic behind the flags.

## Advanced inspection: a many-cell center

On the same result, the reported Void with the most transit cells has several carrier cells. Its
public center can be recovered from their geometry:

```python
import numpy as np

shell_void = max(shell_topography.get_features(by='type', value='void'),
                 key=lambda feature: len(feature.tetrahedron_indices))
shell_component = shell_topography.dfnd.dfn.components[shell_void.component_id]
resident_aggregate = next(
    region for region in shell_topography.dfnd.raw['residence_regions']
    if region['component_key'] == shell_component.component_key
)
assert resident_aggregate['tetrahedron_ids'] == shell_component.resident_node_indices
network = shell_topography.dfnd.network
nodes = shell_component.node_indices
cell_vertices = network.atom_coords[network.tetra_atoms[nodes]]
cell_volumes = network.mesh.simplex_volumes[nodes]
centroid_nm = np.average(cell_vertices.mean(axis=1), axis=0, weights=cell_volumes)
np.testing.assert_allclose(
    puw.get_value(shell_void.center, to_unit='nm'), centroid_nm, rtol=0, atol=1e-13
)
```

This is a **carrier centroid**, distinct from the optimized residence centers
of individual cells. The [measurement definition](measurements.md#centers-and-placement)
explains why it is not a guaranteed free placement point. For a many-cell public
Mouth and its parent/support mapping, follow the existing
[three-case walkthrough](../benchlab/synthetic/public_topography.md).

## Advanced inspection: residence and component-side neighbors

On that 0.2 Å result, the origin component has 95 resident cells and three
nonresident connectors. The native graph neighbor view exposes both meanings:

| Filter | Neighbor selection |
| --- | --- |
| `side='wet'` / `side='dry'` | Compatibility local residence / nonresidence. |
| `component_side='wet'` | Wet carrier nodes, including nonresident connectors. |
| `component_side='dry'` | Bank nodes outside the finite transit set. |

On a `shared_faces` result, a tetrahedron with zero volume remains in the
unfiltered mesh adjacency. Filtering by either component side skips it.
Every full-dimensional tetrahedron classified as dry remains available through
the [bank graph](dry_topography.md#bank-connectivity).

```python
graph = shell_topography.dfnd.dfn.graph
connector = shell_component.transit_connector_node_indices[0]
adjacent = shell_topography.dfnd.mesh.neighbors(connector)[0]
assert connector in graph.neighbors(adjacent, side='dry')
assert connector in graph.neighbors(adjacent, component_side='wet')
assert connector not in graph.neighbors(adjacent, component_side='dry')
assert connector in graph.neighbors(adjacent, side='dry', component_side='wet')
```

Both filters select from face adjacency, rather than restricting to admitted
transit edges. Check recorded `transit_edge` for flow connectivity and graph
depth. A missing transit-role context in older diagnostic records makes the
component-side filter explicitly unavailable. Existing residence-side behavior
is preserved; repeated selections inspect only the at-most-four neighbors.
