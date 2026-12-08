# Walks seeking an exit away from one mouth

Use the original strict Y at 2.4 Å and bent channel at 1.4 Å from the
frozen [graph study](../junction.ipynb). Work on its individual finite
regions. Select each channel mouth in turn as the entry $a$. Inject unit
probability mass uniformly over the hull patches of $a$. For a region $v$,
let $d_a(v)$ be its minimum interior-hop distance to a region incident to
$a$. Adding the crossing through the entry mouth to the distance would
shift every value by one and preserve every allowed transition.

## Driving and boundary rules

Allow a move from $v$ to an interior neighbor $u$ only when
$d_a(u)=d_a(v)+1$. Each eligible connected crossing receives one vote.
Suppress return through the source mouth. Give each hull patch of another
mouth one vote to absorb the walker. If there are no eligible moves or
exits, trap the walker there. As a boundary sensitivity check, repeat with
immediate absorption on first touching any destination mouth, choosing
between simultaneously incident mouths in proportion to their patch counts.
Keep the injection denominator fixed and also report fractions conditional
on successful exit. Neither rule assigns a physical time or probe force.

## Count all routes and both sorts of boundary

Every allowed step increases an integer depth. In increasing depth order,
propagate the mass $f(v)$ that visits each region. In decreasing depth
order compute the eventual probabilities $q_j(v)$ for each destination
and for trapping. Then $f(v)q_j(v)$ is the fraction of all injected walks
passing through $v$ and exiting at $j$. For an interior transition
$v\to u$ the corresponding fraction is $f(v)P_{vu}q_j(u)$. Use exact
rationals. Record the original region at every positive-probability trap.
Check total exit and trapped mass against both forward and backward
calculations. The procedure measures the full ensemble without drawing a
random sample or enumerating every possible trajectory.

For a given entry, assign each visited region the **set of destination
mouths present on its successful routes**. On the Y this identifies regions
shared by both destinations, exclusive to one, and visited regions leading
only to trapping. A region can carry successful and trapped traffic.
For each remote mouth, list (1) every original undirected DFN contact
between the shared set and its exclusive set and (2) the subset traversed
by successful routes to that mouth, with the corresponding flux. Retain
all ties and distinguish terminal absorption at a shared node from an
interior edge into an exclusive region.

For every entry retain the shared-side endpoints of the flowing boundaries.
Compare their intersection and union across the three entries. Evaluate
the known origin and the distal anchors only after classification. On an
ideal Y all three entry choices should identify the same branch vertex
by these endpoints. A two-mouth bend has only one possible destination
per entry. Use parallel edges, a blind branch, tangential same-depth links
and a destination passed en route to another as analytic controls.
Broad, entry-dependent or empty intersections are informative outcomes.
