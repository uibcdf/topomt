# Where did the two routes break?

At 1.0 Å a probe can travel from A to C through B or through D.
At 1.4 Å it can take neither route. Yet each of the four neighboring
pairs AB, BC, AD and DC still has a crossing. **Both routes break
inside a tetrahedron.**

[See both graphs in the notebook](inspect_region_transfer.ipynb).
To run it with Python and Matplotlib, download the
{download}`notebook <inspect_region_transfer.ipynb>` and
{download}`observations <region_transfer_results_v1.json.gz>` together.

## Follow each connected part of a tetrahedron

A larger probe can occupy only a subset of the positions available
to the smaller probe on the same atomic geometry. Each connected
region for the larger probe must therefore lie inside one connected
region for the smaller probe in that tetrahedron. Locate a free
witness of the larger region at the smaller radius. Retain just the
containing region in the same tetrahedron, including when the witness
lies on a face.

Now look in the opposite direction. For each original node, list the
finite components containing its surviving descendants. This answers
a question about a particular pair of probe radii.

| Original region at 1.0 Å | Local descendants at 1.4 Å | Which side do they reach? |
| --- | ---: | --- |
| A | 1 | A only |
| B | 2 | One reaches A and one reaches C |
| C | 1 | C only |
| D | 2 | One reaches A and one reaches C |

On each route, entering the intermediate tetrahedron from A leads to a
different local region from the one reached from C. Combining both into
one node would recreate a route the probe cannot follow. The original
regions of B and D each span the transition. There is no single
crossing between uniquely assigned sides in the smaller-probe graph.

At **1.38 Å** the split has already happened. Each of the six local
regions has just one surviving side at 1.4 Å. The direct correspondence
from 1.4 to 1.0 Å agrees with the one obtained via 1.38 Å for every
region. The four source atoms still identify the correct tetrahedron.
Within B or D we also need the connected region.

## A different reason to withhold a side

In the [late tube](../two_chamber_tube/adaptive_throat.md), increasing
the radius from 2.15 to 2.20 Å leaves carrier 15 with zero habitable
regions. Seventeen carriers retain one side each. The original crossing
10–12 joins surviving sides. The crossings 11–15 and 15–12 touch the
lost region. A transition with descendants on both sides and a region
with no descendants have different histories.

## How we checked

We used the [registered protocol](region_transfer_protocol.md), the
strict Python query and the same mesh within each model. The independent
all-atom reference verified the local regions of the four tetrahedra
and the entire six-carbon hull at three probes. It also checked each
of the 18 full-dimensional tetrahedra of the late tube and its hull at
both probes. Two flat mesh rows have no wet regions and are recorded
separately. All 18 parent assignments in the six-carbon case and all
17 in the tube agree with the independent local owners. Exchanging the
two parents within B fails that check even though every count is unchanged.

This experiment follows regions after choosing two probes. The six-carbon
system has only one hull opening at 1.0 Å, so it cannot start the
[two-mouth search](../two_chamber_tube/closure_refinement.md).
A transition here describes a correspondence between two graphs.
The public feature catalogue remains unchanged.

To regenerate the observations from a source checkout, run the following
command.

```sh
python -m devtools.benchlab.region_transfer results.json.gz
```

```{toctree}
:hidden:

region_transfer_protocol
inspect_region_transfer
```
