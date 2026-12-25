# A local polygonal interface in a wet capture

Two chains each place three carbon atoms on a right triangle with
legs of $1/2$ nm. Their planes are $x=-1/8$ and $x=1/8$ nm.
Chain B is shifted by $1/8$ nm along $y$. Project both convex
footprints onto $x=0$. The overlap satisfies $y\ge 1/8$, $z\ge 0$
and $y+z\le 1/2$ nm. Its legs have length $3/8$ nm and its area
is exactly $9/128$ nm².

The ordinary fixture includes two additional atoms in chain S.
One lies in the plane of chain B and participates in the Delaunay
carriers. The other lies far from the interface. Using a $1/2$ nm
probe, every positive-area carrier of the patch fits wholly inside
at least one expanded atom ball. For each carrier this can be
checked by testing its four vertices. The midpoint between the
far spectator and the centroid of chain B is an independently
free point inside the hull. The capture therefore includes a wet
region outside the dry support of the interface.

| Capture | Probe in nm | Projected area in nm² | Outcome |
| --- | ---: | ---: | --- |
| Triangles and two spectators | $1/2$ | $9/128$ | Five dry carriers, one registered interface |
| Triangles and an intermediate face | $1/2$ | $9/128$ | One area owner and one opposite dry contact |
| Triangles and two spectators | $1/16$ | $9/128$ | Wet carriers, no registered interface |
| Triangles and an intermediate face | $1/16$ | $9/128$ | Wet carriers on both sides of the face |

In the intermediate-face fixture, three spectator atoms place a
shared tetrahedral face exactly on the projection. The area is
counted once while both incident carriers are checked for dryness.
With the smaller probe, $(0,5/32,1/4)$ nm in the ordinary fixture
and $(0,19/64,11/64)$ nm on the intermediate face lie strictly
inside the overlap and outside their respective expanded atom balls.
The projected geometry remains available with status `wet_carrier`.

Registration links the feature to the declared participants A
and B. Spectator atoms can support the dry section without being
members of either participant.

## Reproduce the study

The [public example](../../../user/reading_topography.md#register-a-local-polygonal-interface)
reads the local interface through its typed relation. Download the
{download}`local PDB <input.pdb>` and the
{download}`intermediate-face PDB <seam.pdb>` to inspect the two
synthetic systems. From the repository root, run with SciPy/Qhull
and one strict Python worker.

```bash
python -m devtools.benchlab.local_polygonal_interface /tmp/local_polygonal_interface.json.gz
```

Download the {download}`exact observation receipt <observations_v1.json.gz>`.

The [footprint gap control](footprint_gap.md) quantifies the area
added by the convex envelope between two supplied subfootprints.
The [footprint topology controls](footprint_topology.md) separate
gaps, segment connections, point contacts and bounded holes.

```{toctree}
:hidden:

footprint_gap
footprint_topology
```
