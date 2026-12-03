# Twin hexagonal pores

Can the two passages in the [16-carbon array](../parallel_passages/index.md)
be enclosed as separate pores? The two axes run along $y$ at $(x,z)=(-8,0)$
and $(8,0)$ Å. Rotating the shared side at $x=0$ in 60° steps around
each axis gives two hexagonal walls of apothem 8 Å. The tubes open at $y=-6$
and $+6$ Å. Each pore contains six original carbons. A spherical probe of
radius 1.4 Å can pass those carbons on either side and leave through the
opposite end.

```{figure} artifacts/cross_section.png
:alt: Two accessible hexagonal interiors separated by a continuous gray wall. Each interior surrounds dark central obstacles and contains a marked longitudinal path.

Cross-section halfway along the pores. Gray disks show where the center of the
1.4 Å probe would collide with a carbon. Each dot marks a straight path directed
out of the page. The paths extend between the two end planes.
```

The [system notebook](system.ipynb) shows the common PDB in MolSysViewer and
checks connectivity against all 128 carbons. The first 16 keep their original
coordinates and serial numbers. Another 80 complete the six sides around each
axis. The final 32 fill the exterior grooves above and below the shared wall,
so that the convex hull used by the validator contains just the two pore
interiors as free regions. The greatest distance from a point on a lateral
wall to its nearest wall carbon is at most 3.056 Å. A probe center requires
3.10 Å clearance from every carbon center.

| Question at 1.4 Å | Result |
| --- | --- |
| Can the probe traverse each pore? | Yes. The independent checker finds two connected free regions with two distinct end patches each. |
| Can it move from one pore to the other? | Within the convex hull the two regions are disconnected. Beyond the end planes all four mouths reach the same exterior solvent. |
| Does DFND join the two pores? | The two lumen midpoints belong to different public `Channel` features. DFND also reports 12 `OpenConcavity` candidates. The complete physical reference counts two free regions in total. |

The [DFND notebook](dfnd.ipynb) identifies the surviving tetrahedra by their
original atom numbers. A (1, 2, 3, 4) and C (1, 2, 5, 6) survive in separate
channels. New atoms on the shared wall lie inside the old circumspheres of B
and D. Those tetrahedra disappear, removing the graph walk that joined A and C
in the 16-carbon array.

The conflict can also be seen at $(0,0,4)$ Å on the intended shared wall.
This point is 12 Å from B's old circumcenter $(0,0,16)$. If its sphere of
radius $\sqrt{260}$ Å stayed empty, every carbon would be at least
$\sqrt{260}-12 \simeq 4.12$ Å from the point. The 1.4 Å probe would fit
there. Reflection gives the same result for D at $(0,0,-4)$ Å. Covering both
points with the wall therefore requires changing these tetrahedra.

The strict shared-face query returns two public Channels at 1.4 Å, each with
two connected hull openings. The independent validator recovered the same
assignments for all 274 local region witnesses and all 16 hull-face witnesses.
The frozen notebooks below document the local-capacity query.
[Inspect the strict comparison](../isolated_tetrahedron_connectivity.md#native-shared-face-results)


```{toctree}
:hidden:

system
dfnd
```

Both notebooks read the same {download}`128-carbon PDB <../../../../../topomt/data/systems/synthetic/twin_hexagonal_pores.pdb>`.

```python
import topomt as tpm

pdb = tpm.systems['twin_hexagonal_pores']['twin_hexagonal_pores.pdb']
```
