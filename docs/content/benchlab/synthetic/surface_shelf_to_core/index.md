# From an exposed shelf to a pocket core

Can a probe reach the floor depression while staying close to the wall?
Start inside the convex hull at one of three marked landing squares.
The north and south routes meet a supplied internal entrance section.
After crossing it, the probe can move away from the wall. The original
hull opening can be reached from either side.

We compare three variants of the [same floor-and-roof
construction](../surface_depressions_with_interior_bypass/index.md).

| Control | Unrestricted access to the declared core | Near-wall approach before entry |
| --- | --- | --- |
| Attached shelf and depression | Connected | Two verified routes, one on each side of the shelf |
| Detached shelf and depression | Connected | Separated at a 0.5 Å wall-layer thickness |
| Flat floor with the depression filled | The former core support is inside an expanded ball | No core on the declared support |

These outcomes hold for probes of 0.9375 and 0.78125 Å. In the detached
case every route to the core must cross the middle plane. Its minimum
clearance from the expanded balls is at least 0.625 and 0.78125 Å,
respectively. The plane therefore separates the two sides within the
0.5 Å near-wall layer, even though a verified path crosses above the
floor. At thickness 0.9375 Å the plane test leaves both profiles
unresolved.

The independent power-cell verifier and strict DFND assign all valid
starts and endpoints to one finite wet component in each control. Every
reported layered path uses exact all-atom clearance and a floor-ball
cover of each full segment. The evidence retains the original DFN patches
crossed by those paths, including crossings between different carriers.

Do the two approaches give the pocket two mouths? The
[section and escape test](entrance.md) finds one interior portal
and one exterior opening. The two sides can lose contact inside the
hull while retaining their exits to the ocean.

## Which landings feed the core?

Each walker starts at the center of its landing square and chooses among
the declared, verified paths with equal weight. The entrance crossing
changes the walk's state. The table gives probabilities for the attached
control at either probe radius.

| Landing | Cross the entrance | Reach the core | Detach before entry | Exit to the ocean | Recross after entry |
| --- | ---: | ---: | ---: | ---: | ---: |
| Middle | 28.57% | 9.52% | 57.14% | 23.81% | 9.52% |
| North | 42.86% | 14.29% | 19.05% | 52.38% | 14.29% |
| South | 42.86% | 14.29% | 52.38% | 19.05% | 14.29% |

The entrance column is an intermediate event. The other four columns
are mutually exclusive outcomes. Arrival from the middle takes 3.57
path transitions on average, conditional on reaching the core.
From either side the conditional mean is 2.57 transitions. Entry and
arrival probabilities are zero on the detached and filled controls
under the same pre-entry rule. Each map describes a walk conditional on
these selected landings and paths inside the hull.

## A separate diffusion check

In the analytic flat strip, a probe starting adjacent to the wall has
26.0984% and 5.5090% chances of reaching the entrance before detaching
at distances of one and two layer thicknesses. Finite differences at
48 cells per layer thickness give 26.0988% and 5.5100%. The maximum
absolute probability error decreases from $1.65\times10^{-4}$ at
12 cells per thickness to $1.04\times10^{-5}$ at 48. All landings
have a continuous wall path in the strip, while their chances of
arriving depend on the starting distance.

## Reproduce the comparison

The [protocol](protocol.md) fixes the geometry, stopping rules and landing
law. The download contains all six spatial profiles, the path witnesses,
the referenced strict regions and the propagation diagnostics.

```bash
python -m devtools.benchlab.surface_shelf_to_core python.json.gz --backend python
python -m devtools.benchlab.surface_shelf_to_core rust.json.gz --backend rust
```

{download}`Checked shelf-to-core results <shelf_to_core_v1.json.gz>`

```{toctree}
:hidden:

protocol
entrance
```
