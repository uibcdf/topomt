# Analyze one wet DFN component

For the nearest opening alone, use
[`topo.get_feature_depth_profile(feature_id)`](../user/reading_topography.md#how-deep-is-a-pocket-and-what-if-there-is-no-exit).
It takes the registered parent ID. It uses the same interior crossings
and boundary seeds as the depth tree below. It keeps each physical
opening, including any without a registered mouth, and all deepest
regions. This shorter query avoids constructing the tree.

How deep is the interior of a channel? From which mouth is a probe likely
to emerge? Select a component once and ask both questions on the same
original regions. Each result carries the component key, DFND result key
and probe radius in nm. Registered features provide an entry point when
starting from a molecular system.

```python
import topomt as tpm
from topomt.dfnd import analyze_component

system = str(tpm.demo['synthetic']['thin_tube_r35.pdb'])
probe = tpm.pyunitwizard.quantity(1.4, 'angstroms')
topo = tpm.get_topography(system, method='dfnd', probe_radius=probe,
                          connectivity_policy='shared_faces')
channels = topo.get_features(by='type', value='channel')
channel = next(iter(channels))  # choose the channel of interest
a = analyze_component(topo, channel.feature_id)
tree = a.bottom_up()
fields = a.first_passage()
mouth = a.mouth_ids[0]
```

With the captured DFND result you can also use
`topo.dfnd.analyze_component('WET-1')`, a registered wet component, or
its integer strict component ID. The opening and region IDs belong to
this particular result. The existing `topo.get_channel_mouth_profile()`
identifies the same openings by their public Mouth feature IDs.

| Operation | Observable and assumptions |
| --- | --- |
| `a.bottom_up()` | Original regions, depth plateaus, contacts and cumulative groups at every cut. Mouth-incident regions have depth zero. Ocean depth is undefined for a void. |
| `a.first_passage()` | Sparse numerical solution of the discrete first-exit problem. For each opening and starting region, return the fewest internal hops and the probability of absorption there. Every free crossing is equally likely. |
| `a.random_walk(entry_mouth=mouth, seed=7)` | Enter through a uniformly chosen hull patch of that mouth, then sample free crossings, including seams and parallel passages. All mouths absorb. Alternatively specify `start_region`. |
| `a.fugitive_walk(mouth, direction='uphill', seed=7)` | Move to equal or increasing distance from this mouth and seek other exits. With `prune_traps=True`, keep regions from which such an exit is reachable and sample among surviving entry patches. |
| `a.fugitive_walk(target, direction='downhill', entry_mouth=mouth, seed=7)` | Move to equal or decreasing distance from the target. Only that mouth absorbs. |
| `a.occupation_profile(walk)` | Visit fractions and dimensionless surprisal of the sampled paths. Visits include repetitions and the initial region. Preparation, termination, trapping and censoring determine this measure. |
| `a.equilibrium_profile(weights)` | Relative configurational free energies from explicit equilibrium weights for every region. For a uniform hard probe, relative disjoint accessible volumes supply such weights. |
| `a.maximum_caliber(walk, target=fractions)` | Reweight a fully absorbed two-exit sample to specified exit fractions. Output includes prior, target, path multipliers, relative entropy and mean hop counts. |

## Follow a reproducible ensemble

```python
walk = a.random_walk(entry_mouth=mouth, n_walkers=1000, seed=7,
                     max_steps=10000, keep_paths=True)
assert sum(walk['exit_counts'].values()) + walk['trapped'] + walk['censored'] == 1000
visits = a.occupation_profile(walk)
```

An ordinary walk may return to its entry mouth. Entry into a region from
which no permitted route can reach a designated exit counts as a directed
trap. A walker still inside after the draw budget counts as censored.
The occupation profile also gives `ever_visited_probability`, the fraction
of walkers that visited a region at least once. Each walker counts once
per region for this observable. The pooled visit fractions count all returns.
The exit-time histogram counts interior hops. Immediate absorption has
zero interior hops. Step counts can be compared across graph experiments
using the same rule. Conversion to seconds requires a calibrated clock.

For a two-mouth component with entrances `m, n = a.mouth_ids`, the call
`a.maximum_caliber(walk, target={m: 0.25, n: 0.75})` asks what follows
**if** those exit fractions are imposed. All prior paths ending at mouth
$i$ receive multiplier $q_i/p_i$. Their relative probabilities within
that exit class are preserved. A positive target requires observed prior
support. Treat the result as an empirical prediction only with independent
constraints and a held-out observation. [Pressé and colleagues](https://doi.org/10.1103/RevModPhys.85.1115)

For equilibrium weights the separate quantity is
$(F_i-F_{ref})/(k_B T)=\log w_{ref}-\log w_i$. The caller supplies the
weights and their physical interpretation. A region of zero weight has
no finite difference. For injected walks, `surprisal` is $-\log p_i$ of
the observed visits. An unvisited region has undefined empirical surprisal.

The [wide blind-arm experiment](../benchlab/synthetic/channel_with_wide_blind_side_arm/index.md)
shows why several readings matter. A group grows from the tip as the
depth cut rises, yet all its regions belong to a simple mouth-to-mouth
route. The independent section test identifies the single physical entrance.
Use the [feature extent reference](../user/feature_extent.md) to measure
the coverage and purity of candidate groups on a known spatial support.
