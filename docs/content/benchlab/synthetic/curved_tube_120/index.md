# Bent tube

Can the probe follow a curved passage when the direct segment between its ends is blocked? The original input samples a nominal 120° bend with 144 argon atoms of radius 1.88 Å.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/curved_tube_120.pdb>`.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1.4 | 2 | 3 | 1 `Pocket`, 1 `Channel`, 3 `Mouth` |
| 3.0 | 7 | 2 | 5 `Void`, 2 `Pocket`, 2 `Mouth` |

At 1.4 Å, ten independently checked segments follow the bend from one hull opening to another. The direct chord intersects an expanded atom. The complete partition places both ends in one channel and assigns the third opening to a separate pocket.

At 3.0 Å, the sampled bend and its original endpoints are obstructed. The two surviving openings belong to different pockets, and the reference finds five enclosed regions.

The [system notebook](system.ipynb) shows the reference geometry. The [DFND notebook](dfnd.ipynb) checks native and public receiving for both backends.
{download}`Reference summary <reference_v1.json>`.

The [route study](../two_chamber_tube/axial_path.md#recover-a-turn-from-the-two-mouths)
finds a path using both mouth distances without supplying this curve.
[Compare the two radius profiles](../two_chamber_tube/inspect_axial_path.ipynb)
after matching their endpoints.
The [next experiment](../two_chamber_tube/centering.md) centers the
probe in transverse sections and establishes a limiting radius for
those fixed endpoints.
With both ends free, the [widest route](../two_chamber_tube/opening_points.md)
reaches the interior limit of 2.93295323 Å (rounded). See the
[three simultaneous contacts](../two_chamber_tube/inspect_openings.ipynb).
The [throat refinement](throat_refinement.md) finds the same sampled
area minimum for two tangent scales and locates the minimum
all-atom clearance farther along the route.
The [physical section check](section_partition.md) tests whether
blocking either narrowing interrupts the route between the mouths.

The bend also tests whether a turn is mistaken for a three-terminal
junction. At 1.4 Å the per-opening distance study keeps two terminal arms
in its channel at all four tested cube half-widths. The held-out path
crosses each cube boundary twice. The remaining opening belongs to the
separate pocket. A blind side arm would require a different control
because it has no terminal opening. [Compare the Y junction and inspect the paths](../branched_tube_y/junction.ipynb).

In the equal-patch walk from the bend's reference midpoint the two exit
probabilities are 49.69% and 50.31%. A balanced choice of destinations
also occurs inside a simple through-passage. Walkers in the separate pocket
leave through its single opening. [First-exit comparison with the Y](../branched_tube_y/first_exit.ipynb)

From the same midpoint the two mouths are 29 and 27 interior crossings
away. Adding six graph steps at the entry mouth raises its distance to
35 and lowers its first-exit probability to 45.45%. Both measurements
are available for all 120 channel regions through
`topography.get_channel_mouth_profile(channel.feature_id)`.
[Graph intervention and complete results](../branched_tube_y/graph_arms.ipynb)

```{toctree}
:hidden:

system
dfnd
throat_refinement
section_partition
```
