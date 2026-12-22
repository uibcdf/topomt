# Can two cuts describe different chambers?

Hold three window planes fixed and slide the fourth along the first leg of
the bent arm. The probe radius is **0.9375 Å**. The existing elbow and a
reserved stepped outlet both require a turn between the center and the
terminal aperture. An exact all-atom check accepts the supplied routes
and rejects the direct chords.

The [local wall control](nonaxial_wall_control_protocol.md) enlarges one atom
above the east window of the stepped outlet. In all three geometries the
three east cuts isolate a connected central piece
with four portal connections and zero original mouths. Each portal leads
to a different arm with one original mouth. Python and Rust agree on the
wet and dry graphs, mouth assignments, clipped extents and numerical bounds.
The independent verifier reconstructs the sector connectivity and integrates
the volume inside each candidate box.

| East plane (Å from the center) | Near elbow (Å³) | Stepped outlet (Å³) | Stepped outlet with larger wall atom (Å³) |
| ---: | ---: | ---: | ---: |
| 1.875 | 16.24143 | 16.24143 | 15.85622 |
| 2.500 | 16.55509 | 16.55509 | 16.09753 |
| 3.125 | 16.86876 | 16.86876 | 16.33885 |

The smallest piece lies inside the other two. It gives the chamber support
common to the tested cuts. The largest piece gives their union. The difference
is **0.62733 Å³** in each of the first two cases and **0.48264 Å³** with the
larger wall atom. These are **3.79%** and **3.00%** of the volume at the
corresponding middle cut. The alternatives have the same topology and assign
the same mouths. The protocol records ambiguity in every case. The
construction's middle window remains available as a reference for evaluating
a future localization rule.

These bounds apply to the three tested cuts and the three fixed windows.
The result keeps the individual partitions, their physical incidence and
their volume intervals. [Inspect supplied joint cuts in Topography](../../../user/reading_topography.md#what-space-do-several-sections-delimit-together).

## Reproduce the comparison

Run the [registered protocol](nonaxial_admission_protocol.md) with the two strict
backends available. Each replay uses one worker. The frozen results include the
input identity and independent volume and topology certificate references.

```bash
python -m devtools.benchlab.nonaxial_chamber_admission near_elbow near_elbow.json.gz
python -m devtools.benchlab.nonaxial_chamber_admission stepped_outlet stepped_outlet.json.gz
python -m devtools.benchlab.nonaxial_chamber_admission stepped_wall stepped_wall.json.gz
```

{download}`Near elbow <nonaxial_near_elbow_v1.json.gz>` ·
{download}`Stepped outlet <nonaxial_stepped_outlet_v1.json.gz>` ·
{download}`Local wall control <nonaxial_stepped_wall_v1.json.gz>`

```{toctree}
:hidden:

nonaxial_admission_protocol
nonaxial_wall_control_protocol
```
