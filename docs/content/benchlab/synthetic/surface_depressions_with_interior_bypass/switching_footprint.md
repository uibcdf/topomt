# When the cut reaches a different hull face

The inferred wall has plane `x + y + z/2 = -3/32`, with
coordinates in nm. At **3.125 Å** one end of its horizontal
cut reaches the edge shared by the positive y-face and the
negative x-face. The cut follows the x-face above that height.
The other end stays on the negative y-face.

| Height (Å) | Do the basin witnesses connect in the section? |
| ---: | --- |
| 2.50000 | Separate |
| 2.96875 | Connected |
| 3.12500 | Connected |
| 3.28125 | Connected |
| 5.00000 | Connected |

The independent power-cell validator agrees with DFND in all
five thin slabs. The switch changes which hull surface bounds the
section. The witness path survives the switch. The weighted sweep
records the corner as a separate event and follows the new moving
edge above it. The original fixed-face experiment remains a
separate regression.

{download}`Independent checks and native observations <switching_footprint_observations_v1.json.gz>` ·
[Registered protocol](switching_footprint_protocol.md).

```{toctree}
:hidden:

switching_footprint_protocol
```
