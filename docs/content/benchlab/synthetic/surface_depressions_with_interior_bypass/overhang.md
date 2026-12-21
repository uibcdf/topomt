# An overhang that closes an open passage

We add a small atom above the northern pass of the [raised wall](raised_wall.md).
As a horizontal cut rises, it first crosses the original pass,
then enters the expanded ball of the new atom. This changes the
connection between the two main depressions more than once.

## The sequence of apertures

Any route between the two depressions within a horizontal cut
crosses its middle line. We calculate the heights at which the
spherical obstacles touch this line or each other on the middle
plane. We then check each band of heights between successive events.

| Event height (Å) | What happens on the middle line | Apertures just above |
| ---: | --- | ---: |
| 2.948523 | The northern passage opens. | 1 |
| 2.968750 | The overhang enters the section and divides the aperture. | 2 |
| 2.969456 | The overhang meets the northern floor sphere. | 1 |
| 2.969498 | It meets the raised floor sphere and closes the last gap. | 0 |
| 3.074506 | The southern passage opens. | 1 |
| 3.087220 | The northern passage reopens above the contact. | 2 |

The two contacts that close the northern passage are about
0.00004218 Å apart in height. Sorting and enclosing the contact
events lets us check the intervening band even when it is much
thinner than the spacing of a regular sampling grid. At each
sample height, an independently checked path through every free
gap reaches both depressions.

## A closed section and a connected volume

At height **3.046875 Å**, the middle line is fully blocked. The
power-cell reference also finds the two depressions disconnected
in a thin slab around that height. In the whole volume below
the same height they are connected through the earlier northern
aperture. The full DFN retains this interior connection. A query
confined to the section and a query on the three-dimensional volume
answer different questions about the same probe.

Python and Rust clipping agree on the classified sections and the
complete route traces on the Qhull mesh. The event search uses a
supplied dividing plane. It can follow this sequence even though
the free sections shrink as well as grow.

{download}`Input settings <overhang_input_v1.json>` ·
{download}`Independent reference <overhang_reference_v1.json.gz>` ·
{download}`Recorded observations <overhang_observations_v1.json.gz>` ·
[Study protocol](overhang_protocol.md).

```{toctree}
:hidden:

overhang_protocol
```
