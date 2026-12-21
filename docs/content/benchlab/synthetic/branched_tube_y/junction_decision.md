# Which junctions can we identify from DFND?

We applied one decision procedure to ten existing controls. The procedure
uses the original mouths, verified probe paths and the pieces left
after cutting the passage. Construction landmarks and known arm
identities are used to score the decisions.

## Junctions with three exterior mouths

The procedure first tries the wall-centered approach. If that approach
cannot produce a point inside a verified three-arm partition, it tries
routes that can turn. Each accepted cut leaves a connected central
piece in direct contact with three separate arms. Each arm keeps one
original mouth.

| System | Probe radius (Å) | Selected approach | Distance to reference (Å) | Valid extents | Common volume (Å³) | Volume assigned by only some cuts (Å³) |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| Y | 2.35 | Wall-centered | 0.144 | 4 | 16.567 | 25.694 |
| Y | 2.40 | Wall-centered | 0.157 | 4 | 15.359 | 22.404 |
| West dogleg | 0.9375 | Turning routes | 0.722 | 4 | 4.670 | 4.723 |
| North dogleg | 0.9375 | Turning routes | 0.722 | 4 | 4.638 | 6.163 |
| West dogleg | 1.09375 | Turning routes | 0.722 | 2 | 2.816 | 1.727 |

Every retained extent contains the independent reference point. The
intersection of the extents remains connected in all five captures.
The volume assigned by only some cuts is substantial, especially in
the Y. The result supports a junction with a connected common core and
several measured boundaries at the tested scales.

The [public query](../../../user/reading_topography.md#do-these-cuts-delimit-a-junction)
was given the selected center and competing cuts for each of these
five captures. It recovered the same extents and original mouths.
The returned volume intervals agreed with the independently checked
bounds for the common, possible and disputed extents.

{download}`Five public query receipts <public_junction_evaluation_v1.json.gz>`

The [automatic query](../../../user/reading_topography.md#find-junctions-and-side-arms)
obtains the centers and candidate cuts from each captured channel.
We verified all five cases above and the seven controls for linked
forks, a four-way crossing, side attachments and inconclusive
geometries. The Python and Rust strict clipping replays delivered
identical receipts.

{download}`Twelve automatic motif results <public_channel_motifs_v1.json.gz>`

## Crossings, interior arms and a matched bend

| Control | Supported finding | Scope of the boundary result |
| --- | --- | --- |
| Four-way crossing | One degree-four junction and four correctly assigned exterior arms | Located on the DFN. The physical reference clips parts of regions. |
| Two linked junctions | Two degree-three junctions, their connector and both pairs of exterior arms | The first valid graph band preserves the pair. Broader bands can combine it into one junction. |
| Blind side arm | A 20-region side group attaches to one through-route region. It contains the independent distal point. | The distribution of probe-center volume around the attachment remains unresolved. |
| Returning side arm | The two exterior mouths still communicate after the supplied section blocks the direct route. | The bypass is verified. Automatic positions and extents of its two roots remain unresolved. |
| Matched two-mouth bend | The three-exterior-mouth detector abstains, as expected. | No exterior fork extent is assigned. |

The graph first resolves the linked pair at a detour-band width of
two hops and still resolves it at three. At four hops it gives a single
four-arm graph candidate. The independently checked connector
distinguishes this loss of graph resolution from a true four-way crossing.

[Registered comparison](junction_decision_protocol.md) ·
{download}`Ten-case decisions, sections and numerical bounds <junction_decision_v1.json.gz>`
