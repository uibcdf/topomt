# Signed moments of allowed probe centers

**Protocol · 2026-12-14 · [spatial step 2](spatial_characterization_itinerary.md#2-measure-local-moments) · [#179](https://git.uibcdf.org/MolI/topomt/issues/179)**

Measure disjoint volume, first moments and symmetric second moments
about the Cartesian origin. Keep the order `V, x, y, z, xx, xy, xz,
yy, yz, zz`. Units are nm³, nm⁴ and nm⁵ respectively. Use the same
reference length $L=1$ nm for every support and subdivision. Bound
absolute **interval width**, including zero and signed entries.

| Calculation | Volume | First | Second |
| --- | ---: | ---: | ---: |
| Analytic face reduction, each piece and each reported sum | $10^{-12} L^3$ | $10^{-12} L^4$ | $10^{-12} L^5$ |
| Independent cell check, each tested box or half | $10^{-2} L^3$ | $10^{-2} L^4$ | $10^{-2} L^5$ |

The second row checks for disagreement using a different method.
The tighter enclosures must come from the first calculation itself.
Use exact rational predicates for the received inputs. Keep interval
bounds through all sums and changes of origin. Require a common
intersection for matched estimates of each entry. Do not normalize
moments in this step. Stop on a conflict with independently checked
geometry before changing DFND.

## Controls before DFND

Use the box with half-lengths $(1,3/4,1/2)$ nm. Check the free box
alone and after removing an expanded sphere of radius $1/4$ nm
centered at $(3/8,-1/4,1/8)$ nm. Use the analytic box and sphere
formulas in the itinerary. Expect first moments of signs $-,+,-$
and cross terms $xy,xz,yz$ of signs $+,-,+$. Split at $x=3/8$ nm,
recombine the unequal halves and repeat with a shifted origin.
The cut goes through the sphere center. On that face the radial
volume flux vanishes but the first-moment flux need not vanish.
Check each half against the removed hemisphere separately.

Also check a fully covered box, a free slice of thickness $2^{-40}$
nm and a deliberately insufficient subdivision. Require a strict
positive volume lower bound for the slice and exact zero for the
covered box. Unresolved cells retain signed bounds widened to include
zero. They cannot establish membership in a wet component. Start
with a coarse subdivision. Limit each independent run to depth 10
and two million visited cells, and record an unmet budget explicitly.

## Synthetic transfer

1. Use the [six-carbon gates](../../docs/content/benchlab/synthetic/separated_gates/index.md)
   at 1.0 and 1.4 Å. Clip at $x=0$. The central carrier B should
   contribute on both sides at the first probe. At the second probe
   its two wet nodes should belong to opposite sides.
2. Repeat the [paired throat experiment](../../docs/content/benchlab/synthetic/two_chamber_tube/throat_volumes.md)
   on both meshes of both selected tubes at the three frozen probes
   with $x=-1/4$ nm. Reuse graph keys and compare the volume of every
   node and clipped piece against the retained bounds. Require the
   ten sums for each physical support to agree across meshes.
3. For both cases check the whole against the sum of all local
   contributions and each wet region against the sum of its two
   parts. Apply the independent box check to each physical half,
   once per steric model and probe. Buried balls require no second
   subdivision after rechecking strict containment. Check local
   membership using the strict DFN and original witnesses. A
   disconnected clip returns an integral over its union only.
   Distinguish geometric exclusion from an interval containing zero.

Keep the original searches, comparison records and public results
unchanged. Freeze the input and result keys, source identities,
precision, units, signed bounds, numerical checks, costs and replay
instructions. Report the scope of common primitives explicitly.
The spatial experiments remain development tools until stage 6.
