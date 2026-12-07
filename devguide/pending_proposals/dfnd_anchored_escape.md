---
summary: Distinguish local probe fit from the widest route to the exterior on anchored synthetic controls.
issue: https://git.uibcdf.org/MolI/topomt/issues/178
status: open
opened: 2026-12-06
closed:
severity: medium
verification: inspected
area: [dfnd, benchlab, validation]
guard:
normative:
blocked_by: []
supersedes: []
---

# When a probe can fit but cannot escape

Stages 1–3 of the [development plan](../DFND/feature_and_motif_development_plan.md)
specify the anchor query, radius sweep and chamber-volume tests. Stage 4
extends the escape test to an open depression.

## What

A pocket with a narrow entrance may accommodate a larger sphere than can pass
through its entrance. A shallow groove may give the sphere an upward escape all
along its length. Measure this distinction at named interior positions before
deciding how much of the parent feature it characterizes.

## How

Fix the atomic centers $a_i$, radii $R_i$ and center hull $H$. For a candidate
probe center $x$ inside $H$, define all-atom clearance and two limiting radii

$$
c(x)=\min_i(\lVert x-a_i\rVert-R_i),\qquad
r_{\mathrm{fit}}(x)=c(x),\qquad
r_{\mathrm{escape}}(x)=\sup_{\gamma:x\leadsto\partial H}\ \min_{y\in\gamma} c(y).
$$

The supremum ranges over continuous paths inside $H$ to any point on its boundary.
With strict free space $c>r$, a probe of positive radius strictly between
$r_{\mathrm{escape}}$ and $r_{\mathrm{fit}}$ fits at $x$ and can move only
within a region disconnected from the exterior.
To identify loss of previously open access, also establish a path at a smaller
radius. Record a region already enclosed at the smallest tested radius separately.

On the DFN, a candidate approximation is the widest path from the anchor to
any opening, maximizing the minimum capacity along the route. Using one
capacity per tetrahedron can admit a route between disconnected local regions.
Test the region-to-patch transitions against all atoms and compare the resulting
bounds with the independent reference before giving a graph value a physical
interpretation.

The same question can be asked between two named interior anchors or two
specified boundary patches. A table of pairwise limiting radii with their route
supports could reveal which destinations share a constriction and which have
an alternative passage. Track the target patches explicitly across any change
of probe radius.

Use the independent validator to bracket escape. A complete traversable path at
the lower radius supplies a lower bound. At the upper radius verify that the
anchor is still free and its entire component has no hull opening. A blocked
candidate path leaves other routes possible. Preserve the model, anchor, length
unit, contact convention, bounds and any unresolved interval. Repeat at other
anchors to localize the confined portion. A volume or fraction requires measured
spatial support, a denominator and uncertainty.

For a chamber between two necks, follow its interior anchor and each entrance
across the same descending sweep. The [chamber study](../DFND/component_motifs.md#following-a-chamber-as-the-probe-gets-smaller)
defines the three radius maps and partitions the volume gained from a mouth
into positions newly able to fit the probe and positions already habitable
that have gained a route.

## Why

| Frozen control | Independent evidence and the question it settles |
| --- | --- |
| [Shell with opening](../../docs/content/benchlab/synthetic/shell_with_opening/index.md) | Escape from the origin is bracketed at 2.009745–2.014745 Å. At 3 Å the origin remains free and enclosed. Can the proposed measurement recover the bracket? |
| [Surface groove](../../docs/content/benchlab/synthetic/surface_groove/index.md) | At 1.4 and 2.2 Å a probe can move 16 Å along the trench and exit upward from its midpoint. Both results contain a one-mouth `Pocket`. These are positive access controls at two radii. |
| [Thin tube](../../docs/content/benchlab/synthetic/thin_tube_r35/index.md) | One two-mouth channel at 1.4 Å gives four enclosed regions at 1.7 Å. Follow the midpoint and retain the other surviving regions separately. |
| [Dumbbell](../../docs/content/benchlab/synthetic/dumbbell/index.md) | The two chamber anchors communicate inside a sealed region at 1.4 Å and lie in separate enclosed regions at 2.2 Å. Their mutual bottleneck answers a different question from escape to the hull. |

## What was refuted

The current `local_capacity` ratio of interior radius to widest exterior gate is
a useful screening observation. The limiting step can occur inside a component,
and a second route can bypass a local throat. Conversely, a channel-to-void
transition at a retained anchor establishes loss of all exits for that anchor.
It does not count chambers or prove a distinct neck for each original mouth.

## Scope and exclusions

Use the [path criterion for an open depression](../DFND/component_motifs.md#when-does-an-open-depression-let-every-fitting-probe-escape)
to assess escape over a radius interval. Optical visibility measures exposure
from a specified viewpoint. In the [bent tube](../../docs/content/benchlab/synthetic/curved_tube_120/index.md)
the straight chord is obstructed although the probe can follow the bend at 1.4 Å.
Dynamic trapping and transport rates require additional physical assumptions.

## Acceptance criteria

Reproduce the shell bracket and the stated positive and closed controls from
frozen inputs. Report the queried anchors, free-path or closure evidence and
what remains unresolved at untested radii. Distinguish a localized throat from
the limiting clearance on the best route between specified endpoints. Bring any
proposed `Pocket` or `Groove` refinement to the maintainer with its supporting
region, numerical bounds and a counterexample. [DFN resources and related studies](../DFND/component_motifs.md)

For the first radius sweep, retain the shell's habitable, open and enclosed
volumes over the whole hull. Verify its continuous lower bound and trace
the openings that previously reached a sealed chamber. Exercise robust open,
robust enclosed and model-dependent access on the tetrahedron with bounded
atomic radii. [Enclosed-volume control](../DFND/feature_and_motif_development_plan.md#enclosed-volume-across-probe-radii) · [Atomic-radius control](../DFND/feature_and_motif_development_plan.md#access-under-bounded-atomic-radii)
