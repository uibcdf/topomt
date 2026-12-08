# Extending a route on the saved tunnel graph

Use the original 2.4 Å Y and 1.4 Å bent tube from
`junction_v1/observations.json` (SHA-256
`b2f5265f18f8fd9964820b4b8535b9f6a6d7e12ace0f5da73d4b4570d838f23b`).
Use the existing matched-volume Y record (SHA-256
`7801014a1bc1f1c7222e897942eb48e5788f5d8b49641635b2d493e5998950b0`)
only when summing physical weights over the original regions.

## What each starting region tells us

For each connected physical opening measure the fewest interior crossings
to an incident region and the probability that an equal-crossing walker
first exits through it. Each connected interior patch or coplanar overlap
gets one vote. Absorption occurs on crossing a hull patch. Keep all the
mouths on the chosen channel and resolve their public identities.
Compare against the saved fine walks and distances on both tunnels and
analytic chains, including parallel passages. The analysis is on demand.
It applies to a through-channel irrespective of junction localization.

## Perturb one exit while preserving the original graph

At each absorbing patch of the eastern Y mouth (entry mouth on the bend)
insert an independent linear chain of 0, 3 or 6 additional unit steps,
followed by absorption through the same named opening. Parallel chains have
distinct intermediate nodes. Retain every original finite edge. Check the
original-node first exits against the model with these chains eliminated,
using a boundary conductance of $1/(1+k)$ on the chosen patches. Keep all
other weights unchanged. The new states represent a graph intervention
with no assigned physical volume. Compare the original landmarks by ID
after inference. Test a symmetric ideal Y with arms of four steps and
lengthen one to ten. The known junction and geometric input are withheld
from the graph measurements.

## Find where the three routes meet

For each mouth pair $a,b$, calculate their minimum interior separation
$D_{ab}$ and each region's excess $e_{ab}(v)=d_a(v)+d_b(v)-D_{ab}$ in
hops. A zero means that the region belongs to a shortest path between
those mouths. On a tree with point terminals, the excess is twice the
distance to their unique connecting path. On a three-arm tree all three
pairwise paths contain the junction. Take the **largest** pairwise excess
$h(v)$ to measure the worst detour among the three pairs.

At every distinct value of $h$, partition the original regions satisfying
$h(v)\le t$ by finite graph adjacency. For each connected set disjoint
from all original mouth supports, remove that set alone. Accept it as a
graph separator only if all three complete mouths remain in three distinct
residual components. Keep the first threshold with a qualifying set and
all ties, their membership, induced diameter in hops, and all residual
components. Record the minimum-detour regions even if this test fails.
Evaluate the known origin and the three independent distal anchors only
afterwards. For the bend, return both mouth fields and a two-terminal
detour field. A third terminal is required for this separator test.

Extending the chosen terminal raises its distance from every original
region and each pair separation involving it by exactly $k$. Thus every
original pairwise excess should be unchanged. Test this algebraic control
separately from the ability of the measured band to localize a junction.
Report its size relative to the original channel. A broad or unresolved
set remains an experimental result. Compare energy across the original
Y's graph layers by summing its disjoint accessible volumes at each $h$
and taking $\ln(V_{\min h}/V_h)$ in units of $k_BT$. No Cartesian position,
axis or spatial section enters this selection.
