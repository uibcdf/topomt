# A right-angle trench with unequal arms

This test under [#178](https://git.uibcdf.org/MolI/topomt/issues/178)
and [#179](https://git.uibcdf.org/MolI/topomt/issues/179) follows the
[slotted trench comparison](trench_course_and_window_protocol.md).
Use a fresh shape and keep the three direction windows fixed.

## Input and independent predictions

Use a regular cubic lattice with unit $h=0.25$ nm in
$[-9,3]\times[-2,10]\times[0,4]$. Retain the floor at $z=0$.
For $z>0$, remove the sites with $-9<x<3$ and $|y|<2$ or with
$|x|<3$ and $-2<y<10$. Assign atom IDs in lexicographic coordinate
order. Atom radius and probe radius are both $h/2$. Exclude exact
contact with the expanded spheres.

The inset section lies at $z=15/4$. The declared course goes from
$(-6,0)$ to $(0,0)$ and then to $(0,6)$ on that section. The two
vertical exits at its ends lead to the top face. These four segments
are clear. The direct chord between the inset endpoints goes
through $(-3,3,15/4)$, within $h/4$ of an occupied roof site.
This certifies a detour with a turn, and checks both a positive
result and a blocked path on the same public parent.

Use two strips as independent references. The first is
$-15/2\le x\le-7/2$ at $y=0$. The second is $7/2\le y\le17/2$
at $x=0$. On either strip the closest floor site is at most $h/2$
away along the strip. The vertical depth from the top lies in
$[3,4-\sqrt{3}/2]h$. At half depth the nearest height on each wall
is within $h/2$. The two wall separations are $4h$ on the
horizontal strip and $6h$ on the vertical strip. The total clear
width along each normal is bounded by $[s-2,s-\sqrt{2}]h$ for
separation $sh$. The end walls and the solid around the elbow
cannot intervene on these strips. Both strips exceed their
respective width upper bounds. The horizontal strip therefore
supports a local cleft and the wider vertical strip a local groove.

## Comparison

1. Verify the analytic intervals against direct ray evaluation on
   the supplied strips. Check all four detour segments and the
   blocked chord with the independent expanded-sphere predicate.
2. Recover the parent and mouth through strict DFND at 1.25 Å.
   Capture with SciPy/Qhull, shared faces, positive-area dry
   adjacency and one worker. Verify public route ownership and
   clearance before and after a saved readback. Claim independent
   agreement on the prescribed paths and strips.
3. Infer the centre course from the inset section as before.
   Give the selector neither the elbow nor the strip positions.
   Measure the original span directions and the secants extending
   1, 2 and 4 probe radii on each side. Ask if each scale recovers
   the two local shapes on the proper arms. Retain partial and
   unresolved spans near the elbow and ends. The supporting extent
   of a run comes from the observed course, with no extension to
   unsampled space. Keep the folded mouth as a separate control.
4. Show the two strips and the inferred route in the same frame.
   Retain the physical opening and registered parent alongside
   the shape evidence. A local shape comparison leaves any
   change to the catalogue for review.
