# Which pocket can reach the occupied volume?

**26 December 2026, [#39](https://git.uibcdf.org/MolI/topomt/issues/39).**
Extend the [fixed-window experiment](fixed_space_pose_study.md) at
`e2966776`. Keep the public G3 definition and the registered DFND
components intact. This developer study asks for the share of a given
pose reached by probe bodies from each selection of parents.

## Controls before integrating the pose

Use the original six-atom `separated_gates` input, its received radii
and coordinates, one fixed frame, shared faces, positive-area dry
adjacency, SciPy/Qhull and a single worker. The initial inspection
of DFND's source bounds found witnesses near the upper hull edge.
Freeze the following tests before measuring the intersection volumes.

* Recover the [four-ball partition](fixed_space_pose_study.md#does-a-partition-in-space-identify-the-pocket)
  at 1.4 and 1.6 Å from the selected features. Supply neither the
  witnesses nor the expected assignment to the estimator. Reverse the
  input order and select just one pocket. An exclusive assignment
  always refers to this selection. Check nm and pm unit policies.
* Put a ball of radius $t=1/128$ nm at $q=(1/64,0,11/64)$ nm.
  Check independently that the positive-x pocket covers all of it
  and the negative-x pocket covers a lens at 1.4 Å. At 1.6 Å expect
  a lens on the positive side and no reach from the negative side.
  Compare every share to the analytic volume, including the portion
  outside both sweeps. Require enclosure and width below $10^{-8}$
  of the pose for this control. Verify a missed precision request.
* Repeat a ball, overlap two balls, and clip at a spatial plane.
  Exclude steric clash and the portion outside the reporting window
  from the volume to assign. Include an empty window. Verify that a
  multiply reached volume counts once even for three parents. Refuse
  a mismatched reference, duplicate owners and invalid budgets.
* Check a [wall placement](fixed_space_pose_study.md#tube-results)
  that extends into dry cells. A valid source probe contains the
  complete pose on both meshes. Any contrary bound needs review.
  Incomplete classification must remain visible.

## Independent lens construction

Write $b,c,r$ for the gate dimensions and atom radius as in the
[gate proof](fixed_space_pose_study.md#does-a-partition-in-space-identify-the-pocket).
Reflect the queried side to positive x. Set
$g=\sqrt{(r+p)^2-b^2-c^2}$ at probe radius $p$. The point
$w=(g,0,c)$ is on the hull edge. The central pair is tangent there.
Check that the four end atoms have strict slack and points just
farther along the edge belong to the expected parent.

For any admissible center $v=(x,y,z)$ on that side, $x>g$ and
$$x^2-g^2 \ge c^2-z^2+2b|y|-y^2.$$
For any target $u$ in the ball choose $k$ with
$0<k\le1$ and $u_x\le(1-k)g$. Then
$(x-g)(x+g-2u_x)\ge k(x^2-g^2)$. Consequently

$$
|v-u|^2-|w-u|^2 \ge
2(kb-|u_y|)|y|+(1-k)y^2+
2(u_z-(1-k)c)(c-z)+(1-k)(c-z)^2.
$$

Check nonnegativity on the **entire** ball. The infimum distance
is therefore the distance to $w$. The limiting placement need not
itself have positive clearance. Up to a zero-volume boundary, the
answer is the intersection with a ball centered at $w$ of radius
$p$. Use the two spherical caps on opposite sides of their radical
plane and bracket the square roots on the actual received inputs.
This construction is independent of DFND's source enclosures.
