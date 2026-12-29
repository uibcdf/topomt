# Where are the remaining voids?

The [four-witness test](shape_separators_protocol.md) predicted a
lower bound. The first strict Python calculation on the stepped floor
found seven voids at 4.58 Å. This follow-up explains that count after
seeing it. The transitional cut, the larger radii and the Rust runs
are still unseen.

## Predict full inventories from the coordinates

Work in lattice units. The expanded radius is $q=(R+r)/P$. At
4.58 Å the squared radius is greater than 4.27. On every plane
$y=\pm 2$ and farther out, all lattice sites are occupied. For any
free position let $a,b$ be its absolute distances to the nearest
integer in $x,z$. Then $|y|<2$ and

$$
a^2+b^2+(2-|y|)^2>q^2.
$$

Thus $a,b$ are both positive. Integer planes in $x$ and $z$ block
passage. For the center $c$ of a unit square in the $xz$ plane at
$y=0$, any free point $p$ of that column satisfies

$$
\|p-c\|^2=(1/2-a)^2+(1/2-b)^2+y^2
\leq 1/2-a^2-b^2+y^2 < 4.5-q^2.
$$

The last bound uses $2y^2-4|y|\leq0$. Check all 70 centers against
every atom. Expect squared distances to the nearest atom of at most
2.5 or exactly 4.5. In the first case the triangle inequality excludes
the entire column because $\sqrt{2.5}+\sqrt{4.5-q^2}<q$ at the lower
test radius. In the second case every free point connects straight
to the center. For each atom $A$ and $0<t\leq1$ use

$$
\|(1-t)p+tc-A\|^2=(1-t)\|p-A\|^2+t\|c-A\|^2-t(1-t)\|p-c\|^2>q^2 .
$$

Every such center therefore represents one distinct finite void.
At $q^2\geq4.5$ no free position remains.

Expect seven voids on the step and eight on the transition at
both 4.58 and 4.625 Å. In the latter cut the original course can
lose all its sampled positions while all these voids survive.
Test complete exclusion at 4.75 Å. Require a bijection between
the predicted centers, strict wet components and registered
`Void` features on each capture. Compare actual membership at each
radius. A repeated display ID alone cannot establish continuity.
