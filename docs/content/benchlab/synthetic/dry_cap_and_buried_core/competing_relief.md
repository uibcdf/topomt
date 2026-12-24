# Competing dry extents on the same cap

The [multisite control](multisite_relief.md) has one connected cap
over the folded reference, with or without a coplanar middle site.
Here two hypotheses assign relief to the two extreme sites
individually. Each hypothesis removes one tip and retains the other
sites. Its volume is the part of the complete center hull outside
that reduced hull.

## Compare the two exact supports

For each dry tetrahedron, clip its interior against each reduced
hull and against their intersection. Inclusion–exclusion gives the
part assigned to both hypotheses. The separate candidate volumes
also agree with the differences of independently certified hull
volumes. The construction clips the actual DFND dry carriers.

| Sampling of the same cap | Whole cap in nm³ | Each candidate in nm³ | Shared by both in nm³ | Outside both candidates in nm³ |
| --- | ---: | ---: | ---: | ---: |
| Two tips | $5/6$ | $1/6$ | $1/54$ | $14/27$ |
| Two tips and a coplanar middle site | $5/6$ | $1/12$ | 0 | $2/3$ |

For the two-tip construction put $h=(1-x)/2$ on the quadrant
$x,y\geq0$. The common thickness is $h-(1+y)/3$ for
$0\leq x\leq1/3$ and $0\leq y\leq3h-1$. It is zero elsewhere
in that quadrant. Integration over its four reflected copies
gives $1/54$ nm³. The middle site joins the retained top segment
when either extreme is removed, so the two removed parts in the
three-site model occupy opposite sides of $y=0$. Their overlap
has zero volume.

Both samplings give the same group extent. In the two-tip model
the individual candidates claim a common volume. In the three-site
model there is no positive-volume overlap, and two thirds of a
cubic nanometre remain unassigned. Within this trial, a unique
individual assignment requires both exclusivity and coverage of
the grouped extent. The two models retain alternatives and the
unassigned volume. Reversing source order preserves the measured
volumes of the first case.

## Reproduce the study

Use SciPy/Qhull and one strict Python worker from the repository root.

```bash
python -m devtools.benchlab.competing_dry_relief /tmp/competing_relief.json.gz
```

Download the {download}`competing relief receipt <competing_relief_v1.json.gz>`.
