# Can geometric distances resolve the boundary votes?

The [whole-region bounds](whole_region_limit.md) separate an avoidable
vote error from parts of regions that cross the reference boundary.
Use the same graph, probe schedule and initial hop ties. Test two
ways to use the spatial positions of the free region witnesses.

## Register the criteria

The two sets of seeds come from native lineage. Central seeds are
the projected footprint of the selected sealed chamber. Competing
seeds are the projected footprints of other sealed descendants and
the mouth regions of the chosen open component. Only initial hop
ties receive an alternative vote. Hold the strict-hop support fixed.

1. **Primary criterion.** On the existing regional graph, weight each
   edge by the Euclidean distance between its endpoint witnesses.
   Find the shortest weighted route to each seed set. Bound the edge
   lengths in nanometers on a grid with a step of 2⁻³² nm. Use shortest
   paths on the lower and upper weights to enclose each distance.
   A certified smaller bound means its upper endpoint is below the
   other distance's lower endpoint.
2. **Secondary criterion.** Compare the squared Euclidean distances
   from the region witness to the closest witness in each seed set.
   Compute the comparison with exact rational arithmetic.

Choose the closer seed set. At an exact equality or overlapping
primary intervals, retain the decision of the frozen relative-profile
policy that includes equal votes. The witness coordinates are samples
of native free regions. Edge weights measure displacement between
those samples, and the direct distances measure proximity alone.
Physical lengths of continuous free paths require separate certificates.
The geometry of the reference box plays no role in either prediction.

## Test transfer

Use the paired straight case, long arm, moved neck, both elbows and
the known offset. Add one held-out offset using the original eight
ring atoms. Move them 0.46875 Å south with the original coordinates
of all other atoms. Use precisely the same three probe radii as the
original offset protocol. Check the new open path through
`(2.5, −0.46875, 0) Å`, the connected central box and its four distinct
windows and four exterior mouths. Certify the central boundary at
the larger radii. Record any separate enclosed components. Freeze
both-backend predictions before running this independent reference.

Compare each selection's missed, excess and total error to the
frozen relative-profile policy. A primary transfer passes only if
it reduces error on the known offset and the held-out offset, and
does not increase it on the prior controls. A case without hop ties
can test unchanged behavior, and a withheld or physically
unqualified result cannot demonstrate transfer. Report each outcome
with its scope. The selection and public decision remain under
[TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179).
