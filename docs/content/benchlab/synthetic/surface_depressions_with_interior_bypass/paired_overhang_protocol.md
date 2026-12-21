# Retain two equally supported separators

Reuse the four atoms of the displaced overhang column. Replace
the single column with two copies at the registered x positions.
Keep the x-boundary sites, moving them outward with the hull,
and drop the four remaining floor sites. All positions, radii,
the probe radius and the height window are exact rational inputs.

Pass the two outer witnesses and the height window to the
unchanged plane selector. Withhold both column positions and
the center witness. Require two best verified candidates when
the independently computed reclosure intervals coincide.
Record every candidate score and preserve the tied planes.

Check that each column plane intersects only its own four
probe-expanded spheres. For both planes use the circle-pair
quadratics to bound the northern opening, its reclosure and the
southern reopening. For the three witnesses certify clearance
throughout the window. Use the power-cell validator to check
the three witness pairs in each registered slab and in the cap
below the middle slab. In the closed slab the three witnesses
must occupy three distinct regions. The cap must connect them
through the lower openings of both walls.

Repeat the native search with Python and Rust clipping, using
SciPy/Qhull on the same coordinates. A tie in separator score,
the number of witness regions and the connected volume below
the closed section are separate observables.
