# Move the basin witnesses independently of the wall

Use the frozen oblique column with its original atoms, hull, probe
and window. Reserve two pairs whose transverse coordinates differ
and whose joining segments have opposite slopes. The third pair
has equal x coordinates with both witnesses in the western basin.
Reuse the three independently bounded transition heights from the
original model. No event height or reference plane enters selection.

Check exact clearance of the vertical witness segments across the
window. For each of the five registered thin slabs, check all three
pairs with the power-cell validator. Check the cap up to the middle
slab's center and reuse the checked topology for all pairs within
each domain. Require the opposite-basin pairs to reproduce the
registered connection sequence and the same-basin pair to stay
connected in all five slabs. Require all pairs to connect in the cap.

Use both coordinates of each witness to determine which vertical
planes can separate it from the other. Propose the actual bisector
and the planes determined by native wall atom pairs. Record checked
closures, unresolved proposals and native connection states. Test
both orders of the rising pair. Require the same candidate planes
and verification states in both orders and preserve witness order
in the diagnostics. Compare Python and Rust clipping with one
shared SciPy/Qhull triangulation policy.
