# Follow a separator across a hull edge

Place three wall atoms on `x + y + z/2 = -3/32 nm` inside a box.
The ends of the cut lie on opposite y-faces at the base of
the height window. At `z = 5/16 nm` its upper-y end crosses
the hull edge at `x = -1/2 nm` and `y = 1/4 nm`. Above that
height it follows the negative x-face.

Infer the plane from positive-area wall atoms. Record the two
active boundary faces on both sides of the switch and verify
gap ownership in the complete horizontal sections. Check
five thin slabs below, at and above the switch with the
independent power-cell validator. Verify both Python and
Rust DFND clipping and preserve the earlier fixed-face
controls.
