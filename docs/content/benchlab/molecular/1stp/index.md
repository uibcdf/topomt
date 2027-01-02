# Streptavidin

The archived 1STP input has 1,001 heavy atoms in its single frame,
including 100 heteroatom records. It is identical in the CASTp3 and
CASTpFold archives. This is a control for whether two detectors can
locate the same part of a protein while grouping its concavities
at different scales.

At 1.4 Å, OpenCASTp's `pocket:4` and DFND's `POC-1` share five
tetrahedral carriers and each reports one opening under its definition.
On this same input, fpocket reports three pockets. One alpha-sphere center
per pocket admits the probe and belongs to `POC-1`. To decide how much
the fpocket pockets overlap or extend into distinct parts of that feature
would require further spatial sampling.

[Panel protocol and replay](../provider_comparison.md) ·
{download}`Source and exact observations <provider_panel_v1.json>`

## Expanded molecular comparison

[Twenty-system comparison](../provider_comparison_20.md) ·
{download}`Matched provider receipt <provider_panel_v2.json.gz>`
