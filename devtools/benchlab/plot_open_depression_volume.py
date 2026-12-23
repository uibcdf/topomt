"""Plot the measured open center volume at each registered probe size."""

import argparse
import gzip
import json
from fractions import Fraction as F
from io import BytesIO
from pathlib import Path

from matplotlib import rc_context
from matplotlib.figure import Figure


def _read(path: Path, case: str) -> list[dict]:
    with gzip.open(path, 'rt') as stream:
        record = json.load(stream)
    if (
        record['schema'] != 'topomt.benchlab.open-depression-volume/1'
        or record['case'] != case
    ):
        raise ValueError(f'Expected a checked {case} volume record')
    return record['selected']['cuts']


def _midpoint(bounds: list[str]) -> float:
    lo, hi = map(F, bounds)
    return float((lo + hi) / 2)


def _plot(groove: Path, well: Path, output: Path) -> None:
    figure = Figure(figsize=(8.2, 3.75), layout='constrained')
    absolute, relative = figure.subplots(ncols=2, sharex=True)
    for path, case, label, color, marker in (
        (groove, 'surface_groove', 'Surface groove', '#007765', 'o'),
        (well, 'blind_well_d6_r6', 'Shallow well', '#b54b19', 'D'),
    ):
        cuts = _read(path, case)
        radii = [float(F(row['probe_nm']) * 10) for row in cuts]
        for axis, field, scale in (
            (absolute, 'volume_nm3', 1000),
            (relative, 'starting_fraction', 100),
        ):
            values = [scale * _midpoint(row[field]['open']) for row in cuts]
            axis.scatter(radii, values, s=52, color=color, marker=marker, label=label)
    absolute.set(ylabel='Open center volume (Å³)', ylim=(-6, 252))
    relative.set(ylabel='Original center volume still open (%)', ylim=(-2, 107))
    for axis in (absolute, relative):
        axis.set(xlabel='Probe radius (Å)', xticks=(1.4, 1.8, 2.2), xlim=(1.29, 2.31))
        axis.set_axisbelow(True)
        axis.grid(axis='y', alpha=0.23)
        axis.spines[['top', 'right']].set_visible(False)
    # Both normalized series start at 100%. Show both marker outlines there.
    relative.collections[0].set_sizes([114, 52, 52])
    absolute.legend(loc='upper right', frameon=False)
    svg = BytesIO()
    with rc_context({'svg.hashsalt': 'open-depression-volume/1'}):
        figure.savefig(svg, format='svg', metadata={'Date': None})
    output.write_bytes(
        b'\n'.join(line.rstrip() for line in svg.getvalue().splitlines()) + b'\n'
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('groove', type=Path)
    parser.add_argument('well', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    _plot(args.groove, args.well, args.output)
