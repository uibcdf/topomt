"""Plot sampled area ownership and terminal intersection from the two bend studies."""

import argparse
from fractions import Fraction as F
from pathlib import Path

from matplotlib.figure import Figure

from devtools.benchlab import bend_section_study as main
from devtools.benchlab import bend_terminal_study as study
from devtools.benchlab.asymmetric_chamber import _read

INK = '#16324a'


def _mid(bounds):
    return float(sum(map(F, bounds)) / 2)


def _draw():
    evidence = main.PLAN.parents[1] / 'evidence'
    source = _read(evidence / 'dfnd_bend_sections_v1.json.gz', study.MAIN)
    survey = _read(
        evidence / 'dfnd_bend_terminals_v1.json.gz',
        'b6d86347ed79428787778704de550d5ba520c768be2412c66c7d7d625fbe150b',
    )
    if survey['main_sha256'] != study.MAIN:
        raise ValueError('Different primary sections')
    fig = Figure(figsize=(10.4, 7.6), dpi=140, facecolor='white')
    fig.text(
        0.06,
        0.94,
        'Transverse cuts through the 120° bend',
        color=INK,
        weight='bold',
        size=19,
    )
    fig.text(
        0.06,
        0.9,
        'Probe radius 1.4 Å    /    Recovered channel route of length L = 26.94 Å',
        color=INK,
        size=11,
    )
    area = fig.add_axes((0.105, 0.58, 0.84, 0.22))
    ends = fig.add_axes((0.105, 0.116, 0.84, 0.25))
    for ax in (area, ends):
        ax.tick_params(colors=INK, labelsize=10, length=0, pad=6)
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis='y', color='#dce3e9', lw=0.8)
    cuts = [c for c in source['cuts'] if c['half_span'] == '1/16'][1:-1]
    stations = [16 * float(F(c['fraction'])) for c in cuts]
    floor = [0.0] * len(cuts)
    for feature in source['parents'][::-1]:
        label, color = {
            'channel': ('Channel', '#007765'),
            'pocket': ('Separate pocket', '#d78b3e'),
        }[feature['family']]
        height = [
            sum(
                100 * _mid(p['area_nm2'])
                for p in c['parts']
                if p['region'] == feature['region']
            )
            for c in cuts
        ]
        area.bar(stations, height, bottom=floor, width=0.72, color=color, label=label)
        floor = [a + b for a, b in zip(floor, height, strict=True)]
    area.set(xticks=stations, yticks=range(0, 21, 5), xlim=(0.5, 15.5))
    area.set_ylabel('Free area (Å²)', color=INK, labelpad=10)
    area.set_xlabel('Station along the route (sixteenths of L)', color=INK, labelpad=7)
    area.set_title(
        'A    Area by owner, half-span L/16',
        loc='left',
        color=INK,
        weight='bold',
        pad=16,
    )
    area.legend(
        loc='lower right',
        bbox_to_anchor=(1, 1.035),
        frameon=False,
        ncols=2,
        labelcolor=INK,
    )
    end = survey['ends']['end']
    rows = end['rows']
    k = [r['k'] for r in rows]
    ends.axhline(0, color=INK, lw=1)
    ends.axvline(end['selected'], ls=':', color=INK, lw=1.2)
    for index, marker, color in ((0, 'o', '#3566ae'), (1, '^', '#a53361')):
        values = [10 * _mid(r['trials'][index]['margin_nm']) for r in rows]
        ends.plot(k, values, marker, color=color, label=('L/16', 'L/8')[index], ms=5)
    ends.set(
        xticks=[1, 4, 8, 11, 15, 20, 24, 28, 32], xlim=(0.5, 32.5), ylim=(-0.72, 0.49)
    )
    ends.set_ylabel('Signed margin (Å)', color=INK, labelpad=10)
    ends.set_xlabel(
        'Distance along the route from MOU-3 (units of L/1024)', color=INK, labelpad=7
    )
    ends.set_title(
        'B    Does the plane intersect MOU-3?',
        loc='left',
        color=INK,
        weight='bold',
        pad=16,
    )
    ends.legend(
        loc='lower right',
        bbox_to_anchor=(1, 1.035),
        frameon=False,
        ncols=2,
        labelcolor=INK,
    )
    ends.text(11.5, 0.315, 'Access checked at k = 11', color=INK, size=10)
    ends.text(32, 0.08, 'Intersects', ha='right', color=INK, size=10)
    ends.text(32, -0.14, 'Misses', ha='right', color=INK, size=10)
    return fig


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new file for the plot')
    _draw().savefig(args.output)
