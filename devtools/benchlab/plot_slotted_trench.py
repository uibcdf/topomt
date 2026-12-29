"""Render the slot on the original top plane with equal length scales."""

import argparse
from fractions import Fraction as F
from pathlib import Path

from devtools.benchlab import slotted_trench as replay
from devtools.benchlab import slotted_trench_reference as ref


def render(output: Path) -> None:
    """Draw the excluded disks and mark each successful offset route."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle

    fig, axes = plt.subplots(3, 1, figsize=(10, 5.8))
    fig.subplots_adjust(left=0.06, right=0.95, top=0.93, bottom=0.13, hspace=0.55)
    ink = '#19384a'
    blocked = '#e1e6ea'
    free = '#00796f'
    for ax, r, row in zip(axes, ref.PROBES, replay.read('slot'), strict=True):
        model = ref.fixture('slot', r)
        high = max(a.center[2] for a in model.atoms)
        ax.set_facecolor(free)
        for a in model.atoms:
            if a.center[2] == high:
                ax.add_patch(
                    Circle(
                        (float(a.center[0] * 10), float(a.center[1] * 10)),
                        float(10 * (a.radius + r)),
                        fc=blocked,
                        ec='none',
                    )
                )
        ax.set_xlim(-7.5, 7.5)
        ax.set_ylim(-1.02, 1.02)
        ax.set_aspect('equal')
        ax.set_yticks([])
        ax.set_xticks([-6, -3, 0, 3, 6] if ax is axes[-1] else [])
        ax.tick_params(colors=ink)
        for spine in ax.spines.values():
            spine.set_visible(False)
        n = len(row['openings'])
        ax.set_title(
            f'Probe radius  {float(r * 10)} Å', loc='left', color=ink, fontsize=11
        )
        ax.set_title(
            {1: 'One continuous opening', 6: 'Six separate openings', 0: 'No exit'}[n],
            loc='right',
            color=ink,
            weight='bold',
            fontsize=11,
        )
        points = ref.positions(model)
        for name, route in row['routes'].items():
            if name == 'direct':
                if route['status'] == 'measured':
                    ax.plot(0, 0, 'o', color='white', ms=4)
                else:
                    ax.plot(0, 0, 'x', color='#8f2d17', ms=7, mew=1.8)
            elif route['status'] == 'measured':
                ax.plot(float(points[name][0] * 10), 0, 'o', color='white', ms=3)
    axes[-1].set_xlabel('Position along the slot (Å)', color=ink)
    fig.savefig(output, dpi=180, facecolor='white')
    plt.close(fig)


def compare(output: Path) -> None:
    """Map all inferred segments on the planes where the routes were found."""
    from math import sqrt

    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Circle

    def xy(p):
        return [10 * float(F(x)) for x in p[:2]]

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.55))
    fig.subplots_adjust(left=0.072, right=0.985, bottom=0.29, top=0.925, wspace=0.09)
    ink = '#19384a'
    colors = {
        'groove_candidate': '#00766e',
        'cleft_candidate': '#3851a2',
        'unresolved': '#b54618',
    }
    for ax, case in zip(axes, ('shallow', 'deep'), strict=True):
        r = ref.PROBES[1]
        model = ref.fixture(case, r)
        level = max(a.center[2] for a in model.atoms) - r / 2
        row = replay.read(case)[1]
        for a in model.atoms:
            d2 = (r + a.radius) ** 2 - (level - a.center[2]) ** 2
            if d2 > 0:
                ax.add_patch(
                    Circle(
                        (float(a.center[0] * 10), float(a.center[1] * 10)),
                        10 * sqrt(float(d2)),
                        fc='#e1e6ea',
                        ec='none',
                    )
                )
        ax.set_aspect('equal')
        ax.set_xlim(-7.5, 7.5)
        ax.set_ylim(-5, 5)
        ax.set_xticks([-6, -3, 0, 3, 6])
        ax.set_yticks([-4, -2, 0, 2, 4])
        ax.tick_params(colors=ink)
        ax.set_xlabel('Along the opening (Å)', color=ink)
        if case == 'shallow':
            ax.set_ylabel('Across the opening (Å)', color=ink)
        else:
            ax.set_yticklabels([])
        ax.set_title(
            case.capitalize() + ' trench', color=ink, weight='bold', fontsize=12
        )
        for spine in ax.spines.values():
            spine.set_visible(False)
        supplied = row['provided']['spans']
        ax.plot(
            *zip(xy(supplied[0]['start_nm']), xy(supplied[-1]['stop_nm']), strict=True),
            color=ink,
            lw=1.6,
            ls='--',
        )
        for v in row['automatic']['spans']:
            ax.plot(
                *zip(xy(v['start_nm']), xy(v['stop_nm']), strict=True),
                lw=3.5,
                color=colors[v['shape']],
                solid_capstyle='butt',
            )
    legend = [Line2D([0], [0], color=ink, lw=1.6, ls='--', label='Supplied axis')]
    for k, v in colors.items():
        legend.append(
            Line2D(
                [0],
                [0],
                color=v,
                lw=3.5,
                label={
                    'groove_candidate': 'Wider than deep',
                    'cleft_candidate': 'Deeper than wide',
                    'unresolved': 'Unresolved',
                }[k],
            )
        )
    fig.legend(
        handles=legend,
        loc='lower center',
        ncol=4,
        frameon=False,
        fontsize=10,
        bbox_to_anchor=(0.5, 0.005),
    )
    fig.savefig(output, dpi=165, facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--courses', type=Path)
    args = parser.parse_args()
    render(args.output)
    if args.courses:
        compare(args.courses)
