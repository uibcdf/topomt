"""Coordinate files packaged for TopoMT examples, tests and BenchLab."""

from pathlib import Path


class _Systems(dict[str, dict[str, Path]]):
    """Mapping from system names to their files, with descriptive metadata."""

    info: dict[str, dict[str, str]]


_DATA = Path(__file__).resolve().parent / 'data/systems'

systems = _Systems(
    {
        'regular_tetrahedron': {
            'regular_tetrahedron.pdb': _DATA / 'synthetic/regular_tetrahedron.pdb',
        },
    }
)
systems.info = {
    'regular_tetrahedron': {
        'description': 'Four carbon atoms at the vertices of a regular tetrahedron.',
        'provenance': 'Original ATOM input of the BenchLab regular tetrahedron comparisons.',
    },
}
