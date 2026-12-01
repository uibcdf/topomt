"""Coordinate files packaged for TopoMT examples, tests and BenchLab."""

from pathlib import Path


class _Systems(dict[str, Path]):
    """Mapping from stable system names to local paths, with descriptive metadata."""

    info: dict[str, dict[str, str]]


_DATA = Path(__file__).resolve().parent / 'data/systems'

systems = _Systems(
    {
        'regular_tetrahedron': _DATA / 'synthetic/regular_tetrahedron.pdb',
    }
)
systems.info = {
    'regular_tetrahedron': {
        'description': 'Four carbon atoms at the vertices of a regular tetrahedron.',
        'provenance': 'Original ATOM input of the BenchLab regular tetrahedron comparisons.',
    },
}
