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
        'separated_gates': {
            'separated_gates.pdb': _DATA / 'synthetic/separated_gates.pdb',
        },
        'parallel_passages': {
            'parallel_passages.pdb': _DATA / 'synthetic/parallel_passages.pdb',
        },
        'twin_hexagonal_pores': {
            'twin_hexagonal_pores.pdb': _DATA / 'synthetic/twin_hexagonal_pores.pdb',
        },
    }
)
systems.info = {
    'regular_tetrahedron': {
        'description': 'Four carbon atoms at the vertices of a regular tetrahedron.',
        'provenance': 'Original ATOM input of the BenchLab regular tetrahedron comparisons.',
    },
    'separated_gates': {
        'description': 'Six carbon centers with two gates through a common tetrahedron.',
        'provenance': 'Constructed for the BenchLab test of continuous probe passage.',
    },
    'parallel_passages': {
        'description': 'Two probe paths traverse the same six Delaunay tetrahedra.',
        'provenance': 'Three finite repeats of separated_gates along the 1–2 edge.',
    },
    'twin_hexagonal_pores': {
        'description': 'Two open-ended hexagonal pores with a shared wall and internal carbon sites.',
        'provenance': 'The parallel_passages array enclosed by two six-sided carbon walls.',
    },
}
