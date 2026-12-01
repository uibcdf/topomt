"""The narrow-tube notebooks remain valid as working sources."""

import ast
from pathlib import Path

import nbformat
import pytest

CASE = (
    Path(__file__).resolve().parents[1]
    / 'docs/content/benchlab/synthetic/straight_tube_narrow_dense'
)


@pytest.mark.parametrize('name', ['system', 'dfnd'])
def test_tube_notebook_code_cells_parse(name):
    path = CASE / f'{name}.ipynb'
    notebook = nbformat.read(path, 4)
    for index, cell in enumerate(notebook.cells):
        if cell.cell_type == 'code':
            ast.parse(cell.source, filename=f'{path.name} cell {index}')
