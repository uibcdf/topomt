"""Reconcile catalogued synthetic inputs with the BenchLab source collection."""

import argparse
import json
import re
from collections import defaultdict
from decimal import Decimal
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CATALOG = ROOT / 'topomt/data/synthetic'
STUDIES = ROOT / 'docs/content/benchlab/synthetic'


def _digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def _geometry_keys(path: Path) -> tuple[str, str]:
    """Hash exact coordinates separately from coordinates with element labels."""
    rows = []
    for line in path.read_text().splitlines():
        if line.startswith(('ATOM  ', 'HETATM')):
            coords = [Decimal(line[i : i + 8].strip()) for i in (30, 38, 46)]
            rows.append(
                (
                    *(str(v.normalize()) if v else '0' for v in coords),
                    line[76:78].strip().upper(),
                )
            )
    if not rows:
        raise ValueError(f'No atom coordinates in {path.name}')
    centers, with_elements = (
        sha256(json.dumps(sorted(values), separators=(',', ':')).encode()).hexdigest()
        for values in ([row[:3] for row in rows], rows)
    )
    return centers, with_elements


def _rooted(path: Path) -> str:
    return path.relative_to(ROOT).as_posix()


def _units() -> list[Path]:
    index = (STUDIES / 'index.md').read_text()
    table = [
        link
        for line in index.splitlines()
        if line.startswith('| [')
        for link in re.findall(r'\]\(([^)#]+\.md)\)', line.split('|')[1])
    ]
    pages = sorted({STUDIES / name for name in table})
    if not pages or any(not path.is_file() for path in pages):
        raise ValueError('The BenchLab system table must link valid source pages')
    return pages


def _navigation() -> list[Path]:
    text = (STUDIES / 'index.md').read_text()
    tree = text.split('```{toctree}', 1)[1].split('```', 1)[0]
    pages = sorted(
        {
            STUDIES / f'{row.strip()}.md'
            for row in tree.splitlines()
            if row.strip().endswith('/index')
        }
    )
    if not pages or any(not path.is_file() for path in pages):
        raise ValueError('The BenchLab navigation must link valid study indices')
    return pages


def inventory() -> dict:
    """Report explicit links, identical inputs, name matches and unresolved entries.

    Explicit links include catalogue links to study pages and PDB downloads
    on the indexed study pages. These links and the coordinate and element
    matches identify candidate inputs. A case's radii, probe, frame and
    scientific coverage remain in its own reference and result records.
    """
    matching: dict[str, list[str]] = defaultdict(list)
    files_in_studies = sorted(STUDIES.rglob('*.pdb'))
    provider_outputs = [
        f for f in files_in_studies if 'results' in f.relative_to(STUDIES).parts
    ]
    assets = [f for f in files_in_studies if f not in provider_outputs]
    for file in assets:
        _, key = _geometry_keys(file)
        matching[key].append(_rooted(file))
    names: dict[str, list[str]] = defaultdict(list)
    study_sources: dict[str, list[str]] = defaultdict(list)
    units = _units()
    navigation = _navigation()
    for page in sorted(set(units) | set(navigation)):
        page_path = _rooted(page)
        names[page.parent.name if page.name == 'index.md' else page.stem].append(
            page_path
        )
        downloads = set(
            re.findall(r'\{download\}`[^`]*<([^<>`]+\.pdb)>`', page.read_text())
        )
        for download in sorted(downloads):
            source = (page.parent / download).resolve()
            if source.parent == CATALOG and source.is_file():
                study_sources[source.name].append(page_path)

    listed = (CATALOG / 'README.md').read_text()
    table = set(re.findall(r'^\| `([^`]+\.pdb)`', listed, re.M))
    files = {f.name: f for f in CATALOG.glob('*.pdb')}
    if files.keys() != table:
        raise ValueError('The packaged PDBs and the catalogue table disagree')
    entries, identical = {}, defaultdict(list)
    for name, file in sorted(files.items()):
        centers, key = _geometry_keys(file)
        identical[centers].append(name)
        entries[name] = dict(
            sha256=_digest(file),
            centers_sha256=centers,
            centers_and_elements_sha256=key,
            identical_study_centers=matching[key],
            named_study_pages=names[file.stem],
        )
        if name in study_sources:
            entries[name]['study_source_links'] = study_sources[name]
    for line in listed.splitlines():
        first = re.match(r'^\| `([^`]+\.pdb)`', line)
        if first:
            links = re.findall(r'\]\(([^)]+/benchlab/synthetic/[^)]+\.md)\)', line)
            entries[first[1]]['catalogue_links'] = [
                _rooted((CATALOG / link).resolve()) for link in links
            ]
    aliases = sorted(group for group in identical.values() if len(group) > 1)
    for group in aliases:
        for name in group:
            entries[name]['same_center_catalogue_entries'] = [
                other for other in group if other != name
            ]
    accounted = [
        k
        for k, row in entries.items()
        if row['catalogue_links']
        or row['identical_study_centers']
        or row['named_study_pages']
        or row.get('study_source_links')
    ]
    return dict(
        schema='topomt.benchlab.synthetic-inventory/1',
        catalogue_entries=entries,
        study_table_pages=[_rooted(path) for path in units],
        navigable_study_indices=[_rooted(path) for path in navigation],
        study_coordinate_files=len(assets),
        excluded_provider_outputs=[_rooted(f) for f in provider_outputs],
        duplicate_catalogue_centers=aliases,
        candidates_from_index_or_pdb=accounted,
        unresolved_catalogue_entries=sorted(entries.keys() - set(accounted)),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new destination')
    args.output.write_text(json.dumps(inventory(), indent=2, sort_keys=True) + '\n')
