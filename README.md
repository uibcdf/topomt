# TopoMT

*A Python library for the hierarchical analysis of molecular surface topography*

[![MolSysSuite: Scientific Component](https://img.shields.io/badge/MolSysSuite-scientific%20component-0b7285?labelColor=24292f)](https://github.com/uibcdf/molsyssuite/blob/main/devguide/repository_badges.md#scientific-component)
[![MolSysSuite policy](https://github.com/uibcdf/topomt/actions/workflows/molsyssuite-policy.yml/badge.svg?branch=main)](https://github.com/uibcdf/topomt/actions/workflows/molsyssuite-policy.yml)
[![Python 3.11 | 3.12 | 3.13](https://img.shields.io/badge/Python-3.11%20%7C%203.12%20%7C%203.13-3776AB?logo=python&logoColor=white)](https://github.com/uibcdf/molsyssuite/blob/main/devguide/python_policy.md)
[![License](https://img.shields.io/github/license/uibcdf/topomt)](https://github.com/uibcdf/topomt/blob/main/LICENSE)
[![Tests](https://github.com/uibcdf/topomt/actions/workflows/CI.yaml/badge.svg?branch=main)](https://github.com/uibcdf/topomt/actions/workflows/CI.yaml)

TopoMT maps **topographic features** of molecular systems. In a single result you can find a channel, locate the atoms supporting each mouth and follow their links. [Read a Topography result](docs/content/user/reading_topography.md) for an executable example. The [feature map](docs/content/user/feature_hierarchy_doc.md) explains which kinds of finding each method can currently report.

Original third-party engines are optional. See the [supported engines and
installation requirements](docs/content/user/third_party_engines.md) for Python
library, executable, web-service and native routes.

## Development and distribution status

Start with the [developer guide](devguide/index.md) for onboarding, current work
and transferring development to another machine.

For questions and scientific-resource conversations, start with
[TopoMT Discussions](https://github.com/uibcdf/topomt/discussions/132).
Contributors maintaining that area should read
[the category, label and follow-up instructions](devguide/discussions.md).

[Topography BenchLab](docs/content/benchlab/index.md) is the dedicated system
study and comparison laboratory, with synthetic geometries and a separate collection for real molecular systems.

Metadata and configured source/installed matrices target Python 3.11–3.14; routine
workspace development uses `MolI_dev@3.14`. Qualification/admission stays
tracked in [#16](https://github.com/uibcdf/topomt/issues/16). Distribution controls
and public receiving evidence remain partial in [#78](https://github.com/uibcdf/topomt/issues/78).
See [source installation](docs/content/about/installation.md) and the optional
[reviewed environment tools](devtools/conda-envs/README.md); no public release or
complete installed compatibility is inferred from this configuration.
