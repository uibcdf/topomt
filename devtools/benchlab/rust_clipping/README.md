# TopoMT DFND Rust companion

This directory builds `topomt-dfnd-rust`, the compiled companion for strict
DFND queries in TopoMT. It packages the Rust sources also used by the BenchLab
prototype. The companion has its own platform wheel. The TopoMT package and
its Conda `noarch` recipe can be installed independently.

Build the source archive and wheel from this directory with `python -m build`.
The build uses Cargo, the Rust dependencies in `Cargo.lock` and setuptools-rust.
An installed wheel needs no compiler. Use a wheel built for your platform and
install it alongside TopoMT with `python -m pip install path/to/wheel.whl`.

Check availability with `topomt.dfnd.available_dfnd_backends()`. TopoMT selects
the companion automatically for `connectivity_policy='shared_faces'` when it
is installed. Pass `backend='rust'` to require it. The default is one worker.
An explicit higher `workers` value bounds parallel support construction within
that query.

## Experimental T-Rux clipper

Build from the root of the TopoMT checkout in the development environment.
Use a local T-Rux repository that contains
`0aedd05523335c363de59487d4071b73d0fd744c` from
[Forgejo](https://git.uibcdf.org/MolI/trux/pulls/12). If the Git object is
missing, fetch that revision from the T-Rux Forgejo remote. The command
archives the pinned object and applies the receiver adapter in scratch.
It uses the experimental Cargo lock and the local crate cache.

```bash
trial_dir=$(mktemp -d /tmp/topomt-trux-clipper.XXXXXX)
python -m devtools.benchlab.build_trux_clipper ../trux "$trial_dir/clipper"
python -m devtools.benchlab.trux_clipper_replay 2pk4 scipy "$trial_dir/clipper/_dfn_clip.so" "$trial_dir/2pk4.json"
```

The Linux build yields a shared library and `build.json` with the source
revision, receiver inputs and binary hash. The replay loads the named
library explicitly. Its `scipy` or `trux` argument selects triangulation
independently of the clipping build. The supplied cross-provider replay
records the identity of the T-Rux Python editable in the development
environment. See [the receiving evidence](../../../devguide/DFND/trux_clipper_optimizations_2026_12_22.md).
