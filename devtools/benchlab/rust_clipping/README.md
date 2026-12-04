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
