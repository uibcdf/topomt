# Exact received-input comparison on two tubes

The [BenchLab report](../../tube_reference_comparison.md) records the
matched comparison from source `893d147`, owned by
[Forgejo #136](https://git.uibcdf.org/MolI/topomt/issues/136).
[summary.json](summary.json) identifies the six profiles, the archive
digest and every member's SHA-256. The archived `protocol.json` binds
the original models, proofs and frozen fixtures. Each capture and check
has a separate receipt.

In a matching checkout, extract [receiving.zip](receiving.zip) into a new
directory, set `capture` to its absolute path and check the member digests.
With the resource envelope checked, the reference for the wide 1.4 Å
profile can be read independently from the repository root.

```bash
python -m devtools.reference_validator verify \
  "$capture/outputs/wide_1_4/native/model.json" \
  "$capture/outputs/wide_1_4/reference/certificate.json"
```

The `verify` command recomputes the complete topology and the outward
volume enclosures from these files. The native observation and point/path
diagnostics are separate records. The two observation stages and the
supplemental path check use one CPU and a 2 GiB address-space limit.
The twelve primary commands total 561.808 wall seconds and 498.184
waited CPU seconds. The peak child RSS is 292,908 KiB. The supplemental
path check takes 35.843 wall seconds. The first launcher attempt failed
before opening the worker script. The retained observations come from
the corrected invocation.
