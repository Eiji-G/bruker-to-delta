---
name: bruker-to-delta
description: Convert Bruker 1D proton NMR ZIP archives to JEOL Delta-importable NMRPipe FID files with orientation QC. Use for Delta用に変換 or Bruker 1H NMR conversion.
---

# Bruker to Delta

1. Use Python 3 with NumPy; run `python convert.py INPUT.zip OUTPUT_DIR` from this skill directory. Use a fresh output directory outside the repository. Never upload input data to a public service or commit it.
2. Require complete 1D proton complex FID and processed reference (`fid`, `acqus`, `pdata/*/1r`, `procs`). Only integer, nonnegative explicit GRPDLY is supported. Reject other nuclei, multidimensional data, unknown types, or unsupported delays. Do not guess missing parameters.
3. The converter retains the original complex sign convention, removes integer delay and compares forward/reflected spectral directions against the processed reference. Stop on QC failure; never deliver a failed result as valid.
4. Return generated `.fid` files and orientation QC results. No processed spectrum is needed as output. Use anonymous sequential filenames and do not copy acquisition identity metadata. The user performs FT, phasing, chemical shift referencing and integration in Delta.
5. State that orientation correlation is a heuristic, not absolute shift, integration or phase validation. The original algorithm was user-tested on one 1D proton dataset; broader instrument compatibility is not established. Do not claim exact quantitative equivalence.

Do not include raw research data, identifying metadata, spectra, acquisition paths or licenses in repository commits. Synthetic test data only.
