# Bruker to Delta (experimental)

Convert 1D proton Bruker NMR ZIP archives to NMRPipe time-domain `.fid` for JEOL Delta. Includes an AI skill definition (`SKILL.md`). No real experimental data or personal information is distributed.

## Usage

```sh
python -m pip install -r requirements.txt
python convert.py input.zip output
python -m unittest discover -s tests
```

Open the resulting `.fid` in Delta, Fourier transform, phase, manually reference chemical shifts and integrate. Use a fresh output directory. For AI-assisted usage, load `SKILL.md` and run the bundled script with the input ZIP.

## Scope and limitations

- 1D complex proton data only; explicit nonnegative integer group delay only. No fractional delay or legacy filter lookup. The integer-delay algorithm trims the initial delay and two trailing points when delay is positive; this reproduces one user-confirmed conversion, not a general digital-filter correction method.
- Requires processed Bruker `1r` and `procs` for a conservative direction check. The correlation check can reject valid spectra and cannot prove absolute referencing or quantitative equivalence. Failed QC stops conversion. No automatic sign guessing.
- NMRPipe header is written directly; one original conversion has been opened and visually checked in Delta. Broad compatibility and quantitative equivalence remain unverified. Use manual reference correction in Delta.
- Input archives are read without extracting paths. Use trusted archives only. Output files contain experimental signal and should remain private even though identifying metadata is omitted.

References: [JEOL NMRPipe import](https://www.jeol.com/solutions/applications/details/NMDT_0073.php), [nmrglue documentation](https://nmrglue.readthedocs.io/).

License: not yet selected by the owner.
