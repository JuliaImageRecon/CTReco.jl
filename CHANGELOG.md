# Changelog

## Unreleased

First release of CTReco with
- analytic reconstruction with FDK and filtered back projection, for parallel, fan and cone beams and short scans
- iterative reconstruction for any scan geometry, with the solvers of RegularizedLeastSquares.jl and with SIRT, SART and OS-SART, penalties such as total variation, and constraints
- preprocessing of measured intensities to line integrals
- reconstructions by name with `reconstruct("fdk", data; ...)`, forms with their settings and `CTReco.help`
- CPUs and GPUs of several vendors
