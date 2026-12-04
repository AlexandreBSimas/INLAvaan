# Local verification 04 — 2026-12-01

Verified candidate: a93a6347a6db09108c8783f0177eaf9775788578.
Archive: inlavaan-local-results-20261201T105403Z-102676.zip.
SHA256: fb9880c5260c2b0c4cbe1092fd530d52b5f8fde88a4843b364675c2890515585.
ZIP CRC and all 28 payload hashes passed. All eight stage statuses zero.
Full suite: 845 passing expectations, 0 failures, 0 errors, 0 warnings; 203 records, two explicitly skipped files (legacy binary and documentation). Focused: 274 expectations, 19 records, no failures/errors/warnings.
Nine model comparisons at three points each: max absolute direct and combined likelihood discrepancy 3.63797880709171e-12, max scaled native gradient discrepancy 5.74403366747649e-7. All nine pass. Fixed-x complete likelihood now agrees in both entry points.
Four initialization/optimization probes pass. Native labelled SEM score discrepancy 1.5486850062921e-7, stationarity 8.85620465851389e-6; native PoliticalDemocracy GCP score discrepancy 2.49186555378597e-8, stationarity 8.9779568390392e-6, objective discrepancy 3.36012817570008e-9, min scientific covariance eigenvalue 0.0809872395411077. Corresponding R stationarity 0.000115210241347086 and 0.000582110715185991. Directional curvature exported but not included in previous pass gates. This is a verified checkpoint, not a general theorem or final PR audit.
Outstanding: legacy sparse GCP projected covariance support, normalized joint correlation prior, fixed nonunit variances and general equality constraints, fixed-x FIML, public binary model integration, posterior accuracy/cost. Preserve original PR and original parameterization.
Raw results ZIP retained; CSV and logs should accompany next cumulative bundle. No release or PR submission.
