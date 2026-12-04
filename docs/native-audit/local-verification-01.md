# Local verification 01 — 2026-12-01

Received archive: inlavaan-local-results-20261201T091253Z-5507.zip
Archive SHA256: 18e798194031e753d98817dd2d2f0c9571401222cc1fe1d2150b427c1d72e1e0
ZIP CRC and all 23 payload SHA256 entries verified.
R 4.6.2, Ubuntu 26.04.1, lavaan 0.7-3, g++ GNU C++20.

Pinned candidate 943eecb50b2f2a0cddaea5ef28a35c16d0f37366 and original cb84fa6 built and linked their C++ shared libraries. Both failed during R lazy loading; upstream cpp_port b1874b9 failed at the same point. Error: object 'lav_model_gradient' not found. No compiled runtime test has been executed for these three snapshots. This is an inherited dependency API incompatibility, not a C++ compilation error.

Pinned upstream main 8daf2da installed. Test summary: 706 test records, 3920 passing expectations, zero failures/errors/warnings, 126 records marked skipped (many CRAN skips). The model script returned nine REFERENCE_ONLY lavaan fits; it did not compare native inference. The upstream refs captured during local execution show main moved to 416ec811bb3891708f667558fd21ca0b5246e907; corr still absent. Keep main pinned for reproducibility; review newer main separately.

Source inspection: lavaan 0.7-3 renamed lav_model_gradient to lav_model_grad, and several mvnorm/partable/sample-statistics internals. GLIST, sample.mean, Sigma, etc. changed to snake-case or other names. The cluster decomposition result also changed field names. Current upstream main already handles new naming. The patch preserves existing GCP/native architecture and adds explicit lazy compatibility adapters. Also use the updated model and lavcache in reference likelihood and group weight convention from upstream main. No wholesale import or rebase. Add force_full_init diagnostic option without changing default.

Next: reuse locally installed dependencies, run candidate only, NOT_CRAN=true; separately retain original baseline results (do not alter baseline). Test runtime adapter signatures, native/R values, gradients, priors, GCP, mediation, multilevel and full test suite. New adapter code is source-reviewed, not locally executed. Old and new lavaan compatibility require runtime certification; other API changes may surface.
