# v61 return — verified summary, 2026-12-03

Original ZIP retained as user return: INLAvaan-v61-linux-20261203T142740Z-rEjtCj.zip (1013238 bytes), SHA256 a119d669dc5d1d256fca45488560d1215c8f97396c47430cf4c8cb2fa9400a72. This summary transcribes checked TSV records; original full archive holds all RDS, logs, manifests and source bytes. Not a substitute for raw draws.

```tsv
repetition	init	mode_gap	covariance_gap	evidence_gap	probe_value_gap	probe_score_gap	stationarity	fit_seconds	extraction_seconds	status
1	native_light	5.75132004602738e-06	2.57300320598802e-06	1.69481108969194e-06	4.54747350886464e-13	4.8823773335315e-14	3.8211437230471e-06	0.283	0.116	PASS_FIT_EQUIVALENCE
2	native_light	5.75132004602738e-06	2.57300320598802e-06	1.69481108969194e-06	4.54747350886464e-13	4.8823773335315e-14	3.8211437230471e-06	0.214	0.117	PASS_FIT_EQUIVALENCE
3	native_light	5.75132004602738e-06	2.57300320598802e-06	1.69481108969194e-06	4.54747350886464e-13	4.8823773335315e-14	3.8211437230471e-06	0.214	0.113	PASS_FIT_EQUIVALENCE
```

Initialization (identical for all three):
```tsv
n	original_cov_gap	corrected_cov_gap	normalization_identity	sample_mean_gap
75	0.207730882956911	0	1.77635683940025e-15	0
```
Scatter explanation (identical for all three):
```tsv
probe	archived_old_minus_corrected	predicted_scatter_difference	residual
1	-5.4736168022248	-5.47361680222447	-3.22408766351145e-13
2	-5.47859738816874	-5.47859738816928	5.41788836017076e-13
3	-5.47939508385321	-5.47939508385359	3.80140363631654e-13
```

All three processes exit0, each prints V61_GATE PASS_NORMALIZATION_REPAIR; aggregate V61_GATE PASS_ALL_REPAIRED_FITS. All three fit.rds bytes identical (SHA256 f7be9577a51ba75fa29198d76e03e4d646fd77cc85ed5eb606eefe8661be09f0); three scientific-draw files distinct. No independent RDS read in continuation. Original v60 input identities and extracted members MATCH as recorded locally, not independently reopened. Source bytes Git SHA1 independently matched pinned remote. No additional execution needed for this narrow gate.
