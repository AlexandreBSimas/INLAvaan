# R21 exact source proposal seals — NOT local dispatch
Stage B bcc66390222340ff0d4f8a776fac37b5e14e72becee126ce73a1624c818e2b5a size14011 8/8 CRC.
```
6103dc928aec726422f4652e5057cbf8ef572892ac89622fd65a16d9f917a16e  README.md
aaf04fb6f2b960efa854d89b4ade2384c3198336d0e953a6cf85b23213272425  audit-descriptor.py
906e2b1da9a67982763b3e943185be74a97fb103a4f5a747d039a34e3cbea39e  descriptor-audit.log
60ba5973b6e7c8b100a275e48fdddfeda0e60f21a7ecdff7359986112426f4f8  run-reference.py
2fe87d6b5cb08d421d4c4025c2a0fdc64fe8a82f3e270725ac958884fe79bb59  shared.py
b00de9f41ceca7a3061e5bb7c1ae97f2cee3cd7a2c4efa1aae24d0b06d3daa43  stage-b-machinery.log
fb98544d472bbef22ed537c4f23dad3888006f34067f51d1bc6a5ac6b2cd3cfe  stage-b.R
536353bfaf88e4475fe3d94d9b91bcff381bca06c841b3f8eefe15aff8125a5e  test-machinery.py
```
Mediation cfbf21ef751470cbad39927b88a23ae1629f57d16d40f054028c91f93de57667 size12577 6/6 CRC.
```
1930d099351e21bfc3f57ffcfbbc2b410d2390061405af1f2ed6242e3747bd50  README.md
350ace529b86270a919eedd8d18ed1d64c8c2834820d2fd74e826117b188d2c6  mediation-machinery.log
455a22c2daf6de3cee4031f7b17c58a62c2d5ca9413bf17f22dfe64b6b305c68  mediation.R
60ba5973b6e7c8b100a275e48fdddfeda0e60f21a7ecdff7359986112426f4f8  run-reference.py
2fe87d6b5cb08d421d4c4025c2a0fdc64fe8a82f3e270725ac958884fe79bb59  shared.py
536353bfaf88e4475fe3d94d9b91bcff381bca06c841b3f8eefe15aff8125a5e  test-machinery.py
```
Other W1 descriptors 0bd01837fb49286c137b06581348d75f6da3bf32fa68b20616085a578ab6a979 size9444 5/5 CRC.
```
522841d1e8bf487c04e13cd2eeccc7decc651d445a54da23407a9162484bfcf3  README.md
687f22c3a8a3ef086729198ac80e356c10d3abd5833558e22c9cc87f77a68f68  other-descriptor-audit.log
662d28ddcff39b0a5108ff73e4cf25e982976717e6f930cdd202e26dedd51d31  prepare-other-w1.py
60ba5973b6e7c8b100a275e48fdddfeda0e60f21a7ecdff7359986112426f4f8  run-reference.py
2fe87d6b5cb08d421d4c4025c2a0fdc64fe8a82f3e270725ac958884fe79bb59  shared.py
```
After separate authorization and exact archive SHA/manifest verification, fresh extraction. Use SHA-discovered W1 (01d56d845c4c0c5e2c0f267870cf2c77ee6758e5bb2aecde8a7f3e1537969aa2), STAGE (564d18ff813451dc89885e0a970ca6fb2c31269aac7c62f4a2c4a1aa42a49902), READONLY(b8a31c8c7472474bcba93262218453d1b8722c6564ace0b7b5e0070ddca8c779); do not choose by filename only. Proposed Stage B: python3 -B test-machinery.py stage-b "$W1"; WORK="$(mktemp -d "$HOME/Downloads/INLAvaan-R21-stage-B-XXXXXX")"; python3 -B run-reference.py stage-b "$W1" "$STAGE" "$HOME/Downloads/INLAvaan-R20-stage-A-jHFbIu/results" "$WORK/results" --authorize. Proposed mediation: python3 -B test-machinery.py mediation "$W1"; WORK="$(mktemp -d "$HOME/Downloads/INLAvaan-R21-mediation-XXXXXX")"; python3 -B run-reference.py mediation "$W1" "$READONLY" "$HOME/Downloads/INLAvaan-R14-W1-retry-p7jAjn/results" "$WORK/results" --authorize. Return respective R21-stage-b-private-return.zip or R21-mediation-private-return.zip, including failures. No automatic retry. Both proposals are unparsed/unexecuted in R; hosted machinery4/4 each, actual descriptor reconstruction and independent arithmetic scoped only. Other W1 descriptor code is source-only, not dispatch.