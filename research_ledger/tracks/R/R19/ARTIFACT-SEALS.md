# R19 private artifact seals — central review, not dispatch
R19-R-sealed-runners.zip 16614 bytes SHA256 65e95c7c1275b8e4876b996b38a29830068b5d57e6cd24f0eef43f6887b07faa (8/8 manifest and CRC verified).
R19-R-receiving-audit.zip 30753 bytes SHA256 56a2cc7902ea8b1ff47e85ce4cc2b0fcf6061509d532f35840ada029b8d5c6b5 (5/5).
Artifact bytes delivered to user as conversation downloads; exact manifests registered here. Container files not transferred into Git as raw bytes. No private data or RDS in these packages; future private postfit output must remain private.
## Runner manifest
```
1bc29029bb4f430d54b50f99dcba858f898e87678bdd8d05926aa35a69026a20  PERFORMANCE-PROTOCOL.md
57cb8b596f77d58136e3586903298401452beb614f61efb54b02008c6db2efdd  README.md
0cbe85dc2874538a36d451fc7aafa874b78b1f087ed9d7b20e7a0a5669ef0885  machinery-test.log
78d6648d81ef7d8eac5307ae2f4f9f03ca59ca72060c916b6983c35ba699a343  postfit.R
2cd8feb180c6dd7b5674d1764be568e43714cbad30704428689dc08be79522c7  run-postfit.py
e91ddeb47960f71ad4fe807a99e665b99b6518a0917262f400ecd6cc62812d14  run-stage-a.py
a13b3e68f774ed507f5d60b57512969e32cd9e8dc4fa05eba9915144a20cbfe7  run-timing.py
bb4d4f531afc5648adf286c0b40f1430faa70195bfdde25bf9d4842b951716f9  test-machinery.py
```
## Audit manifest
```
d232022b1bec4d918be8066a16b817f39049aeb8abfcb46916476b281b14bff9  COVERAGE.md
51a72ed0acd26ce30d41ba9fcaa4fd8fa9530c21f6b9985df8ff3c1ff974c183  HS-inventory.tsv
dcddcba02b04fadb4ed5fa29597214a0e66da16b40e9460dd381c7c4e7a0af47  audit.py
50f267942604d460c4c8a588c75fd0738aafe71413ed9c8aa64e6f53a8f2e446  receiving.json
1520fc2ce276697209378434bd14bfc59773dc7a96dc3a0ec9d73d91b25f6349  skip-registry.tsv
```
## Stage A proposed commands — only after central dispatch
Extract exact runner package fresh; sha256sum -c SHA256SUMS; python3 test-machinery.py. Then python3 run-stage-a.py /absolute/path/to/INLAvaan /absolute/path/to/INLAvaan-R16-rolling-KKNOxF/results /absolute/path/to/R17-full-check-return.zip /absolute/path/to/fresh-stage-a-output --deps /absolute/path/to/existing/dependencies --authorize. Add repeated --deps only for actual verified dependency library paths. Exact candidate acf4e16167af22930f5c1dc557e9c2cfbe89e4eb/tree c5af96ea032be495b7cb747342d1539e70e588e3, CORE9142d88d1e329c09f147187fb42cf8cadb154cc8. Verified all18 source closure blobs in both nontruncated trees. Candidate lock blob460cf2e39e628bd47e2b4f6b1ca1938a460ba207; reporting helper ddae3069e46d8f242e4828ec859229778f516a72, two exact tests0693ae1e58b19ec2da371018b28929dbfb7f5cca/6f9910a0034c6dc145a7cd5b42dd509710b85b6a. Runner verifies exact full-check receipt/56 retained installed hashes, disjoint output, source commit/tree, extracts immutable git archive and verifies lock+test/reporting blobs; hashes source files; records selected dependencies before/after, compiler/R config, fresh tar/package hash, isolated new library, installed hashes, only filter ^(r16-native-sem|r17-native-sem-corrected)$, original reporting RDS/CSV, 3 cases with zero fails/errors/warnings/skips required. Process group timeout handling, terminal failure ZIP; no install to existing libs, not OS-enforced read-only mounts. 6/6 Python machinery tests passed, missing input/unauthorized/manifest/duplicate/traversal/failure archives. R and Quarto unavailable; actual R syntax, dependencies and compiler validation unexecuted, no hosted admission. Stage A native lifecycle tests limited to existing tests; comprehensive ABI/lifecycle remains separate. Return R18-SEM-bridge-targeted-return.zip even if failure. Do not repeat retained full check or proceed Stage B.
## Postfit read-only proposal
python3 run-postfit.py '/absolute/path/to/R14-W1-private-return(1).zip' /absolute/path/to/R17-missing-return.zip /absolute/path/to/INLAvaan-R14-W1-retry-p7jAjn/results /absolute/path/to/fresh-postfit-output --authorize. Default read-only, no inference. Separate central approval for --controlled and fresh output. Exact original fit and after-block RNG hashes, old retained library42 receipts checked. Return R19-postfit-private-return.zip (PRIVATE). No R execution here. No local dispatch by R track.
