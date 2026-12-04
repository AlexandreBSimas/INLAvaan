# R10 R rolling upstream and source-provenance audit — 2026-12-04

Actual GitHub reference resolution independently matched all six launch pins. R9 reference ded3bd2b39c118185f211d1804821479d37289a6; latest upstream bc4dad12291ed365c68eb87179b10eb858a93b1d, five commits ahead, no behind. inlavanilla prior dev 92daf2f6cd113660d3a18e6a7a27136f1d2847e4; dev 01f39370fc4a17f1667f2e3b9b0ca888503f7b19, nine commits ahead. Old release 49599818ad48535996274dca2fe95e3316149c5e; same label v26.12.04 now ab03ddc2f707864e8ef8f1dd99190ca877ada91c. New release vs dev differs DESCRIPTION/NEWS only. The upstream five changed paths and the candidate's 26 changed/added paths relative to R9 upstream were disjoint. On branch track-r-r10 synchronized the exact five upstream blobs at 277839c387131e56718b99cc9bc7ac8f9c20a15d, retaining all 26 integration changes. Re-read recursive trees and independently verified only five paths changed at that checkpoint, every changed blob matches upstream, all trees untruncated. No vendor source edits; exact upstream blob imported with the lock.

| Path | Exact synced blob |
|---|---|
| NEWS.md | 91b5a79ff90afe57cd75a05b6ec634ba341ca373 |
| R/vanilla-progress.R | 26af391f26717b074ed2424303e48bc508aec318 |
| README.md | c165301a017e0bfb5c52181c21f4877c3bc298af |
| inst/inlavanilla.lock | e6289592f1417fd9a30536478010d618e95fde85 |
| man/figures/README-fig-compare-poldem-1.png | 880650b9971c66d1154384c2edd4dbb0248c5c01 |

Only numerical-engine source delta is presentation in vanilla-progress.R: progress_text_width() 44 UTF-8 or 50 ASCII; ANSI-aware display width; timing start column consistent for ordinary stages, a long stage has one separator, narrow console disables padding. emit() retains message/condition class and muffleMessage, cli output connection, warning semantics. Inlavanilla test-interface and test-marginals-option normalize variable padding before time; test-theme adds fit stage alignment and narrow console tests. New README numbers/figure are regenerated documentation, not matched benchmark or posterior evidence. No new computational target, inference algorithm, API or dependency change in upstream delta. Actual theme/behavior acceptance pending. Preserve package-specific themes and scientific conditions.

## Engine lock receipts

At the documentation-transfer checkpoint 56bcfe1a757c933cc7cdeda5aff180d49584561a, fetched each candidate file and computed MD5 over UTF-8 text after CR removal (MD5 implementation checked against empty-string and abc vectors), and compared to exact lock. All 13/13 pass; independent Git tree inspection gave identical blobs in candidate, upstream INLAvaan, exact release and development HEAD.

| File | Git blob | expected = recomputed LF MD5 |
|---|---|---|
| vanilla-control.R | 5c8b75facf7b10b4d0ec2e5cd46fd729c89ff186 | 982d68669da67023c6360328c64fc53d |
| vanilla-core.R | a6945d51b309f8fd23a508722177d1f963f2d60c | 9459c27b5c6b30148d31c575e59e4882 |
| vanilla-diagnostics.R | 36148b40925af2d165ae84ad7a06d95bb9e92781 | 5df1c41ba6ef933c4664ac9b0f84abcc |
| vanilla-laplace.R | a1941fc5d8fe5de2e4db7d9678244e0d0247191e | 7f1a32cdcc1c2c8897c845b7b9f6cd5e |
| vanilla-marginals.R | ac9fc83f02ee1e57149aa94cd6843d7dcc155ee4 | ca160364625200e6b40ae1f29b1d98a8 |
| vanilla-parallel.R | 4735d1d6fb059b01939294927d3a563636effa5f | 879096dde549deb3c3853663bd542154 |
| vanilla-progress.R | 26af391f26717b074ed2424303e48bc508aec318 | bbc983769fb30085f3115497f618363c |
| vanilla-qsnorm-fast.R | b5a4218699f4129d4a5b203d1f53048f241bc7c9 | 163e3bbf5d10e92866b46128852f0dc3 |
| vanilla-sampling.R | 00f3504e8c166892a8f727c70e04be1c048bb160 | 536627f61da1b6829ea9b3d16e8fec2f |
| vanilla-skew-normal.R | 72b05a5bb812eca1485315eefb7d1276a33f1b67 | 612111938fc184f1a2a586dde254a802 |
| vanilla-taylor.R | e6f4aa149b7ed5c05df0b657a4dfd35f1d908b1d | 0132e13036dcc9ce524d674318baf1dd |
| vanilla-utils.R | 62726acecb62946bc06ab0963277be6cd9ba8fad | 59a4d480e0125a08d8493dd9f0d143dc |
| vanilla-vb.R | 6ff2e49458df5b411027ff14628e0a8101139ec0 | 0100fe5e06ad76f231e6270ac2aa7ce9 |

## Native snapshot receipts (8/8)
Candidate snapshot lock, curvature lock and Taylor lock inspected against recursively listed exact core commit trees. All 8 locked candidate Git blobs match the corresponding core blob. No change of native code or lock. Initial snapshot 5ee47f60b7215338f9e7e3d8400505298fbdfa8d: include/inlavaan/core.h d6b51b7fc46cac9c8bb267cdd9148cb6467fa1dd; src/sem/binary_masked_score.cpp b6a83bb16f72516d5268d804ea1e222b8eee3d64; LICENSE.md 175443ce8855883fcbf0122a6bfba12ac4cfb49d; docs/PROVENANCE.md 96bf33fe27ef0678ffaf9db1721129a4f1aed532. Curvature 1176b3c2e264d06e64284b97cb72e131f6a50807: src/inference/dense_newton.hpp f10fcc9d98c6c52fb91bbf2e5a7bceedb39b93f5, src/inference/spd_inverse.hpp 1dc3f8a797a35eb2ea04ecfc4269972956d32ba1. Taylor c3f0776530b5c0f7dd5297315954e52152f5f75a: src/inference/taylor.hpp 821519695f23899b97d16d239864aa0e8ea2d001 and src/inference/taylor_batch.hpp 7574e9bac8da964254e7d2d95ac90e3c2e0dea5b. This is a provenance check of development snapshots, not release-tagged core distribution or runtime validation.

## Actual experiments and limitations
Executed remote Git reference, complete tree delta, namespace declaration sets, engine lock content hashing and snapshot identity comparisons; 77/77 existing upstream test files mapped exactly once, 80 total with three candidate tests, 17 functional groups. The namespace has 83 public declarations in both current upstream and current candidate, 23 upstream-only vs historical and 7 historical-only vs upstream. No R/Rscript/Quarto found in runner and direct network git unavailable. No R fit, new check, regression, rendered HTML or performance run executed; R scripts unexecuted. One initial connector argument error recovered by correct repository_full_name; first hashing batch exceeded connector action limit, repeated candidate text hash batch within limit and passed all 13. Initial new test fixture used wrong Hessian dimensions; source review identified it, corrected at c70af69adfe4d578c1132f6bae1b017463448cf4 to m x m x n with m=2, n=3; no fabricated R test run. Coverage comparator formula-based aggregation replaced with explicit grouping at 31a947d55b3d5b522933f740b0bcd0d46cd97394. The whole new collector and fixtures still require actual host validation. No new numerical thresholds or statistics claimed. R9 local archives not supplied to this track; central owns reconciliation and execution authorization. Historical corr still unavailable. No local task dispatched.
