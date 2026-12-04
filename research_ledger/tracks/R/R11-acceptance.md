# R11 targeted behavioral acceptance — central decision + independent receipt

Exact tested commit 71b6bd8974586a92bd75da6748f32ad0e173b353 (NOT the later docs HEAD 450fbd4582f5b77c373a60bbf1ace151ab9c2837). Both original uploads directly read and SHA-256 checked by R12 receiver. ZIP 7a049da0b38d3034944880b5d225f33b1bcf4f779cc77405d8ef87fdb09cf4ff; recovered CSV 01c975fd643764c6106021f7648fa5d02b66344fbaf14f94f2d76276c548af68. CRC and 10/10 exact manifest member hashes passed; recovered CSV 21 unique (file,test) cases, no missing values, 127 assertions, 0 failed/errors/warnings/skips, six file totals independently matched original targeted.log. Original status.json codes R-version=0, build=0, install=0, targeted=1, targeted_completed_without_reported_failure=false. Original failure "unimplemented type 'list' in 'EncodeElement'" after complete RDS save; preserve failure and original result bytes, do not rewrite. Recovered CSV separate. Full RDS was not deserialized here (R absent); original RDS hash verified and central read-only recovery accepted. Archive source tar hash 2d54f3549b4cd6acdc2e87b14e166b3bafc914ec2ddfdfd67e952877a2e86bc3; built tarball b29fc088fbbf8172f93430dfe1c9404ae0abd06742df8bc32edf247df8edbddf. Host R 4.6.2, Ubuntu 26.04.1 x86_64, INLAvaan 0.4.2, lavaan 0.7-3.

| file | assertions |
|---|---:|
| interface | 4 |
| method-loglik | 23 |
| r10-progress | 13 |
| r10-route | 17 |
| r10-serialization | 18 |
| r11-target | 52 |

Accepted closed: targeted behavioral and reporting recovery at exact source only. Actual R11 native initialization and curvature, tested API and fallback/refusal, Taylor routing, serialization and public-interface cases. No broad posterior accuracy, full native replacement, full R CMD check, portability, release or performance claim. Do not rerun unchanged accepted tests. R12 new ABI/utility sources require separate validation. Original binary archive remains the separate user attachment; committed receipt and original manifest are not substitute RDS. No copying of host user paths from logs.


Byte-identical repository copies of original status.json, original manifest and separate recovered CSV are retained beside this receipt. Their independently calculated Git blob IDs are 0aca4bf66a638ef50fb65d7af0ead8d3856ec1be, 4146bcff70f876c45ad6d6234dc4444ac4aa2069 and 67689af07618f50e7643071644f356c91c58a3dc, respectively.
