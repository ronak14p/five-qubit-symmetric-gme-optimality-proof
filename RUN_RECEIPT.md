# Exact replay receipt

December 13, 2026 · Python 3.14.8 · standard library only

Both programs completed with exit status 0. Each verified 296,843 product witnesses and 326 local leaves across the four charts and rejected 16 negative controls. The two runs check the same proof objects. Counts are per verifier.

The two Python files, constants and decoded certificate streams match the source byte for byte. Charts 3 and 4 were recompressed with gzip level 6 to avoid incidental binary matches in the distribution scan. The runs below used the distributed files. [SHA256SUMS.txt](SHA256SUMS.txt) covers every distributed file except the manifest itself.

The PDF was typeset with KaTeX 0.16.11 and Chromium. All eight US Letter pages were rasterized at 130 dpi for inspection. Text extraction showed no raw TeX or KaTeX errors. The LaTeX file is a parallel source edition.

## Primary replay

`python3 -B verify_primary.py` exited 0.

```text
chart 2 splits disk local linear witnesses 382 25 0 358 1574
chart 3 splits disk local linear witnesses 64449 88 254 64108 244534
chart 4 splits disk local linear witnesses 13418 27 72 13320 46040
chart 5 splits disk local linear witnesses 1166 42 0 1125 4695
rejected changed x
rejected changed b
rejected changed M
rejected changed xi
rejected changed quartic
rejected changed overlap
rejected changed amplitude
rejected changed binomial
rejected changed radius
rejected changed chart
rejected wrong local chart
rejected oversize local box
rejected negative weight
rejected missing witness
rejected null phase
rejected false separation
PASS primary 0.29889922303584485766091555863240524202936985688488550103045490553798645 0.83731760817753924882681092291899257079791759794382594899999898792982002
logarithm enclosure passed
polarized contact identity passed
```

## Independent replay

`python3 -B verify_independent.py` exited 0.

```text
chart 2 nodes, witnesses, local, disk 765 1574 0 25
chart 4 nodes, witnesses, local, disk 26837 46040 72 27
chart 5 nodes, witnesses, local, disk 2333 4695 0 42
chart 3 nodes, witnesses, local, disk 128899 244534 254 88
rejected altered x
rejected altered b
rejected altered M
rejected altered xi
rejected altered quartic
rejected altered overlap
rejected altered amplitude
rejected altered binomial
rejected altered radius
rejected altered chart
rejected near on chart 5
rejected far from side
rejected unweighted
rejected short row
rejected pole
rejected invalid cut
PASS independent 0.29889922303584485766091555863240524202936985688488550103045490553798645 0.83731760817753924882681092291899257079791759794382594899999898792982002
logarithm enclosure passed
interpolated quadratic contact identity passed
```
