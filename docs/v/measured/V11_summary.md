<!-- Written by docs/_ext/example_results.py from examples/39_curvature_matrix/results.json; do not edit by hand. -->

| Element | Theory | Meshes | OpenSG, flat element | Flat | Singly curved | Doubly curved |
|---|---|---|---|---|---|---|
| MITC4+ | Reissner-Mindlin | 8, 16, 32 | 3e-16 | **yes**: 1.000 (0.999) | no: 0.898 (0.678) | **yes**: 0.992 (0.972) |
| MITC3+ | Reissner-Mindlin | 8, 16, 32 | 2e-16 | **yes**: 0.997 (0.989) | no: 0.862 (0.650) | **yes**: 0.985 (0.953) |
| MITC9, 9 nodes | Reissner-Mindlin | 4, 8, 16 | 5e-16 | **yes**: 1.000 (1.000) | **yes**: 0.996 (0.885) | **yes**: 0.996 (0.988) |
| MITC9, 8 nodes | Reissner-Mindlin | 4, 8, 16 | 7e-16 | **yes**: 0.999 (0.928) | no: 0.950 (0.675) | **yes**: 0.986 (0.651) |
| Tri6, MITC6 tying | Reissner-Mindlin | 4, 8, 16 | — | **yes**: 0.999 (0.988) | no: 0.846 (0.547) | **yes**: 0.992 (0.979) |
| Tri6, untied | Reissner-Mindlin | 4, 8, 16 | 2e-16 | no: 0.635 (0.256) | no: 0.181 (0.034) | no: 0.117 (0.008) |
| DKT | Kirchhoff-Love | 8, 16, 32 | — | **yes**: 0.999 (0.998) | no: 0.864 (0.676) | **yes**: 0.991 (0.956) |
| DKQ | Kirchhoff-Love | 8, 16, 32 | — | **yes**: 1.000 (1.001) | **yes**: 1.010 (0.864) | **yes**: 1.007 (1.007) |
| Isogeometric KL, p = 3 | Kirchhoff-Love | 8, 16, 32 spans | — | **yes**: 1.000 (1.000) | **yes**: 0.986 (0.895) | **yes**: 1.000 (0.991) |
| Isogeometric RM, p = 3 | Reissner-Mindlin | 8, 16, 32 spans | — | **yes**: 1.000 (1.000) | **yes**: 1.006 (0.965) | **yes**: 0.999 (0.998) |
