# Exact verification

Run the following from the repository root with Python 3.10 or later. Keep assertions enabled by omitting -O and -OO. The finite angular checkers use g++ with C++17 support. They create temporary build files and remove them on completion.

## Source identities and sector assignment

    python3 -I -S -B tools/verify.py inventory
    python3 -I -S -B tools/verify.py geometry
    python3 -I -S -B tools/verify.py index

The inventory checks every proof file against PROVENANCE.json. Geometry checks the facing polygon lines through order 32. The source index checks the complete finite assignment and its receipt identities.

The original index reads two files through Git. The packaged entry point supplies those exact files from the frozen prefix-selection snapshot, retaining their original hash checks and all incidence calculations. It requires no access to the original research repository.

## Fourier and upper-order checks

    python3 -I -S -B tools/verify.py fourier
    python3 -I -S -B tools/verify.py upper
    python3 -I -S -B tools/verify.py bridge

The Fourier command checks the 35 selected sectors, 3,483 retained rows and 354,300 strict comparisons, together with the matching and auxiliary Fourier inequalities.

The upper command checks the 9,854 groups from 90 through 191 and the 29 parameter boxes covering the unbounded range from 192.

The bridge command runs the half-turn forward bounds for orders 40 through 89 and prints the 781 residual triples. Its residual output has SHA-256 3dfd4194c5b9be21423cfde38449a1b3e3fb62301246a0cc250fcfbd96d4db9f.

## Finite angular checks

    python3 -I -S -B tools/verify.py selection
    python3 -I -S -B tools/verify.py chord
    python3 -I -S -B tools/verify.py legacy-cuts

Selection runs the 79 retained groups at their successful settings. Chord runs the 459-group source roster containing the 253 groups used here. Legacy cuts applies the original finite kernel to the 781 residual groups selected by the bridge.

These commands perform the full native calculations and can take substantially longer than the source index. Individual cases and independent shards are available.

    python3 -I -S -B tools/verify.py selection --one 27 14 15
    python3 -I -S -B tools/verify.py chord --one 29 2 29
    python3 -I -S -B tools/verify.py legacy-cuts --shard 0 24

The legacy-cuts entry point keeps the original guard and source-hash-checked C++ build. It checks the complete residual roster before applying the requested shard.

## Earlier small-order arguments

The manuscript's finite-source appendix names the exact proofs and settings at orders 12 through 25, including tests before a third polygon side appears. Those files are in proofs/small-orders. Each named proof contains its derivation and full commands.

The entry points for orders 23 through 25 are turn23.py, odd24.py and odd25.py in that directory. Run their commands with the corresponding local C++ sources and settings specified in their proof notes.

## Frozen source revisions

| Directory | Original revision |
| --- | --- |
| proofs/winner-prices | e18245e9bfcfe8d57a1a4d3faf4d7a2f26150405 |
| proofs/prefix-selection | 0bdcfc0953a61464d492d0b83e1157a2e6f17018 |
| proofs/small-orders | 32f9b506b534d22be28de7f23408995024ceec11 |

The manuscript links to files at release tag submission-draft-v1. Per-file identities and original paths are recorded in PROVENANCE.json.
