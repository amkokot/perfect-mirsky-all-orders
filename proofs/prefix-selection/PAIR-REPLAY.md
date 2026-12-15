# Replaying the angular cuts by denominator pair

Use the paired Python and C++ files from one commit. Use Python 3
with assertions, g++ with C++17 and UBSan, and a writable temporary
directory for each worker. The scripts use only the standard library.
The order-25 basename is `odd25`. The order-24 basename is
`odd24`. See [odd blocks](ODD-BLOCKS.txt). The [mathematical supplement](CHAIN-ENERGY.txt)
uses the earlier proofs in this folder. These are research checks.
A numerical search for outliers would answer a different question.

## Single worker

Run `python3 -I -S -B odd25.py` from this folder. The first
chord uses the common analytic argument. The remaining 99 denominator
pairs at order 25, or 89 at 24, represent the angular intervals up
to conjugation. There are (1 + sum of phi(b) over 2<=b<=n)/2
intervals including the first chord. The 1 includes denominator one.

## Split work

Use any fixed part count C from 1 through the pair count. An index
j from 0 to C-1 processes the Python slice `allpairs[j::C]`. For
example the first part of seven is

```sh
python3 -I -S -B odd25.py 0 7
```

Save stdout separately for each part. Each checks both branches
of every scalar row, compiles its own checked kernel and processes
its full slice. A line starting with `receipt ` records one pair,
the hashes of both sources, the terminal pass count, a SHA-256
digest of passing kernel lines and every remaining interval as
`[i,j,T]` for the closed interval [i/T,j/T]. Each check starts
with [0,1] and replaces a failed interval by both children. No
successful interval is silently dropped. The final depth is 11.
Retain stderr and exit status as well. If a part fails, preserve
its evidence and investigate. Do not treat missing output as zero
remaining work.

After all seven complete successfully, use the same source with

```sh
python3 -I -S -B odd25.py join part-{0..6}.log
```

The example uses Bash brace expansion. The join checks a disjoint
and exhaustive list of pairs, identical source hashes, positive
pass counts and empty residual lists. It reruns the scalar guards.
It trusts the workers for the kernel computations. It is an
accounting check, not an independent mathematical audit. Receipt
order in the input does not affect the final digest. Keep separate
runs separate. The submitted reference logs are concatenated as
`odd24-receipts.log` and `odd25-receipts.log`. The corresponding
`join` command can take one such file in place of separate logs. A failed join is never evidence for a full order.

## Coordination

Use the desktop queue for short batches. For any separately authorized
large campaign, group parts inside a single allocation with a bounded
CPU pool and one temporary directory per worker. No GPU is needed.
Avoid job arrays per pair or per interval. Do not submit a duplicate
of an active run. Record claims, the exact commit, order, part count
and any assigned subset on issue 3. Share compact receipts only.
No standing submissions. Everyone may improve this split, the
inequalities or the proof route, with new source pins for changes.
