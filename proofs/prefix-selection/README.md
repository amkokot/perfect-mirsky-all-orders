The [shared path penalty](SHARED-ARC.txt) removes 11 candidate graphs and localizes 70 more. Run [overlap1220.py](overlap1220.py) and [clip1220.py](clip1220.py) beside fan1217.py and map1215.py. Section 3 explains why the remaining 67 endpoint graphs require additional information.

[Column budget](SWITCH-COLUMN.txt) combines angular distortion and assignment losses at the switch. conflict1219.py checks the 95/53 split.

[Forced Farey switch](FAREY-SWITCH.txt) uses ORDERED-SWITCH to give a short list of graphs on the two cycles for every remaining direct task. Run fan1217.py to regenerate the list.

[Ordered support maps](ORDERED-SWITCH.txt) supplies a candidate generalization when multiple winning cycles are possible. No coverage change.

[Cyclic prices](CYCLIC-PRICES.txt) supersedes DIRECTED-ONE-EXIT for both complete sectors. Start here for the shorter proof and exact data.

[Order 12 between first roots](SIX-SEVEN-12.txt) applies the directed cycle argument with H=12. See map1215.py.

[Three normal lists](THREE-NORMALS-13.txt) closes (7,8) at order 13 on the candidate route. Uses DIRECTED-ONE-EXIT and the 13-gon directly.

[Directed cycle and one exit](DIRECTED-ONE-EXIT.txt) gives the individual constraints and the fraction-free verifier for four sectors.

[Odd cycle cross-test](ODD-CROSS-TEST.txt) gives the common-vector proof and exact assertions for orders 10 and 12.

[First roots](FIRST-ROOT-RATIOS.txt) supplies the eight-rank profile for (7,8) directly, and four new lower-order candidates. See map1204.py for current counts.

[Common angles](COMMON-ANGLES.txt) gives an explicit example surviving all directed ratios and independent phases, then excludes its neighborhood by the convex-order inequalities.

[Order 12](DIRECT-12.txt) gives the (3,10) and (4,9) candidates. See map1197.py for the amended work list. The replay script checks exact source hashes before running the solvers.

[Independent rephasing](REPHASING-BARRIER.txt) gives an exact limitation on single-draw radial bounds and a general directed-cycle ratio that goes beyond them.

[Five large marks](FIVE-SUPPORT.txt) propagates invariant supports forward and backward. [Order nine](FIVE-NINE-9.txt) gives the (5,9) candidate and two partial checks. See map1181.py for the amended counts.

[Four shorter profiles](FOUR-SHORTER.txt) supplies two more sector candidates each at 11 and 12 and a partial check at 13. See map1175.py for the amended lists.

[Direct work](DIRECT-WORK.txt) counts 28 remaining tasks in this grouping, with a separate breakdown for lower-only results.

[One missing row](ONE-MISSING.txt) gives five more dimension-independent profiles and shortens the four fifth-root estimates. Both the compressed and full checks passed.

[Select a five-cycle](PREFIX-FIFTH.txt) gives an order-independent test for four sectors, with a pure rational verifier.

[Shorter profiles](SHORTER-PROFILES.txt) completes (7,9) at orders 9 and 10 and (5,9) at order 10 and records the remaining two rectangles within the order-13 (7,9) profile.

[Broken paths](BROKEN-PATHS.txt) allows different directions on individual active rows. The seven-vertex application supersedes the earlier .765 threshold.

[Return prices](RETURN-PRICES.txt) gives the new global eighth-rank floor with the certified LP proof and a general sufficient test for reaching past it.

[Log-return bound](LOG-RETURN.txt) strengthens the seven-vertex floor from .891 to .932 in (7,9), with a short rational check.

[One-step ordering](FORCED-ORDERING.txt) and [seven matchings](SEVEN-PATTERNS.txt) strengthen two separate profiles. Replay `python3 -I -B seven1110.py seven1107.json` after the fixed factor check.

[Fixed factors](FIXED-FACTORS.txt) gives the radius vertex theorem and a stronger (3,11) floor. Run `python3 -I -B flat1094.py flat1091.json`.

[FIVE-PROFILES-13](FIVE-PROFILES-13.txt) collects the five open implications and 2803 conditional leaf checks. The case count stays at 23/28.

[ORDER-14](ORDER-14.txt) completes 31/31 using [FINAL-BLOCK](FINAL-BLOCK.txt) and gives the transfer to 13. [check1069.py](check1069.py) checks the indexed pass records and chamber pins, separately from replay. The remaining order-13 frontier consists of five profiles.

[SEVEN-TEN-13](SEVEN-TEN-13.txt) completes the low-tail profile of (7,10). [SHIFT-BEFORE-SORTING](SHIFT-BEFORE-SORTING.txt) gives the common shift argument, including a proper-prefix gap .475 at height 11 and floor .710 with specified earlier floors.

[THREE-SEVENS-13](THREE-SEVENS-13.txt) gives three complete direct sectors independent of order 14 and partial coverage of a fourth. [FINAL-BLOCK](FINAL-BLOCK.txt) derives two last-row inequalities and a general prefix version for addition to rank prices.

NEGATIVE-14.txt applies TWO-TAIL-FLUX at (2,13) with 624 angular leaves and 16 profile tests. Count 30/31 at 14 pending review.

TWO-TAIL-FLUX.txt connects the last two rows to angular bounds, with three local price verifiers. No full coverage claim for the new profiles.

SEVEN-EIGHT-14.txt adds (7,8), reaching 29/31 at 14. See CONSECUTIVE-DROPS for earlier sectors.

**Order 14, 28/31.** [Consecutive drops](CONSECUTIVE-DROPS.txt) checks (4,11). Review pending.

**Order 14, 27/31.** [Both exact normals](BOTH-NORMALS.txt) checks (3,14). Review pending.

**Order 14, 26/31.** [Gap bounds as global constraints](GAP-SLOPE.txt) completes the four new denominator-five chambers with two more angular covers and 18 profiles. Review pending.

**Order 14, 24/31.** [Two further covers](FIVE-THIRTEEN-FOURTEEN.txt) with angular receipts and six profile checks. Review pending.

[ORDER-15](ORDER-15.txt) assembles the coverage of all 35 noninitial chambers at order 15 and the descent to 14. Use check869.py for the record audit and the cited programs for proof replay.

[WEIGHTED-INTERPOLATION](WEIGHTED-INTERPOLATION.txt) refines the shared budget at a common interpolating direction, with proper-prefix prices and a uniform full-height theorem.

[EIGHT-ELEVEN-15](EIGHT-ELEVEN-15.txt) gives the transferable (8,11) proof. At order 15 only (7,9) remains at this checkpoint.

[ALTERNATING-PRICES](ALTERNATING-PRICES.txt) gives the weighted extension of CYCLE-PRICE and an order-14 application. One remaining range of (7,9) at 15 was open at this checkpoint.

[EIGHT-NINE-15](EIGHT-NINE-15.txt) records (8,9) including a separate proof for the padded lower orders.

[PROFILE-CLAUSES](PROFILE-CLAUSES.txt) records the remaining profile assumptions at (7,9) and (8,9), an extension to prices outside the normal cone and an exact pruning rule.

[FIVE-COVERS](FIVE-COVERS.txt) records five complete angular checks at order 15 including both cases at denominator four and a new rank-price bound at denominator five.

[ORDER-16](ORDER-16.txt) gives the full order-16 accounting and the last (7,10) checks. See [THREE-COVERS](THREE-COVERS.txt) for the first two direct chambers at 15.

See [THREE-COVERS](THREE-COVERS.txt) for (6,11) at order 16 and two direct checks at 15. [COSINE-PRICES](COSINE-PRICES.txt) gives the common tilt refinement and new replay targets.

See [THREE-16](THREE-16.txt) for (3,14), the 37th chamber at order 16. Use check741.py for the coverage ledger. [ROTATED-VERTICES](ROTATED-VERTICES.txt) gives the smaller-order geometry and adaptive tests.

## Short hulls and relative gaps

[RELATIVE-EXIT](RELATIVE-EXIT.txt) gives the height-eight trial and the (7,10) coverage after step563. Audit the latter with `python3 -I -B check691.py` and replay STEP-TILT for the proof.

## Competing assignments and common angles

See [the winning-mode argument](COMPETING-ASSIGNMENTS.txt) and [the new replay targets](FOUR-CUT-TESTS.txt). Use the stated radius hypotheses. No additional full-order claim in this update.

[COUPLED-LIFTS](COUPLED-LIFTS.txt) and [ONE-DELETION](ONE-DELETION.txt) give the proof and replay instructions for lifts616 and delete594. The tables are checked separately from the panel runs. Keep 36/39 at 16 until the full receipts are available.

See [NESTED-ANGLES](NESTED-ANGLES.txt) and [LAST-PAIR](LAST-PAIR.txt) for three545. Audit with check574.py. [VERTEX-LOSS](VERTEX-LOSS.txt), [DROPS](DROPS.txt) and [STEP-TILT](STEP-TILT.txt) give the additional arguments for slope559, turn573 and step563. The last three drivers have no coverage credit at this checkpoint. For slope559 and turn573 run the driver as for three545 with 18 and 15 parts respectively.

Start with [ORDER-17](ORDER-17.txt) for the chamber sum and a correction to descent of (9,10). [FIVE-16](FIVE-16.txt) adds (5,12) at 16 and 15.

See [TWO-16](TWO-16.txt) for (4,13) and (8,9), including the exact diagonal and angular cone checks.

[RANK-PRICES](RANK-PRICES.txt) closes the order-17 (9,10) chamber with a shorter interval driver. Use guard484.py and guard462.py, then direct486.py. The independent middle429 update leaves 55 panels for (9,11).

Read [ANGLE-EXIT](ANGLE-EXIT.txt) and [FORCED-PROFILE](FORCED-PROFILE.txt) for the next partial steps at 17. Start with check441.py for the coverage ledger and guard438.py for the conditional exclusion.

[WINNING-MODE](WINNING-MODE.txt) gives the two projections and the proof of (2,15) at 16. Use check415.py to verify receipt coverage. The other below395 shards give first-pass residuals.

[MISSING-MASS](MISSING-MASS.txt) gives the resolvent feedback and contracting first-exit proof at (7,11) and (9,13), bringing order 17 to 45/47. Run check384.py for the combined receipts.

See [ROW-RESOLVENT](ROW-RESOLVENT.txt) for short-tail inverse estimates and the four remaining order-17 chamber ranges.

See [ARC-SCORE](ARC-SCORE.txt) for (2,17) and (3,16), including the coupled path estimate.

See [SEVEN-17](SEVEN-17.txt) for seven new order-17 checks and their dependencies.

Start at [ORDER-18](ORDER-18.txt) for the final order-18 replay and the two-price prefix argument. Research proof for checking.

[PARTIAL-SUMS](PARTIAL-SUMS.txt) gives the sorted partial-sum bound, two-coordinate resolvent estimate and the sixth completed direct chamber at 18. Section 5 identifies the partial replays.

[TAIL-CYCLES](TAIL-CYCLES.txt) gives a lower bound on exit counts and five of the eight new chambers at order 18. See section 5 for exact shard and partial receipt scope.

Latest update · [ORDER-19](ORDER-19.txt) maps the complete proof candidate at order 19. The last chamber uses a shared variance bound for the hull support and the return deficit.

Latest update · [COMPATIBILITY](COMPATIBILITY.txt) adds (10,11) at 11 through 19. The test removes candidate partitions that have no partner at a different price on the same squared-radius profile.

[FIRST-EXIT](FIRST-EXIT.txt) uses the uniform column sums during a powered return. This completes (3,17) in order 19.

[JOINT-CHARGE](JOINT-CHARGE.txt) adds three complete chambers at 19. [SECOND-SCORE](SECOND-SCORE.txt) shows how a second phase score can constrain the original permutation even after using a comparison cycle.

[ODD-19](ODD-19.txt) adds the odd-cycle mass test and three complete chambers at 19, with explicit partial residuals for two more.

[INTERPOLATION](INTERPOLATION.txt) proves the uniform .82 inclusion and gives proper-prefix tests. [MIXED-19](MIXED-19.txt) has five applications and a partial sixth. See the nonzero exit convention.

[ORDER-20](ORDER-20.txt) covers the last chamber and gives the full dependency map. [PROFILE-CHORD](PROFILE-CHORD.txt) gives the other new chamber. Replay both the price and the interval checks in each note.

[PREFIX-CYCLE](PREFIX-CYCLE.txt) adds (3,20) at order 20. Replay both price81.py with bridge51.py and prefix81.py with prefix81.cpp. Include section 3 with TWO-WINNERS and MULTIPLE-STRIDE for the normalization check.

[THREE-PRICES](THREE-PRICES.txt) adds (10,11) at order 20. Replay both pair74.py and dual74.py with dual74.cpp.

[FLOW-20](FLOW-20.txt) adds (8,13) through order 20 by CUT-PATH at the maximal multiple. Replay with flow57.py and flow57.cpp.

[MULTIPLE-STRIDE](MULTIPLE-STRIDE.txt) · Six complete chambers at 20, each descending through its larger denominator. Replay bridge51.py and multi51.py.

[TWO-WINNERS](TWO-WINNERS.txt) · Joint angular test for the two adjacent windings using connectedness, simultaneous prices and a single sorted list. Exact replay via two_winners.py.

[ORDER-21](ORDER-21.txt) finishes the last interval using simultaneous angular prices and verified positive definite diagonal bounds. It gives the replay commands and proof dependency map for the order-21 claim.

[CYCLE-PRICE](CYCLE-PRICE.txt) gives a prescribed-cycle comparison on each indecomposable block for the score with arbitrary row phases and moduli a_i. Run cycle_price.py for the application on (11,12) at order 21. This is a restriction on witness profiles.

[NESTED](NESTED.txt) applies an inner weight drop and the directed two-stride estimate to finish (2,21) at 21. Run nested36.py with nested36.cpp for the last 222 panels after HALF-TURN. All ten shards passed.

[Half-turn argument](HALF-TURN.txt) improves the negative sector at order 21. Read the partial-replay convention. No additional whole chamber claimed.

[From a nearly sharp return to a one-step bound](HULL-RETURN.txt) completes (11,13). For the partial path13 run copy `path17.cpp` to `path13.cpp`. The final hull29 run certifies the remaining 52 panels.

[A path of preserved cuts](CUT-PATH.txt) completes two more order-21 chambers in conjunction with [BANDS](BANDS.txt). Read section 6 for the sharper one-exit inequality. Full replay `python3 -I -S -B path17.py` covers the 103 missing panels of those pairs.

[Five bands at 21](BANDS.txt) records exactly which parts of the five open chambers are paid by the endpoint test combined with the prior packet. Each shard intentionally fails its final completeness assertion.

[Local grid comparisons](LOCAL-GRID.txt) sharpen the single-draw case using the direction of each price comparison. Run `python3 -I -S -B local_grid.py`. A proper prefix requires both gap conditions.

[Two forced windings](BOTH-WINDINGS.txt) is an analytic route to the assignment test. It needs no exact-height guard tables. A proper prefix requires the additional gap in the theorem.

[Endpoint theorem](ANGULAR-BOX.txt) gives an exact reduction for each box of radii, independent of the scalar guards. No uniform cover of the remaining orders follows yet.

**Why price selection matters.** [The crossing obstruction](CROSSINGS.txt) applies in open neighborhoods of three true order-21 boundary points, even with centering and distinct positive radii. Run `python3 -I -S -B crossings.py` to check the brackets independently of the stopped-cut kernels.

**A general certificate.** [The path theorem](BITONIC.txt) and `python3 -I -S -B bitonic.py` use a two-arm recurrence on blocks and a shortest path over their endpoints. Read the radius hypotheses. The independent [order 20 checks](TWENTY.txt) count only 46 inherited intervals and two new ones.

**21, partial.** [Partial assignments, two gaps and replays](PARTIAL-ASSIGNMENT.txt) cover ten new pairs in 1,063 terminal pieces. The five remaining intervals preclude any conclusion for order 21 from this packet.

**22** · [Backward inequality and final receipts](BACKWARD.txt) complete the order alongside [descent](DESCENT.txt) and [rotation](ROTATION.txt). All ten fresh intervals used 1,503 terminal pieces in total.

[Sorting](SORTED.txt) and [assignment prices](ASSIGNMENT.txt) give a sufficient test for the whole polygon from a single block. See [ROTATION](ROTATION.txt) for the independent scalar refinement and the replay for (8,15) through (11,12) at order 22. Use `python3 -I -S -B stride22.py`. The two earlier direct intervals still use two22.py.

**Order 23 and partial order 22.** Read [TWO-POINT](TWO-POINT.txt) with the two analytic notes below, then [DESCENT](DESCENT.txt). The full replays are `python3 -I -S -B turn23.py` and `python3 -I -S -B two22.py`. The latter covers only (6,17) and (7,16). The compact receipts allow a separate census check.

[Sharp phase inequality](HALF-PLANE.txt) and [one winding](ONE-WINDING.txt) are separate analytic improvements. They require no replay of the earlier orders. Order 23 is still under study.

[Orders 24 and 25](CHAIN-ENERGY.txt) add the [odd-block projection argument](ODD-BLOCKS.txt) and a stochastic hull-dimension test to the prior proofs. Use the [split or serial replay](PAIR-REPLAY.md) with odd24 and odd25. Earlier orders 27 and 28 require the orientation correction below.

[26](LAST-ANCHOR.txt) uses the angular cost on the rest of the block and carries an earlier cut into the last small-radius test. Run `python3 -I -B last_anchor.py` with its paired C++ file. Provisional direct PM range 26–254.

**Correction for 27 and 28.** Use the current kernels. Earlier receipts at b3758459 and d5c4e753 are superseded. Both orders pass with the orbit and the derivative bound in the same orientation. The [orientation convention](HULL-COUNT.txt) applies in both proofs.

**27** [Average orbit cost, radial variation, two-block shifts and replay](ORBIT-BUDGET.txt) extends HULL-COUNT. Run `python3 -I -S -B orbit_budget.py` with g++ to replay the order. Ordinary PM candidate pending independent review.

**28** [Hull size, orbit points and replay receipt](HULL-COUNT.txt) extends JOINT-FLUX. Run `python3 -I -S -B hull_count.py` with g++ to replay the order. Ordinary PM candidate pending independent review.

**29** [Joint flux bound, relative radii and replay receipt](JOINT-FLUX.txt) extends SUCCESSIVE. Run `python3 -I -S -B joint_flux.py` with g++ to replay the order from scratch. Ordinary PM candidate pending independent review.

**30–31** · [SUCCESSIVE](SUCCESSIVE.txt) uses the proper version of TWO-BLOCKS. Run `python3 -I -S -B successive.py`. Independent review requested.

**33 and 32** · Read [INTERVAL-PRICE](INTERVAL-PRICE.txt) after BLOCK-TILT, then [TWO-BLOCKS](TWO-BLOCKS.txt). Use `python3 -I -S -B interval_price.py` and `python3 -I -S -B two_blocks.py`. Each proof has its own receipt. Independent review requested.

**34** · [Separate block shifts](BLOCK-TILT.txt) after REFERENCE-CUT. Run `python3 -I -S -B block_tilt.py`. The two-endpoint test in §2 comes from the common price identity (1). See the exact replay receipt in the note. Independent review requested.

**35–39** — [REFERENCE-CUT](REFERENCE-CUT.txt) follows PROFILES. Replay `python3 -I -S -B reference_cut.py` with `reference_cut.cpp` beside it. Only the complete corrected receipt is proposed for review.

**40–44** — [PROFILES](PROFILES.txt) follows FLUX with conditional floor joins, extremal profiles, and a projected logarithm estimate. Replay `python3 -I -S -B profile_join.py` with `profile_join.cpp` beside it. Corrected receipt included. Review pending.

**Orders 45–49.** [FLUX.txt](FLUX.txt) gives the consecutive-cut inequality, propagation from a large gap, two independent block tilts, and refinements of the physical estimates. Run `python3 -I -S -B flux.py` with g++ on PATH. The direct ordinary PM candidate now spans 45–254 pending independent review.

**Orders 50–59.** [JOINT.txt](JOINT.txt) adds two angular supporting lines, an adaptive tilt with a strict margin, and an unconditional two-gap inequality. Run `python3 -I -S -B joint.py` with g++ available. This extends the direct ordinary PM proof candidate to 50–254 pending independent review. Use PARTITION and dependencies including corrected PROOF section 4.

**Current direct range for review, 60–254.** The [60–69 proof and corrected receipt](PARTITION.txt) allow arbitrary earlier ranks in the extended tilt. Replay with `python3 -I -S -B partition.py` and g++ on PATH. The guard checks both minimum-radius ranges.

**Current direct range for review, 70–254.** The [70–79 proof and receipt](WEIGHTED.txt) extend the coupled calculation with a weighted angular inequality. Replay using `python3 -I -S -B weighted.py` with g++ on PATH.

**Current direct range for review, 80–254.** The [80–99 proof and receipt](COUPLED.txt) use the shifted pair result and the corrected reciprocal tilt in [PROOF section 4](PROOF.txt). Replay with `python3 -I -S -B coupled.py` and g++ on PATH. Use the corrected proof also with the earlier verifiers.

**New block for independent review.** [Shifted pair proof for 100–149](SHIFT.txt) extends the direct calculation to 155 orders, 100 through 254. Run `python3 -I -S -B shift.py` with g++ available. It checks the rational guards and compiles [shift.cpp](shift.cpp). All lower-order claims here concern ordinary PM.

**Update. The [extension to 150-159](EXTENSION.md) brings the direct block to 105 orders, 150 through 254.** The proof below describes the original 95-order block. Both parts await independent review.

# Perfect–Mirsky at orders 160 through 254

**Research result for independent review, 11 December 2026.** The claim is that the eigenvalue region of real doubly stochastic matrices of each of these 95 orders is exactly the union of the filled regular root polygons through that order. Every boundary point then has a two-permutation witness in the same order. Combining with the existing repo results from 255 through 449 and the cited preprint from 450 gives a proposed cutoff of 160. The present computation is independent of those higher-order conclusions.

## What changed

One radial cut can be cheap to preserve. Many nearby cuts cannot be cheap independently. Track the angular loss of the same eigenvector as the cut grows. A walk stopped at the first exit relates this loss to the angular gaps of the marks. A single increasing variable then controls all the cut prices. When the complement is short, its frequencies give a further constraint. For the larger denominators, a simpler comparison uses the conditional mean of a permutation on one or two intervening labels. The last twenty difficult groups in that calculation all had consecutive parent denominators.

## Proof map

1. [Geometry and stopped returns](PROOF.txt) proves the low-denominator argument and defines the common bounds.
2. [Physical prefix proof](PREFIX.txt) gives the analytic local implication and its sources. In particular it uses a shorter winding-cycle test and combines two disjoint energy terms. The rational checker verifies the scalar hypotheses.
3. [Other denominators](UPPER.txt) gives the second calculation, including the argument that one maximum-order check covers all eligible smaller orders with the same two parents and the same largest multiple.
4. [Two unequal rings](RINGS.md) is a separate observation for the low-order Fourier obstruction. It is not a premise of the order proof.

The first chord is analytic. The low part has 6,745 complete chambers and 77,582 accepted closed intervals. The high part has 625,681 order/chamber incidences grouped into 21,575 simultaneous checks with 36,259 accepted intervals. Including first chords gives 632,521 representatives, each paired with its conjugate. No angular samples or numerical eigenvalues certify these assertions.

## Small replay

From this directory use Python 3.12 and a compiler with signed 128-bit integer support. The following path uses only Python's standard library. Choose unused executable names.

```sh
g++ -std=c++17 -O2 -Wall -fsanitize=undefined -fno-sanitize-recover=all general.cpp -o /tmp/pm-returns
python3 -I -S -B verify.py --kernel /tmp/pm-returns
g++ -std=c++17 -O2 -Wall -fsanitize=undefined -fno-sanitize-recover=all upper.cpp -o /tmp/pm-upper
python3 -I -S -B upper.py /tmp/pm-upper
```

Expected final lines are `PASS 95 6745 77582` and `leaves 36259 d98945a26f51337b0e704d97c28fc42f7bb4eb59fd3d224c7bc723eed1a9e52d`. Check the exit status too. For just the low scalar tests run `python3 -I -S -B guard.py`. The [receipt](receipt.json) binds the two low scripts, two verification scripts and an ordered digest per order. The original [driver](general.py) additionally compares with the project's pinned prefix evaluator via mpmath 1.3.0. Both calculations returned the same leaf digests on separate builds with signed overflow checks. The low replay also used a different panel driver and exact rational scalar checks. Both builds use the same mathematical kernels.

**Open review tasks.** Check the directed bounds in both kernels, the cancellation of the prefix mean in the stopping argument, the P7 energy sum, and the proof of simultaneous coverage at actual rank. An independent implementation or analytic audit would be valuable. No approval of manuscript wording, formal verification, minimal cutoff or all-order HJL result is implied. Collaborators may correct or extend this packet. Please record the angle, time window and source on issue #3 to avoid duplicated work.
