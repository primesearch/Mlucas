#!/usr/bin/env bash
# End-to-end tests for the p-1 stage 1 Gerbicz check and the p-1 Jacobi integrity checks (help.txt section [9]).
#
# Usage: tests/jacobi-pm1.sh <Mlucas binary> [<Mlucas binary built with -DMLUCAS_FAULT_INJECT>] [<mlucas.cfg>]
#
# Exponent 86243 with B1 = B2 = 1500000: stage 1 is 2164276 iterations (~30 s at a 4K FFT), so with the default
# check interval of 10^6 there are Gerbicz checks at 1000000 and 2000000 plus the end-of-run check at 2164000.
#
# The exponent has to be one whose default FFT length is 4K, not 2K: an AVX-512 build cannot run 2K at all
# (the teensy-FFT guard wants complex-length/radix_final >= 16*RE_IM_STRIDE, 128 there against 64 for
# AVX/AVX2), so on such a host every one of these runs aborts before doing any work. Forcing it with -fft
# does not help either - the 9/8 rule in ernstMain() discards a forced length more than one size above the
# default for a Mersenne run. M86243 is the Mersenne prime in the 4K band.
# Those counts are exact and machine-independent: the stage 1 exponent is 4p times the product of the prime
# powers <= B1, so its bit length depends only on p and B1, and the end-of-run check sits at the last multiple
# of the Gerbicz block length L below it.
# Stage 2 is not run (B2 = B1).
#
# What is asserted, and why: a clean run passes every check and the final residue passes its Jacobi check; a
# run interrupted mid-epoch resumes with the stored check-product (the epoch continues, and the next check
# still passes); a savefile whose residue is damaged is refused by the Jacobi read check and the run falls back
# to the secondary; and an injected fault at a checkpoint is caught by the next Gerbicz check with certainty
# (unlike the LL Jacobi check, this one is exact), the run rolls back to the last .G checkpoint and finishes
# with the same stage 1 residue as the clean run.
set -u -o pipefail

MLUCAS=${1:?usage: $0 <Mlucas> [<Mlucas-fault-inject>] [<mlucas.cfg>]}
MLUCAS_FI=${2:-}
CFG=${3:-}
MLUCAS=$(readlink -f "$MLUCAS"); [[ -n $MLUCAS_FI ]] && MLUCAS_FI=$(readlink -f "$MLUCAS_FI")
[[ -n $CFG ]] && CFG=$(readlink -f "$CFG")
CPU=${JACOBI_TEST_CPU:-0:3}
WORK=${JACOBI_TEST_DIR:-$(mktemp -d "${TMPDIR:-/tmp}/jacobi-pm1.XXXXXX")}
mkdir -p "$WORK"
PASS=0; FAIL=0; SKIP=0
P=86243; B1=1500000; LAST=2164276; LASTCHK=2164000

ok()   { echo "  ok   - $*"; PASS=$((PASS+1)); }
bad()  { echo "  FAIL - $*"; FAIL=$((FAIL+1)); }
skip() { echo "  skip - $*"; SKIP=$((SKIP+1)); }
expect_grep()   { local f=$1 pat=$2 what=$3; if grep -q -- "$pat" "$f"; then ok "$what"; else bad "$what (pattern not found: $pat)"; fi; }
expect_nogrep() { local f=$1 pat=$2 what=$3; if grep -q -- "$pat" "$f"; then bad "$what (unexpected: $(grep -m1 -- "$pat" "$f"))"; else ok "$what"; fi; }
expect_count()  { local f=$1 pat=$2 min=$3 what=$4; local n; n=$(grep -c -- "$pat" "$f"); if (( n >= min )); then ok "$what ($n)"; else bad "$what: $n < $min"; fi; }

# Copy the cfg (if any) into a run directory, keeping only the first entry for each FFT length. Every
# '-s' self-test appends to mlucas.cfg, so a cfg written by '-s tt' and then '-prp -s tt' - which is
# what the CI job does - has two entries for each of those lengths, and a production run asserts on
# that ("Multiple cfg-file entries for FFT length ...") before doing any work.
copy_cfg() {	# copy_cfg <dir>
	[[ -n $CFG && -f $CFG ]] && awk 'NR == 1 || !seen[$1]++' "$CFG" > "$1/mlucas.cfg"
}
setup() {	# setup <dir> [<binary>]
	local d=$WORK/$1 bin=${2:-$MLUCAS}
	rm -rf "$d"; mkdir -p "$d"
	ln -s "$bin" "$d/Mlucas"
	copy_cfg "$d"
	printf 'Pminus1=1,2,%s,-1,%s,%s\n' "$P" "$B1" "$B1" > "$d/worktodo.txt"
	printf 'CheckInterval = 10000\n' > "$d/mlucas.ini"
	echo "$d"
}
run() {	# run <dir> [env...] [-- <extra Mlucas args>]
	local d=$1; shift; local envs=() extra=()
	while (( $# )); do if [[ $1 == -- ]]; then shift; extra=("$@"); break; fi; envs+=("$1"); shift; done
	( cd "$d" && env "${envs[@]}" timeout 1800 ./Mlucas -cpu "$CPU" "${extra[@]}" > run.log 2>&1 ); echo $? > "$d/exit"
}
run_until_iter_then_interrupt() {	# <dir> <iteration>
	local d=$1 it=$2 pid i
	( cd "$d" && exec ./Mlucas -cpu "$CPU" > run.log 2>&1 ) & pid=$!
	for ((i = 0; i < 1200; ++i)); do
		sleep 0.5
		grep -q "S1 bit = $it " "$d/p$P.stat" 2>/dev/null && break
		kill -0 "$pid" 2>/dev/null || break
	done
	kill -INT "$pid" 2>/dev/null; wait "$pid" 2>/dev/null; echo $? > "$d/exit"
}
final_res64() { grep "S1 bit = $LAST " "$1/p$P.stat" | grep -o "Res64: [0-9A-F]*" | tail -1 | cut -d' ' -f2; }

echo "== p-1 stage 1 Gerbicz / Jacobi checks: end-to-end tests (work dir $WORK)"

# ---------------------------------------------------------------------------------------------
echo "-- P0: GerbiczCheckInterval = 10000 (block L = 100) on a short stage 1 (B1 = 20000, 28866 iterations)"
d=$WORK/p0; rm -rf "$d"; mkdir -p "$d"; ln -s "$MLUCAS" "$d/Mlucas"; copy_cfg "$d"
printf 'Pminus1=1,2,%s,-1,20000,20000\n' "$P" > "$d/worktodo.txt"; printf 'CheckInterval = 1000\nGerbiczCheckInterval = 10000\n' > "$d/mlucas.ini"
run "$d"; S=$d/p$P.stat
expect_grep "$S" "p-1 stage 1 Gerbicz check every 10000 iterations (block L = 100, from GerbiczCheckInterval)" "interval taken from mlucas.ini"
expect_grep "$S" "At iteration 10000, shift = 0: Gerbicz check passed" "check at 10^4 passed (correction with a large high part H)"
expect_grep "$S" "At iteration 20000, shift = 0: Gerbicz check passed" "check at 2*10^4 passed"
expect_grep "$S" "At iteration 28800, shift = 0: Gerbicz check passed" "end-of-run check at the last block boundary passed"
expect_nogrep "$S" "Gerbicz check iteration" "no failures"
expect_grep "$S" "Stage 1 final residue passed the Jacobi check (.*overlapped with the GCD)" "final Jacobi check ran on its own thread alongside the GCD"
d=$WORK/p0b; rm -rf "$d"; mkdir -p "$d"; ln -s "$MLUCAS" "$d/Mlucas"; copy_cfg "$d"
printf 'Pminus1=1,2,%s,-1,20000,20000\n' "$P" > "$d/worktodo.txt"; printf 'CheckInterval = 1000\nGerbiczCheckInterval = 12345\n' > "$d/mlucas.ini"
run "$d"; S=$d/p$P.stat
expect_grep "$S" "WARN: GerbiczCheckInterval = 12345 is not usable with CheckInterval = 1000: .*(e.g. 10000, 40000, 250000, 1000000)" "unusable value rejected with the admissible list"
expect_grep "$S" "Gerbicz check every 1000000 iterations (block L = 1000, automatic)" "fell back to the automatic choice"

# ---------------------------------------------------------------------------------------------
echo "-- P0c: LowMem = 2: no Gerbicz arrays, so stage 1 runs with no arithmetic check and says so; Jacobi integrity checks still run"
d=$WORK/p0c; rm -rf "$d"; mkdir -p "$d"; ln -s "$MLUCAS" "$d/Mlucas"; copy_cfg "$d"
printf 'Pminus1=1,2,%s,-1,20000,20000\n' "$P" > "$d/worktodo.txt"; printf 'CheckInterval = 1000\nLowMem = 2\n' > "$d/mlucas.ini"
run "$d"; S=$d/p$P.stat
expect_grep "$S" "p-1 stage 1 will run with NO arithmetic error check" "the one-time warning"
expect_nogrep "$S" "Gerbicz check passed\|Gerbicz check iteration\|Gerbicz check at iteration" "no Gerbicz check ran"
expect_grep "$S" "Stage 1 final residue passed the Jacobi check (.* sec)." "final Jacobi check ran inline (no scratch array for the thread)"
expect_nogrep "$S" "overlapped with the GCD" "(and not on a thread)"
expect_grep "$S" "GCD" "stage 1 completed to the GCD"
if [[ ! -f $d/p$P.G ]]; then ok "no .G file without the check"; else bad ".G written without a check"; fi

echo "-- P0d: Fermat number F16 = 2^65536+1, stage 1 with GerbiczCheckInterval = 10000: the same checks on the Fermat-mod path"
d=$WORK/p0d; rm -rf "$d"; mkdir -p "$d"; ln -s "$MLUCAS" "$d/Mlucas"; copy_cfg "$d"
FCFG=${JACOBI_TEST_FERMAT_CFG:-$(dirname "${CFG:-.}")/fermat.cfg}	# Fermat runs need fermat.cfg (produced by config-fermat.sh)
if [[ ! -f $FCFG ]]; then
	skip "P0d: no fermat.cfg at $FCFG (run config-fermat.sh, or point JACOBI_TEST_FERMAT_CFG at one)"
else
cp "$FCFG" "$d/fermat.cfg"
printf 'Pminus1=1,2,65536,1,20000,20000\n' > "$d/worktodo.txt"; printf 'CheckInterval = 1000\nGerbiczCheckInterval = 10000\n' > "$d/mlucas.ini"
# -fft 4: left to itself the p-1 FFT-length choice for F16 is 3K, which the Fermat-mod transform cannot run (no radix 12)
# and which has no fermat.cfg entry - and a missing Fermat cfg length sends Mlucas into an endless Mersenne self-test loop
# appending to mlucas.cfg (pre-existing; PR #174 fixes both). 4K is what config-fermat.sh and the Pepin test use for F16.
run "$d" -- -fft 4; S=$d/f16.stat
if [[ -f $S ]]; then
	expect_grep "$S" "At iteration 10000, shift = 0: Gerbicz check passed" "Fermat: check at 10^4 passed"
	expect_grep "$S" "At iteration 20000, shift = 0: Gerbicz check passed" "Fermat: check at 2*10^4 passed"
	expect_nogrep "$S" "Gerbicz check iteration" "Fermat: no failures"
	expect_grep "$S" "Stage 1 final residue passed the Jacobi check" "Fermat: final Jacobi check passed (expected +1)"
	expect_grep "$S" "Found 10-digit factor in Stage 1: 825753601" "Fermat: the known factor 825753601 of F16 found (stage 1 arithmetic right end to end)"
	expect_grep "$S" "GCD" "Fermat: stage 1 completed to the GCD"
else
	bad "no f16.stat produced (run.log tail: $(tail -2 "$d/run.log" | tr '\n' ' '))"
fi
fi

# ---------------------------------------------------------------------------------------------
echo "-- P1: clean p-1 stage 1 (M$P, B1 = $B1)"
d=$(setup p1); run "$d"; S=$d/p$P.stat
expect_grep  "$S" "At iteration 1000000, shift = 0: Gerbicz check passed" "check at 10^6 passed"
expect_grep  "$S" "At iteration 2000000, shift = 0: Gerbicz check passed" "check at 2*10^6 passed"
expect_grep  "$S" "At iteration $LASTCHK, shift = 0: Gerbicz check passed" "end-of-run check at the last block boundary passed"
expect_nogrep "$S" "Gerbicz check iteration" "no failures"
expect_grep  "$S" "Stage 1 final residue passed the Jacobi check" "final-residue Jacobi (conversion-path) check passed"
expect_grep  "$S" "GCD" "stage 1 GCD ran"
if [[ -f $d/p$P.G ]]; then ok ".G (last-good-check) savefile written"; else bad ".G missing"; fi
expect_grep "$d/results.txt" '"errors":{"Roundoff":[0-9]*, "gerbicz":0, "jacobi":0}' "results line carries zero Gerbicz and Jacobi counts"
CLEAN=$(final_res64 "$d"); if [[ ${#CLEAN} -eq 16 ]]; then ok "clean final stage 1 Res64 $CLEAN"; else bad "no final stage 1 Res64 in the .stat file"; fi

# ---------------------------------------------------------------------------------------------
echo "-- P2: interrupt mid-epoch and resume: the stored check-product carries the epoch across the restart"
d=$(setup p2); run_until_iter_then_interrupt "$d" 1300000; S=$d/p$P.stat
if grep -q "Received SIGINT signal: writing savefile at Iter = " "$S"; then
	run "$d"
	expect_grep  "$S" "Restart file p$P (stage 1 iteration [0-9]*) passed the Jacobi check" "loaded residue passed the Jacobi read check"
	expect_nogrep "$S" "carries no Gerbicz check-product" "the epoch continued from the stored product (no new epoch)"
	expect_grep  "$S" "At iteration 2000000, shift = 0: Gerbicz check passed" "the check spanning the restart passed"
	if [[ $(final_res64 "$d") == "$CLEAN" ]]; then ok "final stage 1 Res64 matches the clean run"; else bad "final Res64 $(final_res64 "$d") != clean $CLEAN"; fi
else
	bad "could not interrupt the run in time"
fi

# ---------------------------------------------------------------------------------------------
echo "-- P2b: resume from savefiles with no check-product at an iteration that is not a multiple of the block length"
# As left by a version without the product, or by an interrupt after an earlier such restart. The epoch has to wait
# for the next checkpoint, since the product only holds residues at multiples of L; starting it at the interrupt
# iteration tripped an assertion at the next check.
d=$(setup p2b); run_until_iter_then_interrupt "$d" 1300000; S=$d/p$P.stat
it=$(grep -o "Received SIGINT signal: writing savefile at Iter = [0-9]*" "$S" | grep -o "[0-9]*$")
if [[ -n $it && -f $d/p$P && -f $d/q$P ]]; then
	# The product is appended last: an 8-byte field holding the block length L it was built with (1000 here,
	# little-endian), then the residue bytes and its 18-byte checksum triplet.
	cut=$(( $(stat -c %s "$d/p$P") - (8 + (P+7)/8 + 18) ))
	if [[ $(od -An -tx1 -j "$cut" -N 8 "$d/p$P" | tr -d ' \n') == e803000000000000 ]]; then
		truncate -s "$cut" "$d/p$P"; truncate -s "$cut" "$d/q$P"; ok "stripped the check-product from p/q (interrupted at iteration $it)"
		run "$d"
		if (( it % 1000 )); then
			expect_grep "$S" "is at stage 1 iteration $it, not a multiple of the Gerbicz block length 1000; the new check epoch starts at the next checkpoint" "epoch deferred"
			expect_grep "$S" "Starting a new Gerbicz check epoch at stage 1 iteration $(( (it/10000 + 1)*10000 ))" "epoch started at the next checkpoint"
		else
			skip "the interrupt landed on a block boundary ($it), so the epoch starts at once"
		fi
		expect_grep "$S" "At iteration 2000000, shift = 0: Gerbicz check passed" "the first check of the new epoch passed"
		expect_grep "$S" "At iteration $LASTCHK, shift = 0: Gerbicz check passed" "the end-of-run check passed"
		if [[ $(final_res64 "$d") == "$CLEAN" ]]; then ok "final stage 1 Res64 matches the clean run"; else bad "final Res64 $(final_res64 "$d") != clean $CLEAN"; fi
	else
		bad "no check-product where expected at byte $cut of p$P"
	fi
else
	bad "could not interrupt the run in time"
fi

# ---------------------------------------------------------------------------------------------
echo "-- P3: damaged primary savefile is refused by the Jacobi read check; the secondary is used"
d=$(setup p3); run_until_iter_then_interrupt "$d" 1300000; S=$d/p$P.stat
if [[ -f $d/p$P && -f $d/q$P ]]; then
	# Flip a residue byte in p only and re-derive nothing: the S-H triplet catches this first, so also patch the
	# triplet-consistent case would need the corruptor tool; here the point is the fall-through to q.
	# Flip the byte rather than storing a fixed 0xff, as T4 of jacobi-check.sh does: the interrupt lands at a
	# timing-dependent iteration, so the residue byte is effectively random, and if it already is 0xff the write
	# is a no-op and the first two checks below fail together on an undamaged file (a ~1-in-256 flake).
	off=100
	old=$(dd if="$d/p$P" bs=1 skip="$off" count=1 status=none | od -An -tu1 | tr -d ' ')
	new=$(( old ^ 0xff ))
	# %b so the format string stays literal: the byte value goes through as an argument.
	printf '%b' "$(printf '\\x%02x' "$new")" | dd of="$d/p$P" bs=1 seek="$off" conv=notrunc status=none
	got=$(dd if="$d/p$P" bs=1 skip="$off" count=1 status=none | od -An -tu1 | tr -d ' ')
	if [[ $got == "$new" ]]; then ok "damaged p$P at byte $off ($old -> $new)"; else bad "could not damage p$P at byte $off (wanted $new, file still has $got)"; fi
	run "$d"
	expect_grep "$S" "read_ppm1_savefiles Failed on savefile p$P" "damaged primary rejected"
	expect_grep "$S" "Restart file q$P (stage 1 iteration [0-9]*) passed the Jacobi check" "secondary passed the Jacobi read check"
	if [[ $(final_res64 "$d") == "$CLEAN" ]]; then ok "final stage 1 Res64 matches the clean run"; else bad "final Res64 $(final_res64 "$d") != clean $CLEAN"; fi
else
	bad "expected p/q savefiles after the interrupt"
fi

# ---------------------------------------------------------------------------------------------
# P3 damages the file after it is written, so its checksum triplet already refuses it. A residue that is corrupt
# *before* the write gets a matching triplet, and only the Jacobi read check can refuse it: the injector perturbs
# the residue at a checkpoint before it is checksummed and saved, and the run stops right after that save.
if [[ -n $MLUCAS_FI ]]; then
	echo "-- P3b: a primary savefile written from a corrupt residue (consistent triplet) is refused by the Jacobi read check"
	p3b_setup() {	# short stage 1: B1 = 20000, 28866 iterations
		local d=$WORK/$1
		rm -rf "$d"; mkdir -p "$d"; ln -s "$2" "$d/Mlucas"; copy_cfg "$d"
		printf 'Pminus1=1,2,%s,-1,20000,20000\n' "$P" > "$d/worktodo.txt"; printf 'CheckInterval = 1000\nGerbiczCheckInterval = 10000\n' > "$d/mlucas.ini"
		echo "$d"
	}
	g=$(p3b_setup p3b-good "$MLUCAS_FI"); run "$g" MLUCAS_FAULT_STOP_AT=20000
	d=$(p3b_setup p3b "$MLUCAS_FI"); run "$d" MLUCAS_FAULT_ITER=20000 MLUCAS_FAULT_STOP_AT=20000; S=$d/p$P.stat
	expect_grep "$S" "FAULT INJECTION: added 1.0 to residue digit 0 at iteration 20000" "injection fired before the checkpoint write"
	if [[ -f $g/q$P && -f $d/p$P ]]; then
		cp "$g/q$P" "$d/q$P"	# a good secondary from an uninjected run stopped at the same iteration
		rm -f "$d/Mlucas"; ln -s "$MLUCAS" "$d/Mlucas"; run "$d"
		expect_nogrep "$S" "read_ppm1_savefiles Failed on savefile p$P" "the damaged primary reads fine: its triplet matches"
		expect_grep "$S" "Restart file p$P (stage 1 iteration 20000) FAILED the Jacobi check" "damaged primary refused by the Jacobi read check"
		expect_grep "$S" "Restart file q$P (stage 1 iteration 20000) passed the Jacobi check" "good secondary passed and was used"
		run "$g"	# finish the uninjected run for the reference residue
		ref=$(grep "S1 bit = 28866 " "$g/p$P.stat" | grep -o "Res64: [0-9A-F]*" | tail -1)
		got=$(grep "S1 bit = 28866 " "$S" | grep -o "Res64: [0-9A-F]*" | tail -1)
		if [[ -n $ref && $got == "$ref" ]]; then ok "final stage 1 $got matches the uninjected run"; else bad "final '$got' != uninjected '$ref'"; fi
	else
		bad "expected savefiles from both stopped runs"
	fi
else
	skip "P3b: needs a -DMLUCAS_FAULT_INJECT build as the 2nd argument"
fi

# ---------------------------------------------------------------------------------------------
if [[ -z $MLUCAS_FI ]]; then
	skip "P4: fault-injection test needs a -DMLUCAS_FAULT_INJECT build as the 2nd argument"
else
	echo "-- P4: fault injected at iteration 1500000: the Gerbicz check at 2000000 must catch it (exact, not a coin flip)"
	d=$(setup p4 "$MLUCAS_FI"); run "$d" MLUCAS_FAULT_ITER=1500000 MLUCAS_FAULT_WORD=0; S=$d/p$P.stat
	expect_grep "$S" "FAULT INJECTION: added 1.0 to residue digit 0 at iteration 1500000" "injection fired"
	expect_grep "$S" "Gerbicz check iteration 2000000 failed! Restarting from last-good-Gerbicz-check data" "caught at the next check"
	expect_grep "$S" "Restart file p$P.G (stage 1 iteration 1000000) passed the Jacobi check" "rolled back to the .G checkpoint at 10^6"
	expect_grep "$S" "At iteration 2000000, shift = 0: Gerbicz check passed" "the retried block passed"
	if [[ $(final_res64 "$d") == "$CLEAN" ]]; then ok "final stage 1 Res64 matches the clean run"; else bad "final Res64 $(final_res64 "$d") != clean $CLEAN"; fi
	expect_grep "$d/results.txt" '"gerbicz":1' "one Gerbicz error counted in the results line"
	# bits 20-23 = 3rd hex digit of the 8-digit code (digits are bits 31-28, 27-24, 23-20, ...)
	if grep -qE '"error-code":"[0-9A-F]{2}1[0-9A-F]{5}"' "$d/results.txt"; then ok "Gerbicz nibble (bits 20-23) = 1 in the error-code"; else bad "Gerbicz nibble != 1: $(grep -o '"error-code":"[0-9A-F]*"' "$d/results.txt")"; fi
fi

# ---------------------------------------------------------------------------------------------
if [[ -n $MLUCAS_FI ]]; then
	echo "-- P4b: a reproducible stage 1 fault: the Gerbicz retry is bounded (rollback to .G three times, then abort)"
	d=$WORK/p4b; rm -rf "$d"; mkdir -p "$d"; ln -s "$MLUCAS_FI" "$d/Mlucas"; copy_cfg "$d"
	printf 'Pminus1=1,2,%s,-1,20000,20000\n' "$P" > "$d/worktodo.txt"; printf 'CheckInterval = 1000\nGerbiczCheckInterval = 10000\n' > "$d/mlucas.ini"
	run "$d" MLUCAS_FAULT_ITER=15000 MLUCAS_FAULT_WORD=0 MLUCAS_FAULT_REPEAT=1; S=$d/p$P.stat
	expect_count "$S" "FAULT INJECTION: added 1.0 to residue digit 0 at iteration 15000" 4 "injection re-fired on every retry"
	expect_count "$S" "Gerbicz check iteration 20000 failed! Restarting from last-good-Gerbicz-check data" 3 "three rollbacks to .G"
	expect_grep "$S" "Gerbicz check at iteration 20000 failed 4 times in a row" "fourth failure aborts with the hardware warning"
	if [[ $(cat "$d/exit") != 0 ]]; then ok "run stopped (exit $(cat "$d/exit"))"; else bad "run did not stop"; fi
	if [[ -f $d/p$P && -f $d/p$P.G ]]; then ok "savefiles left in place"; else bad "savefiles missing after the abort"; fi
fi

# ---------------------------------------------------------------------------------------------
# Stage 2: B1 = 20000 (fast stage 1), B2 = 2000000. The exact input checks - ladder recomputation, static-table
# checksums - and the accumulator sanity tests run at every stage 2 checkpoint here (JacobiCheckHours = 0).
setup2() {	# setup2 <dir> [<binary>]
	local d=$WORK/$1 bin=${2:-$MLUCAS}
	rm -rf "$d"; mkdir -p "$d"
	ln -s "$bin" "$d/Mlucas"
	copy_cfg "$d"
	printf 'Pminus1=1,2,%s,-1,20000,2000000\n' "$P" > "$d/worktodo.txt"
	printf 'CheckInterval = 10000\nJacobiCheckHours = 0\n' > "$d/mlucas.ini"
	echo "$d"
}
s2_final() { grep -o '"B2":[0-9]*, "error-code":"[0-9A-F]*"' "$1/results.txt" 2>/dev/null | tail -1; grep "S2 at q" "$1/p$P.stat" | tail -1 | grep -o "Res64: [0-9A-F]*"; }

echo "-- P5: clean stage 2 (B1 = 20000, B2 = 2000000): ladder, table and accumulator checks pass at every checkpoint"
d=$(setup2 p5); run "$d"; S=$d/p$P.stat
expect_count "$S" "Stage 2 ladder check passed at q = " 5 "ladder recomputation passed at the stage 2 checkpoints"
expect_nogrep "$S" "ERROR: M$P stage 2" "no stage 2 check failure"
expect_grep "$d/results.txt" '"B2":2000000' "stage 2 completed and reported"
CLEAN2=$(s2_final "$d" | tail -1); if [[ -n $CLEAN2 ]]; then ok "clean stage 2 final accumulator $CLEAN2"; else bad "no stage 2 Res64 in the .stat file"; fi

if [[ -n $MLUCAS_FI ]]; then
	echo "-- P6: stage 2 ladder corrupted at q ~ 1000000: caught exactly by the recomputation; restart finishes clean"
	d=$(setup2 p6 "$MLUCAS_FI"); run "$d" MLUCAS_FAULT_S2=ladder MLUCAS_FAULT_S2_Q=1000000; S=$d/p$P.stat
	expect_grep "$S" "FAULT INJECTION: stage 2 ladder perturbed" "injection fired"
	expect_grep "$S" "stage 2 ladder check FAILED" "ladder mismatch detected"
	if [[ $(cat "$d/exit") != 0 ]]; then ok "run stopped (exit $(cat "$d/exit")) with the .s2 checkpoint intact"; else bad "run did not stop"; fi
	if [[ -f $d/p$P.s2 ]]; then ok ".s2 checkpoint present"; else bad ".s2 checkpoint missing"; fi
	run "$d"	# restart: rebuilds ladder and tables from the stage 1 residue, resumes the accumulator from .s2
	# (A restarted stage 2 rebuilds its prime-pairing window from the checkpoint q, so its final accumulator is a
	# legitimately different product from an uninterrupted run's - the same is true of a plain interrupt/resume -
	# hence recovery is asserted through completion and clean checks, not through accumulator equality.)
	if [[ $(grep -c "stage 2 ladder check FAILED" "$S") -eq 1 ]]; then ok "no repeat failure on restart"; else bad "ladder failure recurred after restart"; fi
	expect_grep "$d/results.txt" '"B2":2000000' "restarted stage 2 completed"
	expect_count "$S" "Stage 2 ladder check passed at q = " 3 "ladder checks pass after the restart"

	echo "-- P7: stage 2 table entry corrupted: caught by the checksum; restart finishes clean"
	d=$(setup2 p7 "$MLUCAS_FI"); run "$d" MLUCAS_FAULT_S2=table MLUCAS_FAULT_S2_Q=1000000; S=$d/p$P.stat
	expect_grep "$S" "FAULT INJECTION: stage 2 table perturbed" "injection fired"
	expect_grep "$S" "stage 2 table entry 1 of [0-9]* fails its checksum" "checksum mismatch detected on the corrupted entry"
	run "$d"
	if [[ $(grep -c "fails its checksum" "$S") -eq 1 ]]; then ok "no repeat failure on restart"; else bad "checksum failure recurred after restart"; fi
	expect_grep "$d/results.txt" '"B2":2000000' "restarted stage 2 completed"

	echo "-- P8: stage 2 accumulator corrupted: NOT caught (no invariant exists) - the run ends with a different result"
	d=$(setup2 p8 "$MLUCAS_FI"); run "$d" MLUCAS_FAULT_S2=accum MLUCAS_FAULT_S2_Q=1000000; S=$d/p$P.stat
	expect_grep "$S" "FAULT INJECTION: stage 2 accum perturbed" "injection fired"
	expect_nogrep "$S" "ERROR: M$P stage 2" "nothing catches it - this is the documented limit of the stage 2 checks"
	# Compare only a completed run: one that stopped early would also differ from CLEAN2 and prove nothing.
	f=$(s2_final "$d" | tail -1)
	if [[ $(cat "$d/exit") != 0 || $f != "Res64: "?* ]] || ! grep -q '"B2":2000000' "$d/results.txt" 2>/dev/null; then
		bad "injected run did not complete stage 2 (exit $(cat "$d/exit"), final '$f') - nothing to compare"
	elif [[ $f != "$CLEAN2" ]]; then ok "run ends with a WRONG accumulator $f - documented, not hidden"; else bad "accumulator equals the clean one?!"; fi
else
	skip "P6-P8: stage 2 fault-injection tests need a -DMLUCAS_FAULT_INJECT build"
fi

echo "== $PASS passed, $FAIL failed, $SKIP skipped (work dir $WORK)"
(( FAIL == 0 ))
