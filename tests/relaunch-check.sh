#!/usr/bin/env bash
# gdb expressions use $register names, which must reach gdb unexpanded:
# shellcheck disable=SC2016
# Kill-and-relaunch regression tests: runs stopped, by a signal or a kill, at one particular moment
# and then relaunched.
#
# Usage: tests/relaunch-check.sh <Mlucas binary> [<mlucas.cfg>]
#
# Each case runs a small assignment (M86249 or M86257, 4K FFT, a few seconds) under gdb in batch mode,
# stops it at a chosen point, then relaunches it without gdb and asserts on results.txt, worktodo.txt,
# the savefiles and the .stat file. Each case prints one PASS/FAIL line with the reason. A case whose
# injection point is never reached is an ERROR, never a PASS: a breakpoint that silently stops
# matching (a renamed function, a changed call sequence) must not turn into a green test.
#
# The stop points:
#  - a "signal" is simulated the way the signal handler does it: MLUCAS_KEEP_RUNNING is cleared and the
#    run continues, so it shuts down along its own graceful-quit path;
#  - a "kill" is gdb's kill, i.e. SIGKILL, with no chance to clean up.
# Breakpoints are set on function entry (break *func) and their conditions read the arguments from the
# registers the x86-64 SysV calling convention puts them in: 1st pointer arg in rdi, 4th int arg in ecx,
# 6th in r9, 7th on the stack at rsp+8. That holds at the first instruction of any function whose
# address is taken (mers_mod_square is called through a function pointer, so neither LTO nor IPA
# cloning can change its interface), so it does not depend on the build's register allocation or debug
# info. Other architectures are skipped. File names are matched by comparing the bytes of the string
# argument, so no Python support in gdb is needed.
#
# The cases, and the open PRs they cover (each fails on a build without its fix):
#   dup-result   #413  kill after the result is appended but before worktodo.txt is rewritten
#   pm1-s1       #414  P-1 with B1 = B2 killed at the fopen of results.txt after the stage 1 GCD
#   iter0        #415  signal before the first iteration of a second assignment
#   gchk-tail-a  #178  signal on entry to the final subinterval, after the last checkproduct update
#   gchk-tail-b  #178  signal after the final subinterval's squarings, before the end-of-run check
#   gupd-fft     #419  signal in the fFFT(c) step of a checkproduct update (non-final subinterval)
#   gupd-mul     #419  signal in the FFT(b)*FFT(c) step of a checkproduct update (non-final subinterval)
# RELAUNCH_TEST_ONLY="<case> ..." runs only the named cases.
set -u -o pipefail

MLUCAS=${1:?usage: $0 <Mlucas> [<mlucas.cfg>]}
CFG=${2:-}
MLUCAS=$(readlink -f "$MLUCAS")
[[ -n $CFG ]] && CFG=$(readlink -f "$CFG")
CPU=${RELAUNCH_TEST_CPU:-0:3}
ONLY=${RELAUNCH_TEST_ONLY:-}
WORK=${RELAUNCH_TEST_DIR:-$(mktemp -d "${TMPDIR:-/tmp}/relaunch-check.XXXXXX")}
mkdir -p "$WORK"
PASS=0; FAIL=0

echo "== Kill-and-relaunch tests (work dir $WORK)"
echo "   Mlucas: $MLUCAS"
if ! command -v gdb > /dev/null; then
	echo "   skip - gdb not found; these tests need it to stop a run at an exact point"
	exit 0
fi
if [[ $(uname -m) != x86_64 ]]; then
	echo "   skip - the breakpoint conditions read x86-64 argument registers; this host is $(uname -m)"
	exit 0
fi

# Res64 of a PRP-3 test of M86249, which is composite:
RES64_86249=56050B5B17AB3DB5

# A cfg with a 4K entry, which is the default FFT length for both exponents. Keep only the first entry
# for each FFT length: a production run asserts on duplicates, which a cfg written by several '-s'
# self-tests has.
if [[ -z $CFG ]]; then
	mkdir -p "$WORK/cfg"
	( cd "$WORK/cfg" && "$MLUCAS" -fft 4K -iters 100 -cpu "$CPU" > cfg.log 2>&1 )
	CFG=$WORK/cfg/mlucas.cfg
	[[ -f $CFG ]] || { echo "   FAIL - could not write a 4K mlucas.cfg (see $WORK/cfg/cfg.log)"; exit 1; }
fi

pass() { echo "  PASS $CASE - $*"; PASS=$((PASS+1)); }
fail() { echo "  FAIL $CASE - $*"; FAIL=$((FAIL+1)); }
selected() { [[ -z $ONLY || " $ONLY " == *" $1 "* ]]; }

# Fresh run directory: binary, cfg, worktodo.txt holding <worktodo lines...>, mlucas.ini from $INI.
setup() {	# setup <dir> <worktodo line>...
	local d=$WORK/$1; shift
	rm -rf "$d"; mkdir -p "$d"
	ln -s "$MLUCAS" "$d/Mlucas"
	awk 'NR == 1 || !seen[$1]++' "$CFG" > "$d/mlucas.cfg"
	printf '%s\n' "$@" > "$d/worktodo.txt"
	printf '%s' "${INI:-}" > "$d/mlucas.ini"
	echo "$d"
}
# Run under gdb with the given gdb commands, executed once main() is reached, then continue to the end.
# The commands must run $HIT at the stop point: it prints RELAUNCH-INJECTED, and fails - which aborts
# the rest of the gdb script - if the program is no longer running, i.e. ran to its end without ever
# hitting the breakpoint. Log in <dir>/gdb.log.
run_gdb() {	# run_gdb <dir> <gdb commands>
	local d=$1
	{
		printf '%s\n' 'set pagination off' 'set confirm off' 'set print thread-events off' \
			'set print inferior-events on' 'tbreak main' 'run'
		printf '%s\n' "$2"
		# Stop at the exit_group syscall for the exit status: letting the process exit under gdb sometimes
		# ends in "Couldn't get registers: No such process" with no status reported.
		printf '%s\n' 'catch syscall exit_group' 'continue' 'printf "RELAUNCH-EXIT %d\n", $rdi'
	} > "$d/inject.gdb"
	( cd "$d" && timeout 600 gdb -q -batch -nx -x inject.gdb --args ./Mlucas -cpu "$CPU" > gdb.log 2>&1 )
}
# Was the stop point reached? If not, report the case as an error and return 1.
injected() {	# injected <dir>
	grep -q '^RELAUNCH-INJECTED' "$1/gdb.log" && return 0
	fail "ERROR: the injection point was never reached, so nothing was tested (see $1/gdb.log)"; return 1
}
# Did the program then run on under gdb to an exit or a signal? If gdb gave up on it first (it kills it
# at the injection point when its script fails), the relaunch would test nothing: report an error.
finished() {	# finished <dir>
	[[ $(gdb_exit "$1") != unknown ]] && return 0
	fail "ERROR: the run did not reach an exit or a signal under gdb after the injection (see $1/gdb.log)"; return 1
}
# How the program under gdb ended after the injection: its exit status, or the name of the signal that stopped it.
gdb_exit() {	# gdb_exit <dir>
	local l=$1/gdb.log
	if grep -q 'received signal SIG' "$l"; then grep -o 'received signal SIG[A-Z]*' "$l" | tail -1 | awk '{print $3}'
	elif grep -q '^RELAUNCH-EXIT' "$l"; then grep '^RELAUNCH-EXIT' "$l" | tail -1 | awk '{print $2}'
	else echo unknown; fi
}
relaunch() {	# relaunch <dir> : run to completion without gdb, log in relaunch.log, exit status in relaunch.exit
	( ulimit -c 0; cd "$1" && timeout 600 ./Mlucas -cpu "$CPU" > relaunch.log 2>&1 ) 2> /dev/null; echo $? > "$1/relaunch.exit"
}
nresults() { local n; n=$(grep -c "\"exponent\":$2," "$1/results.txt" 2>/dev/null); echo "${n:-0}"; }	# nresults <dir> <exponent>

# gdb conditions on the first argument of fopen/remove: the file name, compared 8 + 4 bytes at a time.
IS_RESULTS_TXT='*(unsigned long *)$rdi == 0x2e73746c75736572 && *(unsigned int *)($rdi + 8) == 0x00747874'	# "results." "txt\0"
IS_WORKTODO_TXT='*(unsigned long *)$rdi == 0x6f646f746b726f77 && *(unsigned int *)($rdi + 8) == 0x7478742e && *(char *)($rdi + 12) == 0'	# "worktodo" ".txt" "\0"
# Arguments of mers_mod_square(a, arr_scratch, n, ilo, ihi, fwd_fft_only, p, ...) at its entry:
ILO='$ecx'; MODE='$r9'; EXPONENT='*(unsigned long *)($rsp + 8)'
HIT='printf "RELAUNCH-INJECTED at pc %#lx\n", $pc'
CLEAR_KEEP_RUNNING="$HIT
set var *(int *)&MLUCAS_KEEP_RUNNING = 0"

# ---------------------------------------------------------------------------------------------
# #413: a PRP result is appended to results.txt before the assignment is removed from worktodo.txt,
# and the relaunch, which resumes from the last checkpoint, reaches the same result and appends it
# again. Kill at the remove() of worktodo.txt that follows the append.
CASE=dup-result
if selected "$CASE"; then
	INI='' d=$(setup "$CASE" 'PRP=N/A,1,2,86249,-1')
	run_gdb "$d" "break *fopen if $IS_RESULTS_TXT
continue
delete
break *remove if $IS_WORKTODO_TXT
continue
delete
$HIT
kill"
	if injected "$d"; then
		n0=$(nresults "$d" 86249); relaunch "$d"; n1=$(nresults "$d" 86249)
		if (( n0 != 1 )); then fail "the killed run left $n0 result lines, expected 1"
		elif (( n1 == 1 )) && grep -q 'already holds this result' "$d/relaunch.log"; then pass "relaunch recognised the result already in results.txt; 1 line"
		else fail "relaunch left $n1 result lines for M86249 (want 1 and an 'already holds this result' message)"; fi
	fi
fi

# ---------------------------------------------------------------------------------------------
# #414: P-1 with B2 = B1, so no stage 2. Killed at the fopen of results.txt, after the stage 1 GCD
# line is in the .stat file; the relaunch must still report the stage 1 result.
CASE=pm1-s1
if selected "$CASE"; then
	INI='' d=$(setup "$CASE" 'Pminus1=N/A,1,2,86249,-1,20000,20000')
	run_gdb "$d" "break *fopen if $IS_RESULTS_TXT
continue
delete
$HIT
kill"
	if injected "$d"; then
		relaunch "$d"
		n=$(nresults "$d" 86249)
		if (( n == 1 )) && grep -q '"status":"NF".*"worktype":"P-1"' "$d/results.txt"; then pass "relaunch reported the stage 1 result (NF)"
		elif grep -q 86249 "$d/worktodo.txt"; then fail "$n result lines after the relaunch (exit $(cat "$d/relaunch.exit")), assignment still in worktodo.txt"
		else fail "$n result lines after the relaunch, and the assignment is gone from worktodo.txt: the result is lost"; fi
	fi
fi

# ---------------------------------------------------------------------------------------------
# #415: a signal that arrives before the first iteration of a later assignment (the handlers are
# already installed by then) must not leave a savefile at iteration 0, on which every relaunch asserts.
CASE=iter0
if selected "$CASE"; then
	INI='' d=$(setup "$CASE" 'PRP=N/A,1,2,86249,-1' 'PRP=N/A,1,2,86257,-1')
	run_gdb "$d" "break *mers_mod_square if $ILO == 0 && $EXPONENT == 86257
continue
delete
$CLEAR_KEEP_RUNNING"
	if injected "$d" && finished "$d"; then
		[[ -f $d/p86257 ]] && sav=written || sav='not written'
		relaunch "$d"; e=$(cat "$d/relaunch.exit")
		if (( e == 0 )) && (( $(nresults "$d" 86257) == 1 )); then pass "relaunch completed M86257 (interrupted run: exit $(gdb_exit "$d"), savefile p86257 $sav)"
		else fail "relaunch exit $e, $(nresults "$d" 86257) result lines for M86257$(grep -q 'Require ilo > 0' "$d/relaunch.log" && echo ': asserts Require ilo > 0 on the iteration-0 savefile')"; fi
	fi
fi

# ---------------------------------------------------------------------------------------------
# #178: the end-of-run Gerbicz check of a PRP test. With CheckInterval = 10000 the last checkpoint
# is at 80000 and the last checkproduct update at 86000. An interrupt in the final interval must not
# report the result, or leave a savefile from which the relaunch reports it, without that check.
# Passes when the interrupted run writes no result and the relaunch logs the check at 86000 and
# reports the right Res64.
gchk_tail_verdict() {	# <dir>
	local d=$1 n0 nstat
	n0=$(nresults "$d" 86249); nstat=$(wc -l < "$d/p86249.stat")
	relaunch "$d"
	if (( n0 > 0 )); then fail "the interrupted run reported a result with no end-of-run Gerbicz check"; return; fi
	if ! tail -n +$((nstat + 1)) "$d/p86249.stat" | grep -q 'At iteration 86000.*Gerbicz check passed'; then
		fail "relaunch reported $(nresults "$d" 86249) result line(s) without a Gerbicz check at 86000 (interrupted run: $(gdb_exit "$d"))"; return; fi
	if (( $(nresults "$d" 86249) == 1 )) && grep -q "\"res64\":\"$RES64_86249\"" "$d/results.txt"; then pass "no result from the interrupted run; relaunch checked at 86000 and reported $RES64_86249"
	else fail "relaunch checked at 86000 but results.txt does not hold the one expected line"; fi
}
CASE=gchk-tail-a
if selected "$CASE"; then
	# Signal on entry to the final subinterval's squaring call (mode < 4: a squaring, not a checkproduct update).
	INI=$'CheckInterval = 10000\n' d=$(setup "$CASE" 'PRP=N/A,1,2,86249,-1')
	run_gdb "$d" "break *mers_mod_square if $ILO == 86000 && $MODE >= 0 && $MODE < 4
continue
delete
$CLEAR_KEEP_RUNNING"
	injected "$d" && finished "$d" && gchk_tail_verdict "$d"
fi
CASE=gchk-tail-b
if selected "$CASE"; then
	# Same call, but the signal lands just after it returns: all squarings done, flag polled for the last time.
	INI=$'CheckInterval = 10000\n' d=$(setup "$CASE" 'PRP=N/A,1,2,86249,-1')
	run_gdb "$d" "break *mers_mod_square if $ILO == 86000 && $MODE >= 0 && $MODE < 4
continue
delete
tbreak *(*(unsigned long *)\$rsp)
continue
$CLEAR_KEEP_RUNNING"
	injected "$d" && finished "$d" && gchk_tail_verdict "$d"
fi

# ---------------------------------------------------------------------------------------------
# #419: a signal during the Gerbicz-checkproduct update at iteration 1000, which is not the last
# subinterval of its 10000-iteration interval. The run must exit cleanly, without a savefile built
# from a residue still in partial-FFT form, and the relaunch must complete with the right Res64.
gupd_verdict() {	# <dir>
	local d=$1 e
	e=$(gdb_exit "$d")
	if [[ $e != 0 ]]; then fail "interrupted run ended with $e$(grep -q 'convert_res_FP_bytewise' "$d/gdb.log" && echo ': convert_res_FP_bytewise assertion on a non-integer residue')"; return; fi
	if ! grep -q 'during a Gerbicz-checkproduct update.*exiting without a savefile' "$d/gdb.log"; then fail "interrupted run exited 0 but did not report an interrupt in the checkproduct update"; return; fi
	relaunch "$d"
	if (( $(cat "$d/relaunch.exit") == 0 )) && grep -q "\"res64\":\"$RES64_86249\"" "$d/results.txt"; then pass "clean exit without a savefile, relaunch reported $RES64_86249"
	else fail "clean exit, but the relaunch (exit $(cat "$d/relaunch.exit")) did not report $RES64_86249"; fi
}
CASE=gupd-fft
if selected "$CASE"; then
	# fFFT(c): mode argument 4 + (1 - last_sub), i.e. 5 in a non-final subinterval.
	INI=$'CheckInterval = 10000\n' d=$(setup "$CASE" 'PRP=N/A,1,2,86249,-1')
	run_gdb "$d" "break *mers_mod_square if $ILO == 1000 && ($MODE == 4 || $MODE == 5)
continue
delete
$CLEAR_KEEP_RUNNING"
	injected "$d" && finished "$d" && gupd_verdict "$d"
fi
CASE=gupd-mul
if selected "$CASE"; then
	# FFT(b)*FFT(c): the mode argument is the address of c[] plus the mode flag.
	INI=$'CheckInterval = 10000\n' d=$(setup "$CASE" 'PRP=N/A,1,2,86249,-1')
	run_gdb "$d" "break *mers_mod_square if $ILO == 1000 && $MODE > 0x10000
continue
delete
$CLEAR_KEEP_RUNNING"
	injected "$d" && finished "$d" && gupd_verdict "$d"
fi

# ---------------------------------------------------------------------------------------------
echo "== $PASS passed, $FAIL failed (work dir $WORK)"
(( FAIL == 0 ))
