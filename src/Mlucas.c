/*******************************************************************************
*                                                                              *
*   (C) 1997-2021 by Ernst W. Mayer.                                           *
*                                                                              *
*  This program is free software; you can redistribute it and/or modify it     *
*  under the terms of the GNU General Public License as published by the       *
*  Free Software Foundation; either version 2 of the License, or (at your      *
*  option) any later version.                                                  *
*                                                                              *
*  This program is distributed in the hope that it will be useful, but WITHOUT *
*  ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or       *
*  FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for   *
*  more details.                                                               *
*                                                                              *
*  You should have received a copy of the GNU General Public License along     *
*  with this program; see the file GPL.txt.  If not, you may view one at       *
*  http://www.fsf.org/licenses/licenses.html, or obtain one by writing to the  *
*  Free Software Foundation, Inc., 59 Temple Place - Suite 330, Boston, MA     *
*  02111-1307, USA.                                                            *
*                                                                              *
*******************************************************************************/

/******************************************************************************************
*   COMPILING AND RUNNING THE PROGRAM: see https://www.mersenneforum.org/mayer/README.html *
******************************************************************************************/
#include "Mlucas.h"
#ifndef imul_macro_h_included
	#error imul_macro.h file not included in build!
#endif

// Oct 2021: Fixed non-threadsafe bug in v20-added FFT-length reversion code, but add preprocessor
// flag to allow builders to disable it at compile time if they encounter any further bugs or performance issues:
#ifndef USE_FFTLEN_REVERSION
	#define USE_FFTLEN_REVERSION 1	// Builder would invoke -DUSE_FFTLEN_REVERSION=0 at compile time to override the default
#endif
/* Make sure none of the factoring-module-only flags are active: */
#if(defined(P4WORD) || defined(P3WORD) || defined(P2WORD))
	#error multiword exponents only allowed for factor.c built in standalone mode!
#endif
#ifdef FACTOR_STANDALONE
	#error FACTOR_STANDALONE flag only allowed for factor.c built in standalone mode!
#endif

/******************************************************************************************************/
/* Allocate storage for Globals (externs). Unless specified otherwise, these are declared in Mdata.h: */
/******************************************************************************************************/
#if INCLUDE_HWLOC
	hwloc_topology_t hw_topology;
	int HWLOC_AFFINITY = 0;	// Is per-thread LPU-binding (affinity) supported?
#endif
// System-related globals:
uint32 SYSTEM_RAM = 0;	// Total usable main memory size in MB, and max. % of that to use per instance.
#ifdef OS_TYPE_LINUX			// Linux: this is based on the value of the sysinfo "freeram" field; default is 90%.
	uint32 MAX_RAM_USE = 90;
#else							// MacOS: I've not found a reliable way to obtain free-RAM numbers, so default is 50%
	uint32 MAX_RAM_USE = 50;	// of available RAM, based on the sysctl "hw.memsize" value.
#endif

// Used to force local-data-tables-reinits in cases of suspected table-data corruption:
int REINIT_LOCAL_DATA_TABLES = 0;
// Normally = True; set = False on quit-signal-received to allow desired code sections to and take appropriate action.
// volatile sig_atomic_t: written by the async signal handler, polled by the main control loop (see Mdata.h note).
volatile sig_atomic_t MLUCAS_KEEP_RUNNING = 1;
// Signal number of a received graceful-quit signal, so the main thread can report it safely (0 = none):
volatile sig_atomic_t MLUCAS_INTERRUPT_SIGNO = 0;
// v18: Enable savefile-on-interrupt-signal, access to argc/argv outside main():
char **global_argv;

FILE *dbg_file = 0x0;
double *ADDR0 = 0x0;	// Allows for easy debug on address-read-or-write than setting a watchpoint

// Define FFT-related globals (declared in Mdata.h):
uint32 N2,NRT,NRT_BITS,NRTM1;
int PFETCH_BLOCK_IDX[MAX_RADIX];// Need this for prefetch-block-index arrays
uint32 NRADICES, RADIX_VEC[10];	// NRADICES, RADIX_VEC[] store number & set of complex FFT radices used.
#ifdef MULTITHREAD
	uint64 CORE_SET[MAX_CORES>>6];	// Bitmap for user-controlled affinity setting, as specified via the -cpu flag
#endif
int ROE_ITER = 0;		// Iteration of any dangerously high ROE encountered during the current iteration interval.
uint32 NERR_ROE = 0;	// v20: Add counter for dangerously high ROEs encountered during test
						// This must be > 0, but make signed to allow sign-flip encoding of retry-fail.
double ROE_VAL = 0.0;	// Value (must be in (0, 0.5)) of dangerously high ROE encountered during the current iteration interval

int USE_SHORT_CY_CHAIN = 0;

int ITERS_BETWEEN_CHECKPOINTS;	/* number of iterations between checkpoints */
int DO_GCHECK = FALSE;	// If Mersenne/PRP or Fermat/Peoin test, Toggle to TRUE at runtime
uint32 NERR_GCHECK = 0;	// v20: Add counter for Gerbicz-check errors encountered during test
uint32 NERR_JACOBI = 0;	// v21: Counter for Jacobi-check failures encountered during test
int PM1_GCHECK_INTERVAL = 0;	// v21: mlucas.ini GerbiczCheckInterval (p-1 stage 1 only; 0 = automatic, see the DO_GCHECK block in ernstMain)
double CFG_MSEC_PER_ITER = 0.0;	// v21: set by get_preferred_fft_radix() from the mlucas.cfg timing of the radix set it picks
uint32 PM1_GCHECK_EPOCH_START = 0;	// v21: p-1 stage 1 Gerbicz check - see the "Gerbicz check for p-1 stage 1" comment in ernstMain()
uint32 PM1_GCHECK_FILE_HAS_PRODUCT = 0;	// v21: read_ppm1_savefiles() output: a p-1 savefile carried an appended check-product
int JACOBI_CHECK = TRUE;	// v21: mlucas.ini JacobiCheck; forced FALSE when no usable GMP is compiled in
double JACOBI_CHECK_HOURS = 12.0;	// v21: mlucas.ini JacobiCheckHours; 0 = check at every checkpoint
int ITERS_BETWEEN_GCHECK_UPDATES = 1000;	// iterations between Gerbicz-checkproduct updates
int ITERS_BETWEEN_GCHECKS     = 1000000;	// #iterations between Gerbicz-checksum residue-integrity checks

char ESTRING[STR_MAX_LEN];		// Mersenne exponent or Fermat-number index in string form - for M(p) this == p, for F(m) this == m
char BIN_EXP[STR_MAX_LEN];		// Binary exponent in string form - for M(p) this == p, for F(m) this == 2^m
char PSTRING[STR_MAX_LEN+1];	// Modulus being used in string form, e.g. "M110916929" and "F33".

// The index following 'mask' here = log2(#doubles in SIMD register) = log2(#bits in SIMD register) - 6.
// The corrsponding mask masks off one my bit than this, since we are dealing with complex FFT data which
// occupy pairs of such registers:
#ifdef USE_AVX512
	const uint32 mask03 = 0xfffffff0,
		br16[16]    = {0,8,1,9,2,10,3,11,4,12,5,13,6,14,7,15},	// length-16 index-scramble array for mapping from scalar-complex to AVX512 (8 x re,8 x im)
		brinv16[16] = {0,2,4,6,8,10,12,14,1,3,5,7,9,11,13,15};	// length-16 index-unscramble array: br[brinv[i]] = brinv[br[i]] = i .
											// EZ way to enumerate (i)th element: 'in which slot of br16[] is i?'
#endif
#ifdef USE_AVX	// AVX and AVX2 both use 256-bit registers
	const uint32 mask02 = 0xfffffff8,
		br8[8]    = {0,4,1,5,2,6,3,7},	// length-8 index-scramble array for mapping from scalar-complex to AVX (re,re,re,re,im,im,im,im)
		brinv8[8] = {0,2,4,6,1,3,5,7};	// length-8 index-unscramble array: br[brinv[i]] = brinv[br[i]] = i .
#endif
#ifdef USE_SSE2
	const uint32 mask01 = 0xfffffffc,
		br4[4]    = {0,2,1,3};	// length-4 index-scramble array for mapping from scalar-complex (re,im,re,im) to SSE2 (re,re,im,im)
								// For length-4 this is its own inverse.
#endif

const int hex_chars[16] = {'0','1','2','3','4','5','6','7','8','9','A','B','C','D','E','F'};
char cbuf[STR_MAX_LEN*3], g_cstr[STR_MAX_LEN];
char g_in_line[STR_MAX_LEN];
char CURR_WORKLINE[STR_MAX_LEN] = "";	// The worktodo line the current assignment was read from - see curr_workline_in_workfile()
char *char_addr;

FILE *fp = 0x0, *fq = 0x0;	// Our convention is to always set these = 0x0 on fclose, so nullity correlates with "no open file attached"

/* File access mode is a 3-character string, with the last of these being a mandatory null terminator: */
char FILE_ACCESS_MODE[3] = {'x','y','\0'};

/* Matrix of supported moduli/test-types - init'ed in Mlucas_init */
int ASSIGNMENT_TYPE_MATRIX[MODULUS_TYPE_DIM][TEST_TYPE_DIM];

/* These need to be kept updated to match the #defines in Mdata.h: */
const char *err_code[ERR_MAX] = {
	"ERR_INCORRECT_RES64",
	"ERR_RADIX0_UNAVAILABLE",
	"ERR_RADIXSET_UNAVAILABLE",
	"ERR_TESTTYPE_UNSUPPORTED",
	"ERR_EXPONENT_ILLEGAL",
	"ERR_FFTLENGTH_ILLEGAL",
	"ERR_ECHECK_NOTBOOL",
	"ERR_TESTITERS_OUTOFRANGE",
	"ERR_ROUNDOFF",
	"ERR_CARRY",
	"ERR_RUN_SELFTEST_FORLENGTH",
	"ERR_ASSERT",
	"ERR_UNKNOWN_FATAL",
	"ERR_SKIP_RADIX_SET",
	"ERR_INTERRUPT",
	"ERR_GERBICZ_CHECK",
	"ERR_JACOBI_CHECK",
	"ERR_ZERO_RESIDUE",
	"ERR_ZERO_ROUNDOFF",
	"ERR_DUPLICATE_RES64"
};

// Shift count and auxiliary arrays used to support rotated-residue computations:
uint64 RES_SHIFT = 0xFFFFFFFFFFFFFFFFull;	// 0 is a valid value here, so init to UINT64_MAX, which value is treated as "uninited"
uint64 GCHECK_SHIFT = 0ull;
uint32 RES_SIGN = 0;	// Feb 2020: uint32 to keep track of shifted-residue sign flips, needed for rotated residue Fermat-mod arithmetic.
int FERMAT_RANDBIT_MULT = TRUE;	// Fermat-mod Pépin: apply the random-bit residue-doubling? Only for the shift-carrying main chain; cf. Mdata.h.
uint64 *BIGWORD_BITMAP = 0x0;
uint32 *BIGWORD_NBITS = 0x0;

// For PRP tests, the base. For Pépin tests via the "FermatTest" worktype, the base defaults to 3; to do a
// Pépin test to another base, the more-general PRP-worktype must be specified with appropriate parameters.
uint32 PRP_BASE = 0;
uint64 *BASE_MULTIPLIER_BITS = 0x0;	// Runtime-allocated bitwise multiply-by-base array
// Nov 2020: p-1 stuff:
uint64 *PM1_S1_PRODUCT = 0x0, PM1_S1_PROD_RES64 = 0ull;	// Vector to hold Stage 1 prime-powers product, and (mod 2^64) checksum on same
uint32 PM1_S1_PROD_B1 = 0, PM1_S1_PROD_BITS = 0;	// Stage 1 bound to which the current value of PM1_S1_PRODUCT corresponds, and its #bits
uint32 PM1_S2_NBUF = 0;	// # of floating-double residue-length memblocks available for Stage 2
// Allow Stage 2 bounds to be > 2^32; B2_start defaults to B1, but can be set > B1 to allow for arbitrary Stage 2 prime intervals:
uint32 B1 = 0;
uint64 B2 = 0ull, B2_start = 0ull;
// Stage bounds given on the command line via -b1/-b2/-b2_start. ernstMain() zeroes B1/B2/B2_start at the start of
// every assignment, so that one workfile entry's bounds cannot leak into the next; a command-line p-1 run, which has
// no workfile entry to re-read them from, restores them from these copies instead:
static uint32 CMDLINE_B1 = 0;
static uint64 CMDLINE_B2 = 0ull, CMDLINE_B2_START = 0ull;
// Bit-depth of TF done on a given exponent. This is currently only used for auto-setting p-1 bounds:
uint32 TF_BITS = 0;

/* These should all be set to a valid (nonzero) value at the time the appropriate test is begun */
uint32 TEST_TYPE		= 0;
uint32 MODULUS_TYPE		= 0;
uint32 TRANSFORM_TYPE	= 0;

const char HOMEPAGE  [] = "https://www.mersenneforum.org/mayer/README.html";

/* Program version with patch suffix:

For the foreseeable future, version numbers will be of form x.yz, with x a 1-digit integer,
y an int having 3 digits or less, and z an optional alphabetic patch suffix. We choose these such that
retiming is only necessary between versions that differ in x or in the leading digit of y,
i.e. we'd need to regenerate .cfg files in going from version 2.9 to 3.0 or from 3.0 to 3.141,
but not between versions 3.0x and 3.0g or between 3.1 and 3.141.

This reduces the "retime?" decision in the cfgNeedsUpdating() function to a simple comparison
of the leading 3 characters of the two version strings in question.
*/
/* Dec 2014: Implement version numbering according to the scheme:
	Major index = year - 2000
	Minor index = release # of that year, zero-indexed.
A version suffix of x, y, or z following the above numeric index indicates an [alpha,beta,gamma] (experimental,unstable) code.
A third index following release # indicates a patch number relative to that release. No 3rd index can be read as "patch number 0".
*/
const char VERSION   [] = "21.0.2";

const char OFILE     [] = "results.txt";	/* ASCII logfile containing FINAL RESULT ONLY for each
											assignment - detailed intermediate results for each assignment
											are written to the exponent-specific STATFILE (see below). */
const char WORKFILE [] = "worktodo.txt";	/* File containing exponents to be tested. New exponents
											may be appended at will, while the program is running. */

const char MLUCAS_INI_FILE[] = "mlucas.ini";	/* File containing user-customizable configuration settings [currently unused] */

char CONFIGFILE[15];						/* Configuration File: contains allowed FFT lengths
											and allows user to control (at runtime, and in
											a modifiable way) which of a predefined set
											of FFT radices gets used for each runlength.
											This file is re-read after each checkpoint.
											File is named mlucas.cfg or fermat.cfg, depending
											on whether Mersenne or Fermat number test is being done. */

/* These are set at runtime, based on the exponent being processed. */
char STATFILE   [STR_MAX_LEN];	/* ASCII logfile for the current exponent */
char RESTARTFILE[STR_MAX_LEN];	/* Restart file name(s) */
uint64 KNOWN_FACTORS[40];	// Known prime-factors input to p-1 runs ... for now limit to 10 factors, each < 2^256
int INTERACT;
double AME,MME;			/* Avg and Max per-iteration fractional error for a given iteration interval */
uint32 AME_ITER_START;	/* Iteration # at which to start collecting RO Err data for AME & MME computation: */

// These externs declared in platform.h:
int MAX_THREADS = 0;		/* Max. allowable No. of threads. */
int NTHREADS = 0;			/* actual No. of threads. If multithreading disabled, set = 1. */

uint64 PMIN;		/* minimum exponent allowed */
uint64 PMAX;		/* maximum exponent allowed depends on max. FFT length allowed
					   and will be determined at runtime, via call to given_N_get_maxP(). */

/****** END(Allocate storage for Globals (externs)). ******/

#ifndef NO_USE_SIGNALS
	/*
	Async-signal-safe graceful-quit handler.

	The Dec-2021 "long-running jobs refuse to quit" instability, which is why savefile-on-interrupt
	was disabled, came from the old handler calling fprintf/sprintf and exit() - none of them
	async-signal-safe (signal-safety(7)). Delivered to an FFT worker already holding the malloc or
	stdio lock, it deadlocked; which thread got the signal is nondeterministic, hence the
	intermittency. It also raced the main thread for the shared cbuf.

	So this handler now only stores two volatile sig_atomic_t flags - the sole data a handler may
	safely touch - and everything else (messaging, the savefile write) is deferred to the main
	control loop, which polls MLUCAS_KEEP_RUNNING between mod-squarings. Nothing here can take a
	lock, so it is safe on whichever thread the kernel picks.
	*/
	void sig_handler(int signo)
	{
		MLUCAS_INTERRUPT_SIGNO = signo;	// Record which signal, for the main thread to report safely later
		MLUCAS_KEEP_RUNNING = 0;		// The main control loop polls this between iterations and quits gracefully
	}

	/*
	Install sig_handler for the graceful-quit signals. Called from the mod-squaring functions; the
	static guard makes it a no-op after the first call. plain signal() rather than sigaction()
	because a handler that only does two volatile stores gains nothing from sa_mask or SA_RESTART,
	and using one call everywhere leaves the four signals Windows lacks as the only #ifdef here.
	*/
	void mlucas_install_signal_handlers(void)
	{
		static int installed = 0;
		if(installed) return;
		installed = 1;

		if(signal(SIGINT , sig_handler) == SIG_ERR) fprintf(stderr,"Can't catch SIGINT.\n");
		if(signal(SIGTERM, sig_handler) == SIG_ERR) fprintf(stderr,"Can't catch SIGTERM.\n");
	#ifndef __MINGW32__
		if(signal(SIGHUP , sig_handler) == SIG_ERR) fprintf(stderr,"Can't catch SIGHUP.\n");
		if(signal(SIGALRM, sig_handler) == SIG_ERR) fprintf(stderr,"Can't catch SIGALRM.\n");
		if(signal(SIGUSR1, sig_handler) == SIG_ERR) fprintf(stderr,"Can't catch SIGUSR1.\n");
		if(signal(SIGUSR2, sig_handler) == SIG_ERR) fprintf(stderr,"Can't catch SIGUSR2.\n");
	#endif
	}
#endif

/****************/

/*
!...Code to test primality of Mersenne numbers, using arbitrary-precision (array-integer) arithmetic.
!   Author: Ernst W. Mayer.
!
!   Accomplishes the Mersenne-mod squaring via the weighted discrete Fourier transform technique
!   of Crandall and Fagin (Mathematics of Computation 62 (205), pp.305-324, January 1994; also
!   available online at http://www.faginfamily.net/barry/Papers/Discrete%20Weighted%20Transforms.pdf ).
!
!   For each binary exponent p, generates first p-2 terms of the Lucas-Lehmer sequence,
!
!       s(n+1) = s(n)**2 - 2, s(0) = 4
!
!   modulo N = 2^p - 1. If N divides s(p-2) (specifically, the (p-2)th residue == 0 modulo N), N is prime.
!
!   See https://www.mersenneforum.org/mayer/README.html for build instructions, recent revision history
!   of the code and a summary of what has been changed/added/deleted in the latest release.
!
!***TO DO LIST:
!
!   Performance-related:
!   (0) Continue to improve cache/TLB behavior of code. This should include the following enhancements at a minimum:
!
!    - Extend block-FFT strategy to include more than just the initial FFT pass, thus allowing the blocks
!      to be smaller than n/radix(pass 1). This should help at very large runlengths and on systems with
!      small L1 caches.
!
!   (1) Continue to optimize SIMD assembler; add support for next-gen AVX512 vector instructions.
!
!   (2) Implement hybrid complex floating-point FFT with a modular complex (i.e. Gaussian integer) transform
!       over a suitable Galois field GF(Mp^2), where Mp = 2^31 - 1. Based on vector integer-math capabilities of
!       current bleeding-edge x86 processors, p = 31 is the prime candidate (pun intended).
!       For background on the mathematics, see Richard Crandall's preprint, "Integer convolution via split-radix fast
!       Galois transform", freely available at: http://academic.reed.edu/physics/faculty/crandall/papers/confgt.pdf .
!
!   Functionality-related:
!   (*) P-1 factoring module (together with hand-rolled subquadratic, memory-efficient GCD)
!   (*) An (optional) GUI would be nice...
!
!
!***ACKNOWLEDGEMENTS: special thanks are due to the following people:
!
!  * Richard Crandall and Barry Fagin - for the discrete weighted transform.
!
!  * Peter Montgomery - for help with theoretical and implementation questions,
!    loan of his fast factoring code, and for testing early versions of the program on his SGI
!    (and uncovering several compiler bugs along the way).
!
!  * Luke Welsh - for historical perspective, und besonders fu"r das Max und Moritz Weissbier Glas.
!
!  * George Woltman - for organizing the Great Internet Mersenne Prime Search,
!    and for freely sharing his time and keen computational insights.
!
!  * Scott Kurowski - for the GIMPS PrimeNet server.
!
!  * Jason Papadopoulos - for his valuable perspectives regarding FFT machine
!    implementations and algorithmic optimization for various machine architectures.
!
!  * Guillermo Ballester Valor - for many interesting discussions on optimization
!       and useful suggestions for improving the code.
!
!  * John Pierce - for hosting the ftp archive on his hogranch.com server for many years.
!
!  * David Stanfill - for generous access to high-end Xeon server machinery and for hosting the "GIMPS KNL".
!
!    ...as well as the numerous people who have been kind enough to try the code out
!    and send timings, compiler options for various architectures and suggestions
!    for improvement.
!
!***For UPDATES, PATCHES and USAGE INSTRUCTIONS, see
!
!    https://www.mersenneforum.org/mayer/README.html
!
!***Send QUESTIONS, COMMENTS or SUGGESTIONS to me at <ewmayer@aol.com>.
!
!    Alright, let's go hunt for some primes!
!
*/

// Mod-2^64 sum of elements of uint64 array a[] ... in the context of the G-checkproduct integrity
// checking we send it a double-float array treated as a uint64 one via type-punning cast of a[]:
uint64 sum64(uint64 a[], uint32 n) {
	uint32 i;
	uint64 sum = 0ull;
	for(i = 0; i < n; i++)
		sum += a[i];
	return sum;
}

// Simple majority-vote consensus:
uint64 consensus_checksum(uint64 s1, uint64 s2, uint64 s3) {
	if(s1 == s2) return s1;
	if(s1 == s3) return s1;
	if(s2 == s3) return s2;
	return 0;
}

/* The return value here is considered as consisting of bytewise subfields. The lowest byte contains
one of the error codes declared in Mdata.h (or 0 if successful exit); the upper bytes should only be nonzero
for certain specific value of the lowest-order byte, as indicated in Mdata.h:
*/
uint32	ernstMain
(
	int		mod_type,
	int		test_type,
	uint64	exponent,
	uint32	fft_length,
	int		radix_set,
	uint32	maxFFT,
	uint32	iterations,	/* Use to store log2[max factor depth] in TF mode; ignore in p-1 mode */
	uint64	*sh0,	/* Reference/Computed mod-(2^64) residue */
	uint64	*sh1,	/* Reference/Computed Selfridge/Hurwitz Residue mod 2^35-1 */
	uint64	*sh2,	/* Reference/Computed Selfridge/Hurwitz Residue mod 2^36-1 */
	int		scrnFlag,
	double	*runtime
)
{
	int resFlag = 0;
/*...Various general run parameters.. */
	uint32 timing_test_iters = 0;
/*...scalars and fixed-size arrays...	*/
	uint32 i,j,k = 0;
	/* TODO: some of these need to become 64-bit: */
	uint32 dum = 0,findex = 0,ierr = 0,ilo = 0,ihi = 0,iseed,isprime,kblocks = 0,maxiter = 0,n = 0,npad = 0;
#if USE_FFTLEN_REVERSION
	uint32 fft_reversion_kblocks = 0;	// in-use FFT length saved before a per-checkpoint FFT-length-reversion attempt (0 = none in progress)
#endif
	uint64 itmp64,cy, s1 = 0ull,s2 = 0ull,s3 = 0ull;	// s1,2,3: Triply-redundant whole-array checksum on b,c-arrays used in the G-check
	uint32 mode_flag = 0, first_sub = 0, last_sub;
	/* v21: End-of-run Gerbicz check. The regular check only fires at multiples of ITERS_BETWEEN_GCHECKS,
	which maxiter (= p for a Mersenne PRP, = 2^m-1 for a Pepin test) never is, so the tail of every run
	went unchecked. gchk_final is set when the checkproduct receives its last update of the run; gchk_iter
	is the iteration count that update corresponds to, and gchk_first_sub the first_sub value in effect at
	that point (needed for the [d] mode_flag, since the update may not be in the final iteration interval).
	gchk_nfail bounds the retry count, so a persistent (non-transient) final-check failure cannot spin: */
	uint32 gchk_final = FALSE, gchk_iter = 0, gchk_first_sub = 0, gchk_nfail = 0, gchk_fail_iter = 0, loop_exit = 0;
	/* v21: LL Jacobi-check state (cf. jacobi_check()). do_jcheck: enabled for this assignment. jchk_tlast/jchk_tdur:
	wall time of, and taken by, the previous check - the next waits JACOBI_CHECK_HOURS and at least 100x jchk_tdur, so the
	check never exceeds ~1% of the run however slow the host. jchk_nfail: consecutive failures; selects the rollback
	target (p/q, then .J, then .J1, then scratch) and bounds the retries. jchk_file: position in that chain during a
	restart-file read. jchk_passed: this checkpoint passed, so the .J/.J1 files get updated after the p/q write: */
	int do_jcheck = FALSE, jchk_passed = FALSE, jchk_file = 0, jsym = 0;
	uint32 jchk_nfail = 0, jchk_fail_iter = 0;	// jchk_fail_iter: iteration of the last failed check; a pass at or beyond it clears the count
	double jchk_tlast = 0.0, jchk_tdur = 0.0, jchk_tsec = 0.0;
	char jchk_fname[STR_MAX_LEN];
	/* Exponent of number to be tested - note that for trial-factoring, we represent p
	strictly in string[STR_MAX_LEN] form in this module, only converting it to numeric
	form in the factoring module. For all other types of assignments uint64 should suffice: */
	uint64 p = 0, i1,i2,i3, rmodb,mmodb;
	uint32 nbits_in_p = 0, nfac, nfld = 0, residue_type = 0;
	/* Res64 and Selfridge-Hurwitz residues: */
	uint64 Res64, Res35m1, Res36m1;
/*...Known Mersenne prime exponents. This array must be null-terminated.	*/
	// Dec 2018: Including M51, there are (31, 19) p = 1,3 (mod 4), resp., vs (25.8, 24.5) predicted
	// (for p < 10^8) by the Lenstra/Wagstaff heuristic (cf. est_num_mp_in_interval() in util.c):
	const uint32 knowns[] = {2,3,5,7,13,17,19,31,61,89,107,127,521,607,1279,2203,2281,3217,4253,4423,9689,9941,11213,19937,21701	// M#1-25
		,23209,44497,86243,110503,132049,216091,756839,859433,1257787,1398269,2976221,3021377,6972593,13466917,20996011		// M#26-40
		,24036583,25964951,30402457,32582657,37156667,42643801,43112609,57885161,74207281,77232917,82589933,136279841,0x0};	// M#41-52

/*...What a bunch of characters...	*/
	char *cptr = 0x0, *endp, gcd_str[STR_MAX_LEN], aid[33] = "\0";	// 32-hexit Primenet assignment id needs 33rd char for \0
	// Used to bound optional-numeric-field parsing in PRP|Pminus1 assignment lines to precede any trailing known-factors list:
	char *num_end = 0x0, *kf_start = 0x0, *tsv_ptr = 0x0;
/*...initialize logicals and factoring parameters...	*/
	int restart = FALSE, use_lowmem = 0, check_interval = 0;
	uint32 gcheck_passed_ihi = 0;	// Iteration of the last Gerbicz check that passed; only that state may go to the .G file

#if INCLUDE_TF
	uint32 bit_depth_todo = 0;
	uint64 factor_k_start = 0;
	uint32 factor_pass_start = 0, factor_pass_hi = 0;
	double log2_min_factor = 0, log2_max_factor = 0;
#endif
	double tests_saved = 0.0;	// v21: make this a dfloat to allow fractional-parts
	uint32 pm1_done = FALSE, split_curr_assignment = FALSE, s2_continuation = FALSE, s2_partial = FALSE;
	uint32 curr_assignment_found = FALSE;	// v21: TRUE once the just-completed assignment line is located in the workfile
	uint32 pm1_bigstep = 0, pm1_stage2_mem_multiple = 0, psmall = 0;
/*...allocatable data arrays and associated params: */
	static uint64 nbytes = 0, nalloc = 0, arrtmp_alloc = 0, s1p_alloc = 0;
	static double *a_ptmp = 0x0, *a = 0x0, *b = 0x0, *c = 0x0, *d = 0x0, *e = 0x0;
	/* v21: Gerbicz check for p-1 stage 1 (cf. the long comment at the DO_GCHECK setting below): u0[] = the residue the
	current check-product epoch started from, kept in pure-integer form; g2[] = scratch for the 3^C correction factor;
	gchk_bits[] = the multiply-by-base bit array the correction powering and the check-product squarings run against
	in place of the live stage 1 exponent bits. Allocated only for p-1 with the Gerbicz arrays available: */
	static double *pm1g_ptmp = 0x0, *u0 = 0x0, *g2 = 0x0, *g3 = 0x0;	static uint32 pm1g_nalloc = 0, g3_L = 0;	// g3 = FFT(3^(2^L)), valid while g3_L == L
	uint64 gchk_H = 0ull;
	static uint64 *gchk_bits = 0x0, *gchk_bits_ptmp = 0x0;	static uint32 gchk_bits_len = 0;
	uint64 *bmb_save = 0x0;	// Saved BASE_MULTIPLIER_BITS pointer across the swaps
	// uint64 scratch array and 4 pointers used to store cast-to-(uint64 *) version of above b,c,d,e-pointers
	static uint64 *arrtmp = 0x0, *b_uint64_ptr = 0x0, *c_uint64_ptr = 0x0, *d_uint64_ptr = 0x0, *e_uint64_ptr = 0x0;

/*...time-related stuff. clock_t is typically an int (signed 32-bit)
	and a typical value of CLOCKS_PER_SEC (e.g. as defined in <machine/machtime.h>
	on Alpha TruUnix) is 1000000, so we should accumulate clock_t-stored time
	differences at least roughly every half hour (preferably every second or so)
	to avoid weirdness due to flipping of the sign bit or integer overflow.
*/
	/*clock_t clock1, clock2;	Moved these to [mers|fermat]_mod_square.c */
	double tdiff,tdif2;
  #define SIZE 256
	time_t calendar_time;
	struct tm *local_time, *gm_time;
	char timebuffer[SIZE];

/*...entry point for one or more Lucas-Lehmer tests is here.	*/
	MODULUS_TYPE = mod_type;
	TEST_TYPE = test_type;
	INTERACT = FALSE;

RANGE_BEG:

	p = 0ull; ierr = 0;
	USE_SHORT_CY_CHAIN = 0;		// v19: Reset carry-chain length fiddler to default (faster/lower-accuracy) at start of each run:
	ROE_ITER = 0; ROE_VAL = 0.0;
	NERR_GCHECK = NERR_ROE = NERR_JACOBI = 0;	// v20: Add counters for Gerbicz-check errors and dangerously high ROEs encountered
								// during test - if a restart, will re-read actual cumulative values from checkpoint file.
	gchk_final = FALSE; gchk_nfail = 0; gchk_fail_iter = 0;	// v21: End-of-run G-check state. Reset here, i.e. once per assignment - NOT on the
										// READ_RESTART_FILE rollback path, else a repeating failure could retry without bound.
	jchk_nfail = 0; jchk_fail_iter = 0; jchk_file = 0; jchk_passed = FALSE; jchk_tdur = 0.0; jchk_tlast = getRealTime();	// v21: ditto for the Jacobi check
	g3_L = 0;	// v21: g3 = FFT(3^(2^L)) depends on the modulus, so a new assignment recomputes it even at the same FFT length
	ITERS_BETWEEN_GCHECK_UPDATES = 1000; ITERS_BETWEEN_GCHECKS = 1000000;	// v21: a p-1 assignment may have changed these (GerbiczCheckInterval); PRP uses the fixed defaults
	// Clear out any FFT-radix or known-factor data that might remain from a just-completed run:
	for(i = 0; i < 10; i++) { RADIX_VEC[i] = 0; }
	nfac = 0; mi64_clear(KNOWN_FACTORS,40);
	NRADICES = 0;
	RESTARTFILE[0] = STATFILE[0] = '\0';
	restart = FALSE;
	B1 = 0; B2 = B2_start = 0ull; gcd_str[0] = '\0'; split_curr_assignment = s2_continuation = s2_partial = FALSE;
	pm1_bigstep = pm1_stage2_mem_multiple = psmall = 0;

	// Check for user-set value of various flags. Failure-to-find-or-parse results in isNaN(dtmp) = TRUE, print nothing in that case:
	double dtmp = mlucas_getOptVal(MLUCAS_INI_FILE,"LowMem");
	if(dtmp != 0) {
		if(dtmp != dtmp) {	// isNaN is C99, want something that also works on pre-C99 platforms
			sprintf(cbuf,"User did not set LowMem in %s ... allowing all test types.\n",MLUCAS_INI_FILE);
		} else if(dtmp == 1) {
			sprintf(cbuf,"User set LowMem = 1 in %s ... this allows PRP-testing but excludes p-1 stage 2.\n",MLUCAS_INI_FILE);	use_lowmem = 1;
		} else if(dtmp == 2) {
			sprintf(cbuf,"User set LowMem = 2 in %s ... this excludes both PRP-testing and p-1 stage 2.\n",MLUCAS_INI_FILE);	use_lowmem = 2;
		} else {
			sprintf(cbuf,"User set unsupported value LowMem = %f in %s ... ignoring.\n",dtmp,MLUCAS_INI_FILE);
		}
		mlucas_fprint(cbuf,1);
	}
	dtmp = mlucas_getOptVal(MLUCAS_INI_FILE,"CheckInterval");
	if(dtmp != 0) {
		if(dtmp != dtmp) {
			sprintf(cbuf,"User did not set CheckInterval in %s ... using default.\n",MLUCAS_INI_FILE);
		} else if(dtmp < 1000 || dtmp > 1000000) {
			sprintf(cbuf,"User set CheckInterval = %f in %s ... values < 10^3 or > 10^6 are not supported, ignoring.\n",dtmp,MLUCAS_INI_FILE);
		} else if(DNINT(dtmp) != dtmp) {
			sprintf(cbuf,"User set non-whole-number CheckInterval = %f in %s ... ignoring.\n",dtmp,MLUCAS_INI_FILE);
		} else {
			sprintf(cbuf,"User set CheckInterval = %d in %s.\n",(int)dtmp,MLUCAS_INI_FILE);	check_interval = (int)dtmp;
		}
		mlucas_fprint(cbuf,1);
	}
	// v21: LL Jacobi residue check controls - cf. jacobi_check(). Defaults re-established before each read so an
	// entry removed from the file between assignments does not linger:
	JACOBI_CHECK = TRUE;	JACOBI_CHECK_HOURS = 12.0;
	dtmp = mlucas_getOptVal(MLUCAS_INI_FILE,"JacobiCheck");
	if(dtmp == dtmp) {	// NaN means "not set" - keep the default
		if(dtmp == 0.0 || dtmp == 1.0) {
			JACOBI_CHECK = (int)dtmp;
			sprintf(cbuf,"User set JacobiCheck = %d in %s.\n",JACOBI_CHECK,MLUCAS_INI_FILE);
		} else {
			sprintf(cbuf,"User set unsupported value JacobiCheck = %f in %s ... must be 0 or 1, ignoring.\n",dtmp,MLUCAS_INI_FILE);
		}
		mlucas_fprint(cbuf,1);
	}
	dtmp = mlucas_getOptVal(MLUCAS_INI_FILE,"JacobiCheckHours");
	if(dtmp == dtmp) {
		if(dtmp < 0.0 || dtmp > 8760.0) {
			sprintf(cbuf,"User set JacobiCheckHours = %f in %s ... must be in [0, 8760], ignoring.\n",dtmp,MLUCAS_INI_FILE);
		} else {
			JACOBI_CHECK_HOURS = dtmp;
			sprintf(cbuf,"User set JacobiCheckHours = %g in %s%s.\n",dtmp,MLUCAS_INI_FILE,(dtmp == 0.0) ? " (Jacobi check at every checkpoint)" : "");
		}
		mlucas_fprint(cbuf,1);
	}
	PM1_GCHECK_INTERVAL = 0;
	dtmp = mlucas_getOptVal(MLUCAS_INI_FILE,"GerbiczCheckInterval");
	if(dtmp == dtmp) {
		if(dtmp < 10000.0 || dtmp > 1.0e9 || DNINT(dtmp) != dtmp) {
			sprintf(cbuf,"User set GerbiczCheckInterval = %f in %s ... must be a whole number in [10^4, 10^9], ignoring.\n",dtmp,MLUCAS_INI_FILE);
		} else {
			PM1_GCHECK_INTERVAL = (int)dtmp;
			sprintf(cbuf,"User set GerbiczCheckInterval = %d in %s (applies to p-1 stage 1).\n",PM1_GCHECK_INTERVAL,MLUCAS_INI_FILE);
		}
		mlucas_fprint(cbuf,1);
	}
	if(JACOBI_CHECK && !jacobi_check_available()) {
		sprintf(cbuf,"WARN: The Jacobi residue check needs Mlucas built against GMP >= 5.1 ... disabling it for this run.\n");
		mlucas_fprint(cbuf,1);	JACOBI_CHECK = FALSE;
	}

/*  ...If multithreading enabled, set max. # of threads based on # of available (logical) processors,
with the default #threads = 1 and affinity set to the first logical core this process is permitted to
use, unless user overrides those via -nthread or -cpu:
*/
#ifdef MULTITHREAD

  #ifdef USE_OMP
	// OpenMP not currently supported (attempting to build with this #define enabled barfs in
	// preprocessing via #error in platform.h), this is merely placeholder for possible future use:
	ASSERT(MAX_THREADS = omp_get_num_procs(), "Illegal #Cores value stored in MAX_THREADS");
  #elif(defined(USE_PTHREAD))
	ASSERT(MAX_THREADS =     get_num_cores(), "Illegal #Cores value stored in MAX_THREADS");
  #else
	#error Unrecognized multithreading model!
  #endif
	// MAX_THREADS based on number of processing cores will most often be a power of 2, but don't assume that.
	ASSERT(MAX_THREADS > 0,"MAX_THREADS must be > 0");
	ASSERT(MAX_THREADS <= MAX_CORES,"MAX_THREADS exceeds the MAX_CORES setting in Mdata.h .");

	if(!NTHREADS) {
		NTHREADS = 1;
		fprintf(stderr,"No CPU set or threadcount specified ... running single-threaded.\n");
		// Use the same affinity-setting code here as for the -cpu option, but simply for the first
		// NTHREADS cores of this process's inherited CPU-affinity mask (= cores [0:NTHREADS-1] unless
		// that mask has been restricted by taskset/numactl/systemd/a batch scheduler):
		setDefaultAffinity(NTHREADS);
	} else if(NTHREADS > MAX_CORES) {
		sprintf(cbuf,"ERROR: NTHREADS = %d exceeds the MAX_CORES setting in Mdata.h = %d\n", NTHREADS, MAX_CORES);
		ASSERT(0, cbuf);
	} else {	// In timing-test mode, allow #threads > #cores
		if(NTHREADS > MAX_THREADS) {
			fprintf(stderr,"WARN: NTHREADS = %d exceeds number of cores = %d\n", NTHREADS, MAX_THREADS);
		}
		fprintf(stderr,"NTHREADS = %d\n", NTHREADS);
	}

#else

		MAX_THREADS = NTHREADS = 1;

#endif	// #ifdef MULTITHREAD ?

	/* Make number of iterations between checkpoints dependent on #threads -
	don't want excessively frequent savefile writes, at most 1 or 2 an hour is needed:
	*/
// Oct 2021: Allow this to be set via CheckInterval option in mlucas.ini and read at program-start time,
// albeit for PRP-tests subject to constraints related to Gerbicz checking:
	if(!check_interval) {
		if(NTHREADS > 4)
			ITERS_BETWEEN_CHECKPOINTS = 100000;
		else
			ITERS_BETWEEN_CHECKPOINTS =  10000;
	} else if(check_interval < 1000) {
		ASSERT(0,"User-set value of check_interval must >= 1000.");
	} else
		ITERS_BETWEEN_CHECKPOINTS = check_interval;

	fprintf(stderr,"Setting ITERS_BETWEEN_CHECKPOINTS = %u.\n",ITERS_BETWEEN_CHECKPOINTS);

	i = ITERS_BETWEEN_GCHECKS;
	j = ITERS_BETWEEN_GCHECK_UPDATES;
	ASSERT(i == j*j, "#iterations between Gerbicz-checksum updates must = sqrt(#iterations between residue-integrity checks)");
	// v19: If PRP test, make sure Gerbicz-checkproduct interval divides checkpoint-writing one.
	// If not true, merely warn here because user may be doing LL/DC/p-1 and not PRP-tests:
	k = ITERS_BETWEEN_CHECKPOINTS;
	if(i%k != 0 || k%j != 0)
		fprintf(stderr,"WARN: G-checkproduct update interval must divide savefile-update one, which must divide the G-check interval ... this will trigger an assertion-exit if a PRP-test is attempted.");

	// Alloc bitwise multiply-by-base array, needed to support P-1 factoring and PRP testing:
	if(!BASE_MULTIPLIER_BITS) {
		j = ((ITERS_BETWEEN_CHECKPOINTS+63) >> 6) + 1;	// Add 1 pad element in case compiler does not 64-bit align
		BASE_MULTIPLIER_BITS = ALLOC_UINT64(BASE_MULTIPLIER_BITS, j);	if(!BASE_MULTIPLIER_BITS){ sprintf(cbuf, "ERROR: unable to allocate BASE_MULTIPLIER_BITS array in main.\n"); fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf); }
		BASE_MULTIPLIER_BITS = ALIGN_UINT64(BASE_MULTIPLIER_BITS);	ASSERT(((intptr_t)BASE_MULTIPLIER_BITS & 63) == 0x0,"BASE_MULTIPLIER_BITS[] not aligned on 64-byte boundary!");
		for(i = 0; i < j; i++) { BASE_MULTIPLIER_BITS[i] = 0ull; }	// v20: Init = 0 here, in case we jump directly into p-1 stage 2 on restart
	}

	/* Look for work file...	*/
 fp = 0x0;
	if (!exponent || (exponent!=0 && fft_length!=0 && iterations==0)) {
		fprintf(stderr," looking for %s file...\n",WORKFILE);
		fp = mlucas_fopen(WORKFILE, "r");
	}

	/***********************************************************************************/
	/* Automated exponent-dispatch mode - Note that in the assignment-syntax comments, */
	/* <> and [] mean required and optional arguments, respectively:                   */
	/***********************************************************************************/
	if (fp) {
		fprintf(stderr," %s file found...reading next assignment...\n",WORKFILE);

	  read_next_assignment:	// Read first line of worktodo.ini file into 1K character array:
		if(!fgets(g_in_line, sizeof(g_in_line), fp)) {
			fprintf(stderr,"Hit EOF while attempting to read next line of worktodo ... quitting.\n");
			exit(0);
		}
		fprintf(stderr," %s entry: %s\n",WORKFILE,g_in_line);
		strncpy(CURR_WORKLINE, g_in_line, sizeof(CURR_WORKLINE)-1);	CURR_WORKLINE[sizeof(CURR_WORKLINE)-1] = '\0';
		/* Skip any whitespace at beginning of the line: */
		char_addr = g_in_line;
		while(isspace((unsigned char)*char_addr)) {
			++char_addr;
		}
		// v20.1.1: Parse all lines whose 1st non-WS char is alphabetic; print "Ignoring (copy of workfile line)" for all entries not so.
		// NB: Discontinue support for numeric leading char, i.e. Mersenne-exponent-only legacy format:
		if(!isalpha((unsigned char)*char_addr)) {
			fprintf(stderr," Leading non-WS char of %s entry is not alphabetic ... skipping to next entry.\n",WORKFILE);
			goto read_next_assignment;
		}

		// Otherwise assume Prime95-style ini file format, with a possible modulus-specific leading keyword;
		// Default "Test=" means Mersenne, unless "Test" preceded by an explicit modulus-type string:
		MODULUS_TYPE = MODULUS_TYPE_MERSENNE;
		/* Syntax accepted for PRP|PRPDC assignment lines, per Prime95/PrimeNet (cf. commonc.c parseLine()
		at https://github.com/primesearch/Prime95 ):

			{PRP|PRPDC}=[AID,]k,b,n,c[,how_far_factored,tests_saved[,base,residue_type]][,known_factors]

		[AID,] is an optional 32-hexit assignment ID (or the literal string "n/a"); k,b,n,c are always
		present. After that, PrimeNet may abbreviate the line by omitting the how_far_factored,tests_saved
		pair (and, with it, the base,residue_type pair) entirely: only 0, 2, or 4 of those four numeric
		fields may be present, never 1 or 3. Missing fields default to how_far_factored = unknown,
		tests_saved = 0, base = 3, and residue_type = 5 if a known_factors list is supplied, else 1.
		Finally, an optional known_factors list, a comma-separated list of factors bracketed in double
		quotes, may follow, e.g.:

			PRP=<AID>,1,2,16582879,-1,"1628121653153521"

		is a legal abbreviated-form PRP-CF assignment with how_far_factored, tests_saved, base and
		residue_type all defaulted.

		Re. the recently-added-to-Primenet PRP assignment type, On Dec 19, 2017, at 5:07 PM, George Woltman wrote:

		In "PRP=[aid],1,2,75869377,-1,75,0,3,4"		([aid] stands for an optional 32-hexit assignment ID)
			The first four (numeric) values are k,b,n,c as in modulus = k*b^n + c
			75 is how far factored
			0 is the number of PRP tests that will be saved if P-1 is done and finds a factor
			3 is the PRP base		(used for the first-time test)
			4 is the residue type	(used for the first-time test)

		You should only need to support residue types 1 and 5, which are identical if there are no cofactors
		(==> in JSON-result, return residue type 1).

		Example:	PRP=C42540C352E54E906108D48FA5D89488,1,2,80340397,-1,75,0,3,1
		means a PRP test of 1.2^80340397-1 = M80340397, TFed to 2^75 (ignore), 0 saved tests (ignore), PRP base 3 and type 1.

		EWM: The above are PRP-DCs ... first-time tests lack the last 2 numeric args above,
		and default to base = 3, residue type 1. Further, there is also a PRPDC= format for such.
		PRP-CF (Mersenne-cofactor-PRP tests) have same format as PRP, but append one or more known factors:

			PRP=[aid],1,2,3215747,-1,99,0,3,1,"4457025343,185822885311153245017"
		[EWM: F25 cofactor-test:
			PRP=n/a,1,2,33554432,+1,99,0,3,5,"2170072644496392193"
		]
		Ref. for residue type definitions: https://www.mersenneforum.org/showthread.php?p=468378#post468378
		George: "There are (at least) 5 PRP residue types:
																		EWM: Needed LR-binary-modpow modmul sequence, N = M(p) = 2^p-1 = [p binary ones],
																		initial seed x = a, and example final result for a = 3 and M(23) (not prime), M(31) (prime):
																													p = 23	p = 31	bc code:
			1: Fermat PRP. N is PRP if a^(N-1) = 1 mod N				p-1 (x = a.x^2), followed by one (x = x^2)	5884965	+1	m = 2^p-1; x = a = 3; for(i = 0; i < (p-2); i++) { x = a*x^2 % m; }; x = x^2 % m; x
			2: SPRP variant, N is PRP if a^((N-1)/2) = +/-1 mod N		p-1 (x = a.x^2)								7511964	-1	m = 2^p-1; x = a = 3; for(i = 0; i < (p-2); i++) { x = a*x^2 % m; }; x
			3: Fermat PRP variant. N is PRP if a^(N+1) = a^2 mod N		p   mod-squarings (x = x^2)					2633043	 9	m = 2^p-1; x = a = 3; for(i = 0; i < p; i++) { x = x^2 % m; }; x
			4: SPRP variant. N is PRP if a^((N+1)/2) = +/-a mod N		p-1 mod-squarings (x = x^2)					5758678	-3	m = 2^p-1; x = a = 3; for(i = 0; i < (p-1); i++) { x = x^2 % m; }; x
			5: Fermat PRP cofactor variant, N/d is PRP if a^(N-1) = a^d mod N/d

		I encourage programs to return type 1 residues as that has been the standard for prime95, PFGW, LLR for many years."

		EWM: Note for PRP w/Gerbicz-check we need a mod-squaring-only sequence, so we *compute* type 3, but then do a
		mod-div-by-scalar to get a^(N-1) mod N from a^2 mod N and *report* the resulting type 1 residue to the server.
		Example:
			Compute type 3 (Fermat-PRP) residue for N = M(23) using p = 23 mod-squarings of initial seed a = 3, yielding R3 = 2633043.
		Now we need to mod-divide by a^2 = 9 to get R1, which amounts to finding R1 such that a^2*R1 == R3 (mod N). 2 options here:

		1: Compute the inverse of a^2 (mod N) = 1864135, R1 = (a^-2)*R3 (mod N) = 5884965 .

		2: Find a small multiplier k such that R3 + k*N is divisible by a^2 = 9. Using trial and error starting from k = 0:
			k	R3 + k*N (mod 9)
			--	-------
			0	3
			1	7
			2	2
			3	6
			4	1
			5	5
			6	0, so R1 = (R3 + 6*N)/9 = 5884965 .
		More cleverly, we compute R3 == 3 (mod 9) and N == 4 (mod 9), so we want to solve 3 + 4*k == 0 (mod 9) for the index k.
		That can be done by simply rearranging to 4*k == -3 (mod 9), then finding inverse of 4 (mod 9) and multiplying both sides
		by that (mod 9) to get k. Note the difference between this mod-inverse computation and the one in option [1]: This one is
		not the mod-inverse w.r.to N, it's one w.r.to a^2, which is tiny compared to N.
			Calling that with args x = 4, n = 9 gives our k = -3*modinv(4,9) = -3*-2 = 6, same as the above trial-and-error approach.
		*/
		if((char_addr = strstr(g_in_line, "PRP")) != 0)	// This also handles the PRPDC= format
		{
			TEST_TYPE = TEST_TYPE_PRP;
			char_addr += 3;
			// Check [k,b,n,c] portion of g_in_line:
			cptr = check_kbnc(char_addr, &p);
			ASSERT(cptr != 0x0, "[k,b,n,c] portion of g_in_line fails to parse correctly!");
			// The optional known-factors list, if present, is always introduced by a double-quote; since the
			// numeric fields never contain one, strchr() locates it directly. Finding it up front keeps a
			// comma embedded in "factor1,factor2,..." from being mistaken for a numeric-field separator below.
			// num_end marks the end of the numeric region: the ',' that introduces the factors list (so that
			// separating comma is itself excluded; any whitespace between it and the '"' is skipped), or the
			// end of the line if there is no factors list:
			if((kf_start = strchr(cptr, '\"')) != 0x0) {
				for(num_end = kf_start; num_end > cptr && isspace((unsigned char)num_end[-1]); --num_end) {}
				if(num_end > cptr && num_end[-1] == ',') --num_end;
			} else
				num_end = cptr + strlen(cptr);
			// Count the optional numeric fields between [k,b,n,c] and any known-factors list - PrimeNet's
			// abbreviated PRP format allows exactly 0, 2 (how_far_factored,tests_saved), or 4 of these
			// (adding base,residue_type), never 1 or 3. Each field is comma-introduced and lies before num_end:
			nfld = 0;
			for(char_addr = cptr; (char_addr = strchr(char_addr, ',')) != 0x0 && char_addr < num_end; ++char_addr) { ++nfld; }
			if(nfld != 0 && nfld != 2 && nfld != 4) {
				snprintf(cbuf,sizeof(cbuf),"ERROR: PRP assignment line must have 0, 2, or 4 optional numeric fields between [k,b,n,c] and any known-factors list, found %u!\n",nfld);
				ASSERT(0,cbuf);
			}
			// Defaults for the fields PrimeNet is allowed to omit:
			TF_BITS = 0xffffffff; tests_saved = 0.0; PRP_BASE = 3; residue_type = kf_start ? 5 : 1;
			// nfld (validated above) guarantees the counted fields precede any factors list, so the plain
			// strchr()s below only ever land on numeric-field separators, never a factors-list comma:
			if(nfld >= 2) {
				// how_far_factored and "# of PRP tests that will be saved if P-1 is done and finds a factor":
				char_addr = strchr(cptr, ',');	ASSERT(char_addr != 0x0, "Expected ',' not found before TF_BITS field!");
				TF_BITS = strtoul(char_addr+1, &cptr, 10);
				char_addr = strchr(cptr, ',');	ASSERT(char_addr != 0x0, "Expected ',' not found after TF_BITS field in assignment-specifying line!");
				tsv_ptr = char_addr+1;	// leftmost char of tests_saved field, which we will overwrite with 0 if a p-1 assignment is split off
				tests_saved = strtod(tsv_ptr, &cptr);	endp = cptr;	// endp: to-be-appended leftover portion, if we split off a p-1 assignment below
				if(tests_saved < 0 || tests_saved > 2) {
					sprintf(cbuf, "ERROR: the specified tests_saved field [%10.5f] should be in the range [0,2]!\n",tests_saved);	ASSERT(0,cbuf);
				}
			}
			pm1_done = (tests_saved == 0);
			// If there is still factoring remaining to be done, modify the assignment type appropriately.
			if(!pm1_done) {
				// Create p-1 assignment, then edit original assignment line appropriately
				TEST_TYPE = TEST_TYPE_PM1;
				kblocks = get_default_fft_length(p);
				ASSERT(pm1_set_bounds(p, kblocks<<10, TF_BITS, tests_saved), "Failed to set p-1 bounds!");
				// Format the p-1 assignment into cbuf - use cptr here, as need to preserve value of tsv_ptr:
				cptr = strstr(g_in_line, "=");	ASSERT(cptr != 0x0,"Malformed assignment!");
				cptr++;	while(isspace((unsigned char)*cptr)) { ++cptr; }	// Skip any whitespace following the equals sign
				if(is_hex_string(cptr, 32)) {
					strncpy(aid,cptr,32);	sprintf(cbuf,"Pminus1=%s,1,2,%" PRIu64 ",-1,%u,%" PRIu64 "\n",aid,p,B1,B2);	// If we get here, it's a M(p), not F(m)
				} else
					sprintf(cbuf,"Pminus1=1,2,%" PRIu64 ",-1,%u,%" PRIu64 "\n",p,B1,B2);
				// Copy up to the final (tests_saved) char of the assignment into g_cstr and append tests_saved = 0;
				// A properly formatted tests_saved field is 1 char wide and begins at the current value of tsv_ptr:
				i = tsv_ptr - g_in_line; strncpy(g_cstr,g_in_line, i); g_cstr[i] = '0'; g_cstr[i+1] = '\0';
				// Append the rest of the original assignment. If original lacked a linefeed, add one to the edited copy:
				strcat(g_cstr,endp);
				if(g_cstr[strlen(g_cstr)-1] != '\n') {
					strcat(g_cstr,"\n");
				}
				split_curr_assignment = TRUE;	// This will trigger the corresponding code following the goto:
				goto GET_NEXT_ASSIGNMENT;
			}
			// First-time-or-double-check PRP test, p-1 (if any) already done. base,residue_type fields,
			// if present, come next; any known-factors list is unaffected by whether they were given:
			if(nfld == 4) {
				// NB: Hit a gcc compiler bug (which left i = 0 for e.g. char_addr = ", 3 ,...") using -O0 here ... clang compiled correctly, as did gcc -O1:
				char_addr = strchr(cptr, ',');	ASSERT(char_addr != 0x0, "Expected ',' not found before PRP base field!");
				i = (int)strtol(char_addr+1, &cptr, 10); // PRP bases other than 3 allowed; see https://github.com/primesearch/Mlucas/issues/18 //	ASSERT(i == 3,"PRP-test base must be 3!");
				PRP_BASE = i;
				char_addr = strchr(cptr, ',');	ASSERT(char_addr != 0x0,"Expected ',' not found in assignment-specifying line!");
				i = (int)strtol(char_addr+1, &cptr, 10);	residue_type = i;
				ASSERT(residue_type == 1 || residue_type == 5,"Only PRP-tests of type 1 (PRP-only) and type 5 (PRP and subsequent cofactor-PRP check) supported!");
			}
			// Read in known prime-factors, if any supplied - resulting factors end up in KNOWN_FACTORS[]:
			if(kf_start)
				nfac = extract_known_factors(p,kf_start);
			// Use 0-or-not-ness of KNOWN_FACTORS[0] to differentiate between PRP-only and PRP-CF:
			if(KNOWN_FACTORS[0] != 0ull) {
				ASSERT(residue_type == 5,"Only PRP-CF tests of type 5 supported!");
				if (MODULUS_TYPE == MODULUS_TYPE_FERMAT) ASSERT(PRP_BASE == 3, "PRP-CF test base for Fermat numbers must be 3!");
			}
			TEST_TYPE = TEST_TYPE_PRP;
			goto GET_EXPO;
		}
		else if((char_addr = strstr(g_in_line, "Fermat")) != 0)
		{
			char_addr += 6;
			/* Look for comma following the modulus keyword and position next-keyword search right after it: */
			if(!STREQN(char_addr,",",1))
				ASSERT(0,"Expected ',' not found in input following modulus type specifier!");
			else
				char_addr++;

			MODULUS_TYPE = MODULUS_TYPE_FERMAT;
			PRP_BASE = 2;	// v20: Pépin test doesn't use this as the initial seed (that defaults to 3), but rather for the random-shift
							// offsets used to prevent the shift count from modding to 0 as a result of repeated doublings (mod 2^m)
		}
		/* "Mersenne" is the default and hence not required, but allow it: */
		else if((char_addr = strstr(g_in_line, "Mersenne")) != 0)
		{
			char_addr += 8;
			/* Look for comma following the modulus keyword and position next-keyword search right after it: */
			if(!STREQN(char_addr,",",1))
				ASSERT(0,"Expected ',' not found in input following modulus type specifier!");
			else
				char_addr++;
		}

		// Pépin tests are assigned via "Fermat,Test=<Fermat number index>", so catch this clause by starting new if/else()
		if((char_addr = strstr(g_in_line, "Test")) != 0)
		{
			TEST_TYPE = TEST_TYPE_PRIMALITY;
			char_addr +=  4;
		}
		else if((char_addr = strstr(g_in_line, "DoubleCheck")) != 0)
		{
			TEST_TYPE = TEST_TYPE_PRIMALITY;
			char_addr += 11;
		}
	#if INCLUDE_TF
		else if((char_addr = strstr(g_in_line, "Factor")) != 0)
		{
			TEST_TYPE = TEST_TYPE_TF;
			char_addr +=  6;
		}
	#endif
		/* 11/23/2020: George W. re. p-1 assignment formats:
		"There is no documentation on the worktodo lines (except the source code):

			Pminus1=[aid,]k,b,n,c,B1,B2[,TF_BITS][,B2_start][,known_factors]	(,-separated list of known factors bookended with "")
			Pfactor=[aid,]k,b,n,c,TF_BITS,ll_tests_saved_if_factor_found

		(***EWM: Mlucas v20 converts PRP-with-(p-1)-needed assignments to paired Pminus1|PRP
			assignments to support the fused (p-1)-S1|First-part-of-PRP-test algorithm. ***)

		A tests_saved value of 0.0 will bypass any P-1 factoring. The PRP residue type is defined in primenet.h .
		AFAIK, the server issues Pfactor= lines not Pminus1= lines."
		*/
		// Use case-insensitive analog of strstr, stristr():
		else if((char_addr = stristr(g_in_line, "pminus1")) != 0)
		{
			TEST_TYPE = TEST_TYPE_PM1;
			char_addr += 7;
			// Check [k,b,n,c] portion of g_in_line:
			cptr = check_kbnc(char_addr, &p);
			ASSERT(cptr != 0x0, "[k,b,n,c] portion of g_in_line fails to parse correctly!");
			ASSERT((char_addr = strstr(cptr, ",")) != 0x0 ,"Expected ',' not found in assignment-specifying line!");
			B1 = (uint32)strtoul (char_addr+1, &cptr, 10);
			ASSERT((char_addr = strstr(cptr, ",")) != 0x0 ,"Expected ',' not found in assignment-specifying line!");
			/* The C11 standard re. strtoull: "On success the function returns the converted integer as unsigned long long int type
			and sets endPtr to point to the first character after the input number. On failure it returns 0 and sets endPtr to
			point to NULL. It handles integer overflows efficiently and return ULONG_LONG_MAX on overflow."
			However, in gdb-under-Mac testing of a decimal-digit input > 2^64, I found it returned ULONG_LONG_MAX, but
			also set endPtr to point to the first character after the input, which leaves some ambiguity - what if the
			input was in fact == ULONG_LONG_MAX? We assume here that nobody will use a p-1 stage bound so large:
			*/
			B2 = (uint64)strtoull(char_addr+1, &cptr, 10);	ASSERT(B2 != -1ull, "strtoull() overflow detected.");
			// Locate any trailing known-factors list (always introduced by a double-quote) before parsing the
			// optional TF_BITS,B2_start fields, so a comma embedded in "factor1,factor2,..." can never be
			// mistaken for one of their separators. num_end marks the end of the numeric region (the ',' that
			// introduces the factors list, itself excluded, with any whitespace before the '"' skipped), or the
			// end of the line if there is no such list:
			if((kf_start = strchr(cptr, '\"')) != 0x0) {
				for(num_end = kf_start; num_end > cptr && isspace((unsigned char)num_end[-1]); --num_end) {}
				if(num_end > cptr && num_end[-1] == ',') --num_end;
			} else
				num_end = cptr + strlen(cptr);
			// Remaining args optional, with the 2 numerics presumed in-order, e.g. we only look for ',B2_start' field if ',TF_BITS' was present.
			// Either (or both) may be absent even when a known-factors list follows directly after B1,B2 - the num_end bound keeps that list's ',' out:
			if((char_addr = strchr(cptr, ',')) != 0x0 && char_addr < num_end) {
				TF_BITS = (int)strtoul(char_addr+1, &cptr, 10);	ASSERT(TF_BITS < 100 ,"TF_BITS value read from assignment is out of range.");
				if((char_addr = strchr(cptr, ',')) != 0x0 && char_addr < num_end) {
					B2_start = (uint64)strtoull(char_addr+1, &cptr, 10);	ASSERT(B2_start != -1ull, "strtoull() overflow detected.");
					if(B2_start > B1)	// It's a stage 2 continuation run
						s2_continuation = TRUE;
				}
			}
			// Read in known prime-factors, if any supplied - resulting factors end up in KNOWN_FACTORS[]:
			if(kf_start) nfac = extract_known_factors(p,kf_start);
		}
		else if((char_addr = stristr(g_in_line, "pfactor")) != 0)	// Caseless substring-match as with pminus 1
		{
			TEST_TYPE = TEST_TYPE_PM1;
			PRP_BASE = 3;
			char_addr += 7;
			// Check [k,b,n,c] portion of g_in_line:
			cptr = check_kbnc(char_addr, &p);
			ASSERT(cptr != 0x0, "[k,b,n,c] portion of g_in_line fails to parse correctly!");
			ASSERT((char_addr = strstr(cptr, ",")) != 0x0 ,"Expected ',' not found in assignment-specifying line!");
			TF_BITS = (int)strtoul(char_addr+1, &cptr, 10);
			ASSERT((char_addr = strstr(cptr, ",")) != 0x0 ,"Expected ',' not found in assignment-specifying line!");
			tests_saved = strtod(++char_addr, &endp);
			if(tests_saved < 0 || tests_saved > 2) {
				sprintf(cbuf, "ERROR: the specified tests_saved field [%10.5f] should be in the range [0,2]!\n",tests_saved);	ASSERT(0,cbuf);
			}
			ASSERT(pm1_set_bounds(p, get_default_fft_length(p)<<10, TF_BITS, tests_saved), "Failed to set p-1 bounds!");
		}
	#if INCLUDE_ECM
		else if(strstr(char_addr, "ECM"))
		{
			TEST_TYPE = TEST_TYPE_ECM;
			char_addr +=  3;
		}
	#endif
		else
		{
			snprintf(cbuf,sizeof(cbuf),"WARN: Unrecognized/Unsupported option or empty assignment line. The ini file entry was %s\n",g_in_line);
			fprintf(stderr,"%s",cbuf);
			goto read_next_assignment;
		}

		if(!p) {	// For legacy assignment types, set p here
			ASSERT((char_addr = strstr(char_addr, "=")) != 0x0,"Expected '=' not found in assignment-specifying line!");
			char_addr++;
			/* Skip any whitespace following the equals sign:*/
			while(isspace((unsigned char)*char_addr)) { ++char_addr; }
			/* Check for a 32-hex-digit PrimeNet v5 assignment ID preceding the exponent: */
			if(is_hex_string(char_addr, 32))
				char_addr += 33;
			else if(STREQN_NOCASE(char_addr,"n/a",3))
				char_addr = strstr(char_addr, ",") + 1;

			p = strtoull(char_addr, &cptr, 10);	ASSERT(p != -1ull, "strtoull() overflow detected.");
		}

	GET_EXPO:
		// Need to init this for savefile-naming code
		ASSERT(p != 0ull, "Exponent has not been set!");
		sprintf(ESTRING,"%" PRIu64,p);

		// In PRP-test case, have already read the exponent from the worktodo line
		/* Special case of user forcing a non-default FFT length for an exponent in the worktodo file: */
		if(exponent && (p != exponent)) {	// || (MODULUS_TYPE != MODULUS_TYPE_MERSENNE))	15. Oct 2012: Need same flexibility for Fermat numbers (e.g. F27 @ 7168k) as for Mersennes, so disable modulus-type part of conditional
			sprintf(cbuf,"User-supplied exponent and FFT-length for full-length test requires an exponent-matching 'Test=<exponent>' or 'DoubleCheck=<exponent>' %s entry!",WORKFILE);
			ASSERT(0,cbuf);
		}

		/* Check #bits in the Mersenne exponent vs. the allowed maximum: */
		if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE) {
			nbits_in_p = 64 - leadz64(p);
		}
		/* If it's a Fermat number, need to check size of 2^ESTRING: */
		else if(MODULUS_TYPE == MODULUS_TYPE_FERMAT) {
			findex = (uint32)p;
			if(findex <= MAX_PRIMALITY_TEST_BITS)
				p = (uint64)1 << findex;
			else
				ASSERT(0,"nbits_in_p <= MAX_PRIMALITY_TEST_BITS");
			// For purposes of the bits-in-p limit, treat 2^findex as having (findex) rather than (findex+1) bits:
			nbits_in_p = findex;
		}
		else
			ASSERT(0,"MODULUS_TYPE unknown!");

		ASSERT(nbits_in_p <= MAX_EXPO_BITS,"Require nbits_in_p <= MAX_EXPO_BITS");

	#if INCLUDE_TF

	  INIT_TF:

		/* If nbits_in_p > MAX_PRIMALITY_TEST_BITS, it better be a TF run: */
		if(TEST_TYPE == TEST_TYPE_TF) {
			/* Currently TF only supported for Mersennes: */
			if(MODULUS_TYPE != MODULUS_TYPE_MERSENNE) {
				snprintf(cbuf, sizeof(cbuf), "ERROR: Trial-factoring Currently only supported for Mersenne numbers. The ini file entry was %s\n",g_in_line);
				fprintf(stderr,"%s",cbuf);
				goto GET_NEXT_ASSIGNMENT;
			}

			/* For now, always start at k = 1: */
			log2_min_factor = 0.0;
			log2_max_factor = get_default_factoring_depth(p);
			ASSERT(log2_max_factor <= MAX_FACT_BITS, "log2_max_factor > MAX_FACT_BITS!");

			/* Field following the exponent is the already-factored-to depth: if none found, use defaults. */
			char_addr = strstr(char_addr, ",");
			if(char_addr++) {
				/* Convert the ensuing numeric digits to ulong: */
				TF_BITS = strtoul(char_addr, &endp, 10);
				/* Specified already-factored-to depth is larger than default factor-to depth - no more factoring to be done. */
				if(TF_BITS > log2_max_factor) {
					sprintf(cbuf, "INFO: the specified already-factored-to depth of %u bits exceeds the default %10.4f bits - no more factoring to be done.\n", TF_BITS, log2_max_factor);
					fprintf(stderr,"%s",cbuf);
					goto GET_NEXT_ASSIGNMENT;
				}
			}
			/* Mode to allow user to override normal automated-test TF default limits:
			If a second ,{#bits} argument is present in the input line, then this user-set
			desired factoring depth overrides the normal default for the exponent in question.
			In this mode, warn if TF-to depth greater than automated-mode default, but allow: */
			if(char_addr)
				char_addr = strstr(char_addr, ",");
			if(char_addr++) {
				bit_depth_todo = strtoul(char_addr, &endp, 10);
				if(bit_depth_todo > MAX_FACT_BITS) {
					snprintf(cbuf, sizeof(cbuf), "ERROR: factor-to bit_depth of %u > max. allowed of %u. The ini file entry was %s\n",TF_BITS,MAX_FACT_BITS,g_in_line);
					fprintf(stderr,"%s",cbuf);
					goto GET_NEXT_ASSIGNMENT;
				}
				else if(bit_depth_todo <= TF_BITS) {
					snprintf(cbuf, sizeof(cbuf), "ERROR: factor-to bit_depth of %u < already-done depth of %u. The ini file entry was %s\n",TF_BITS,TF_BITS,g_in_line);
					fprintf(stderr,"%s",cbuf);
					goto GET_NEXT_ASSIGNMENT;
				}
				else if(bit_depth_todo > log2_max_factor) {
					sprintf(cbuf, "WARN: the specified factor-to depth of %u bits exceeds the default %10.4f bits - I hope you know what you're doing.\n",TF_BITS,log2_max_factor);
					log2_max_factor = bit_depth_todo;
					fprintf(stderr,"%s",cbuf);
				}
				log2_max_factor = bit_depth_todo;
			}
		}
		else if(nbits_in_p > MAX_PRIMALITY_TEST_BITS)
		{
			snprintf(cbuf, sizeof(cbuf), "ERROR: Inputs this large only permitted for trial-factoring. The ini file entry was %s\n",g_in_line);
			fprintf(stderr,"%s",cbuf);
			goto GET_NEXT_ASSIGNMENT;
		}
	#endif 	// INCLUDE_TF

		/* If "Test..." or "DoubleCheck", check for TF_BITS and pm1_done fields following the = sign:
		if present and there is still factoring remaining to be done, modify the assignment type appropriately.
		Assignment format:
			<Test|DoubleCheck>=[aid],p,TF_BITS,pm1_done?
		*/
		if(TEST_TYPE == TEST_TYPE_PRIMALITY) {
			/* TF_BITS: */
			TF_BITS = 0xffffffff;	/* Only check if there's an appropriate entry in the input line */
			char_addr = strstr(char_addr, ",");
			if(char_addr++) {
				/* Convert the ensuing numeric digits to ulong: */
				TF_BITS = strtoul(char_addr, &endp, 10);
			#if INCLUDE_TF
				if(TF_BITS > MAX_FACT_BITS) {
					snprintf(cbuf,sizeof(cbuf),"ERROR: TF_BITS of %u > max. allowed of %u. The ini file entry was %s\n", TF_BITS, MAX_FACT_BITS, g_in_line);
					fprintf(stderr,"%s",cbuf);
					goto GET_NEXT_ASSIGNMENT;
				}
				/* If TF_BITS less than default TF depth for this exponent
				and this platform is approved for trial factoring, switch task type to TF:
				*/
				log2_max_factor = get_default_factoring_depth(p);
				if(TF_BITS < log2_max_factor) {
					TEST_TYPE = TEST_TYPE_TF;
					// For now, always start at k = 1:
					log2_min_factor = 0.0;
				}
				else if(TF_BITS > log2_max_factor) {
					sprintf(cbuf, "WARN: the specified already-factored-to depth of %u bits exceeds the default %10.4f bits - no more factoring to be done.\n", TF_BITS, log2_max_factor);
					fprintf(stderr,"%s",cbuf);
				}
			#endif
				// p-1 factoring already done?
				char_addr = strstr(char_addr, ",");
				if(char_addr++) {
					/* Convert the ensuing numeric digits to ulong: */
					pm1_done = strtoul(char_addr, &endp, 10);
					if(pm1_done > 1) {
						sprintf(cbuf, "ERROR: the specified pm1_done field [%u] should be 0 or 1!\n",pm1_done);
						ASSERT(0,cbuf);
					}
					if(!pm1_done) {	// pm1_done == TRUE is a no-op, translating to "proceed with primality test"
						// Don't actually use this in pm1_set_bounds(), due to the rise of the single-shot PRP-with-proof paradigm, but for form's sake:
						tests_saved = 1;
						// Create p-1 assignment, then edit original assignment line appropriately
						TEST_TYPE = TEST_TYPE_PM1;
						kblocks = get_default_fft_length(p);
						ASSERT(pm1_set_bounds(p, kblocks<<10, TF_BITS, tests_saved), "Failed to set p-1 bounds!");
						// Format the p-1 assignment into cbuf:
						char_addr = strstr(g_in_line, "=");	ASSERT(char_addr != 0x0,"Malformed assignment!");
						char_addr++;	while(isspace((unsigned char)*char_addr)) { ++char_addr; }	// Skip any whitespace following the equals sign
						if(is_hex_string(char_addr, 32)) {
							strncpy(aid,char_addr,32);	sprintf(cbuf,"Pminus1=%s,1,2,%" PRIu64 ",-1,%u,%" PRIu64 "\n",aid,p,B1,B2);	// If we get here, it's a M(p), not F(m)
						} else
							sprintf(cbuf,"Pminus1=1,2,%" PRIu64 ",-1,%u,%" PRIu64 "\n",p,B1,B2);

						// Copy all but the final (pm1_done) char of the assignment into g_cstr and append pm1_done = 1. If g_in_line ends with newline, first --j:
						j = strlen(g_in_line) - 1;	j -= (g_in_line[j] == '\n');
						// g_cstr and g_in_line are both STR_MAX_LEN, so strcpy can't overflow here as long as
						// g_in_line is NUL-terminated within its bounds - use strncpy with the buffer length anyway,
						// to bound the copy explicitly rather than relying on that invariant:
						strncpy(g_cstr, g_in_line, STR_MAX_LEN-1);	g_cstr[STR_MAX_LEN-1] = '\0';	g_cstr[j] = '\0';	strcat(g_cstr,"1\n");
						split_curr_assignment = TRUE;	// This will trigger the corresponding code following the goto:
						goto GET_NEXT_ASSIGNMENT;
					}
				}
			}
		}	/* if(TEST_TYPE == TEST_TYPE_PRIMALITY) */
		if(fp) {	// Close workfile, if still open
			fclose(fp); fp = 0x0;
		}
	}	// endif(fp)
	/****************************************/
	/* Self-test or User-supplied exponent: */
	/****************************************/
	else if(exponent != 0)	/* elseif((found WORKFILE) == FALSE) */
	{
		p = exponent;
		fprintf(stderr," %s file not found...using user-supplied command-line exponent p = %" PRIu64 "\n",WORKFILE,p);
		/* This takes care of the number-to-char conversion and leading-whitespace-removal
		in one step - use PSTRING for temporary storage here: */
		strcpy(ESTRING, &PSTRING[convert_uint64_base10_char(PSTRING, p)]);

		/* If it's a Fermat number, get the real exponent: */
		if(MODULUS_TYPE == MODULUS_TYPE_FERMAT) {
			findex = (uint32)p;
			if(findex <= MAX_PRIMALITY_TEST_BITS)
				p = (uint64)1 << findex;
			else
				ASSERT(0,"nbits_in_p <= MAX_PRIMALITY_TEST_BITS");

			/* For purposes of the bits-in-p limit, treat 2^findex as having
			(findex) rather than (findex+1) bits: */
			nbits_in_p = findex;
		} else
			nbits_in_p = 64 - leadz64(p);

		INTERACT=TRUE;

		ASSERT(TEST_TYPE,"TEST_TYPE not set!");
		ASSERT(TEST_TYPE <= TEST_TYPE_MAX,"TEST_TYPE out of range!");

		/* If nbits_in_p > MAX_PRIMALITY_TEST_BITS, it better be a TF run: */
		if(TEST_TYPE == TEST_TYPE_TF)
		{
		#if INCLUDE_TF
			/* Currently TF only supported for Mersennes: */
			ASSERT((MODULUS_TYPE == MODULUS_TYPE_MERSENNE), "Trial-factoring Currently only supported for Mersenne numbers");
			/* For now, always start at k = 1: */
			log2_min_factor = 0.0;
			if(iterations) {
				log2_max_factor = iterations;
				iterations = 0;
			}
			else
				log2_max_factor = get_default_factoring_depth(p);

			ASSERT(log2_max_factor >=             0, "log2_max_factor must be positive!");
			ASSERT(log2_max_factor <= MAX_FACT_BITS, "log2_max_factor exceeds MAX_FACT_BITS!");
		#else
			ASSERT(0, "Trial-factoring not supported for this build/platform.");
		#endif
		}
		else if(TEST_TYPE == TEST_TYPE_PM1)	/* P-1 factoring attempt */
		{
			ASSERT(nbits_in_p <= MAX_PRIMALITY_TEST_BITS, "Inputs this large only permitted for trial-factoring.");
			// The per-assignment reset at RANGE_BEG cleared the bounds main() parsed from -b1/-b2/-b2_start; restore them:
			B1 = CMDLINE_B1; B2 = CMDLINE_B2; B2_start = CMDLINE_B2_START;
			pm1_check_bounds();
			if(B2 > B1)
				fprintf(stderr,"INFO: A command-line p-1 run does Stage 1 only; ignoring b2 = %" PRIu64 ". Stage 2 needs a Pminus1= entry in the %s file.\n",B2,WORKFILE);
			// Proper setting of timing_test_iters in this case needs us to compute the stage 1 prime-powers product:
			// Compute stage 1 prime-powers product, store in PM1_S1_PRODUCT and store #bits of same in PM1_S1_PROD_BITS:
			s1p_alloc = compute_pm1_s1_product(p);
			RES_SHIFT = 0ull;	// Must set = 0 here to make sure BASE_MULTIPLIER_BITS array gets set = 0 below
			iterations = PM1_S1_PROD_BITS;
			if(iterations > MAX_SELFTEST_ITERS) {
				fprintf(stderr, " Stage 1: %u iterations resulting from bound b1 = %u exceeds self-test limit of %u.\n",iterations,B1,MAX_SELFTEST_ITERS);
				return ERR_TESTITERS_OUTOFRANGE;
			}
			timing_test_iters = iterations;
		}
		else	/* Primality or PRP test */
		{
		/*	fprintf(stderr, "P = %u, nbits_in_p = %d\n",p,nbits_in_p);	*/
			ASSERT(nbits_in_p <= MAX_PRIMALITY_TEST_BITS, "Inputs this large only permitted for trial-factoring.");
			ASSERT(iterations != 0,"Timing test with User-supplied exponent requires number of iterations to be specified via the -iters flag!");
			if(iterations <= 0) {
				fprintf(stderr, " Specified %u self-test iterations : must be > 0.\n", iterations);
				return ERR_TESTITERS_OUTOFRANGE;
			} else if(iterations > MAX_SELFTEST_ITERS) {
				fprintf(stderr, " Specified %u iterations exceeds self-test limit of %u.\n", iterations, MAX_SELFTEST_ITERS);
				return ERR_TESTITERS_OUTOFRANGE;
			}
			timing_test_iters = iterations;
		}
	} else {
		fprintf(stderr,"No %s file not found, nor user-supplied command-line exponent.\n",WORKFILE);
		print_help();
		ASSERT(0, "Unsupported combination of command-line args. Note that if you are trying to\nrun a single-FFT-length self-test, you *must* explicitly specify the iteration\ncount, e.g. './Mlucas -fft 7168 <-iters [+int]> [-cpu <args>]'");
	}	// endif(found WORKFILE?)

	// If production run (not self-test), echo assignment to per-exponent logfile:
	if(!INTERACT) {
		snprintf(cbuf,sizeof(cbuf)," %s entry: %s\n",WORKFILE,g_in_line);
		mlucas_fprint(cbuf,0);
	}

/*************************************************************************************/

	/*...If a valid assignment, look for a matching restart file.
	The first character of the restart file name indicates the
	assignment type: 'p' for primality test and p-1 factoring, (with 'q' for
	the backup restart file in these cases), 't' for trial-factoring.
	*/
	/* gcc with optimizations turned on wasn't initing all elements of restart file names = \0, so insert one manually after the p and q, before calling strcat() */
	RESTARTFILE[0] = ((MODULUS_TYPE == MODULUS_TYPE_MERSENNE) ? 'p' : 'f'); RESTARTFILE[1] = '\0';
	strcat(RESTARTFILE, ESTRING);
	/* The statfile for a given exponent is 'p{exponent}.stat'irrespective of assignment type: */
	strcpy(STATFILE, RESTARTFILE);
	strcat(STATFILE, ".stat");
	/*fprintf(stderr, "STATFILE = %s\n",STATFILE);	*/
	ASSERT(TEST_TYPE,"TEST_TYPE not set!");
	ASSERT(TEST_TYPE <= TEST_TYPE_MAX,"TEST_TYPE out of range!");

	/* Fom this point onward the first character of restart filenames is context-dependent: */
#if INCLUDE_TF
	if(TEST_TYPE == TEST_TYPE_TF)
	{
		/* Do any needed Trial-Factoring and then update the worktodo file appropriately: */
		/* Let the factoring module handle the restart-file processing in this case. */
		if(!ASSIGNMENT_TYPE_MATRIX[MODULUS_TYPE][TEST_TYPE_TF])
		{
			sprintf(cbuf, "TEST_TYPE_TF with MODULUS_TYPE = %u not supported!\n", MODULUS_TYPE);
			ASSERT(0, cbuf);
		}

		factor(ESTRING, log2_min_factor, log2_max_factor);
		goto GET_NEXT_ASSIGNMENT;
	} else
#endif
	if(TEST_TYPE > TEST_TYPE_MAX)
	{
		ASSERT(0,"ERROR: Unrecognized assignment type in savefile processing.\n");
	}
	/* endif(TEST_TYPE == ...) */

/********************* P-1, primality, or PRP Test: ***********************************************/

	if(p < PMIN) {
		fprintf(stderr, " p must be at least %" PRIu64 ".\n",PMIN);
		return ERR_EXPONENT_ILLEGAL;
	} else if(p > PMAX) {
		fprintf(stderr, " p must be no greater than %" PRIu64 ".\n",PMAX);
		return ERR_EXPONENT_ILLEGAL;
	}

	// Only check production-run exponents here - self-tests already have an iteration limit < 2^32:
	if(TEST_TYPE == TEST_TYPE_PRIMALITY || TEST_TYPE == TEST_TYPE_PRP) {
		if(p >= (1ull << 32) && !INTERACT) {	// No point emitting the warning for self-tests since those are guaranteed to have (maxiter < MAX_SELFTEST_ITERS)
			fprintf(stderr,"Full-length LL/PRP/Pepin tests on exponents this large not supported; will exit at self-test limit of %u.\n",MAX_SELFTEST_ITERS);
			maxiter = MAX_SELFTEST_ITERS;
		} else
			maxiter = (uint32)p;
	}

	if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE)
	{
		/* TODO: if/when TF code is hooked in, make its small-primes table a global and
		init it at the start of execution, then use it to trial-divide p up to sqrt(p):
		*/
		/* Allow non-prime-exponents for p-1 test, but not for LL: */
		if(!isPRP64(p) && ((TEST_TYPE == TEST_TYPE_PRIMALITY) || (TEST_TYPE == TEST_TYPE_PRP))) {
			fprintf(stderr, "Mersenne Primality/PRP-tests require a prime exponent!\n");
			return ERR_EXPONENT_ILLEGAL;
		}
		// PRP implies Mersenne-mod, base must be > 1 and not a power of 2:
		if(TEST_TYPE == TEST_TYPE_PRP && (PRP_BASE < 2 || isPow2(PRP_BASE))) {
			fprintf(stderr, "PRP-test requires base > 1 and not a power of 2!\n");
			return ERR_EXPONENT_ILLEGAL;
		}
		// ...and coprime to M(p): converting the final residue to b^(N-1) needs the inverse of M(p) (mod b^2), which
		// otherwise does not exist, and the run would abort in modinv64 after the full test. gcd(b,M(p)) = gcd(b,M(p) mod b),
		// and 2^p (mod b) != 0 since b is not a power of 2:
		if(TEST_TYPE == TEST_TYPE_PRP) {
			uint64 g = gcd64((uint64)PRP_BASE, twopmmodq64(p,(uint64)PRP_BASE) - 1ull);
			if(g != 1ull) {
				fprintf(stderr, "PRP-test base %u is not coprime to M%" PRIu64 ": their GCD is %" PRIu64 ", which divides M%" PRIu64 ".\n",PRP_BASE,p,g,p);
				return ERR_EXPONENT_ILLEGAL;
			}
		}

		TRANSFORM_TYPE = REAL_WRAPPER;
		snprintf(PSTRING,sizeof(PSTRING), "M%s", ESTRING);
		/* v19:
		Unlike standard mod-M(p) Fermat-PRP test, x0^(N-1) ?== 1 (mod N) which for N = M(p) gives N-1 = 2^p-2
		= 0b111[p-1 binary 1s]1110 and thus requires [p-2 (x := x^2*base) steps followed by 1 final squaring], the
		Gerbicz check requires a pure sequence of squarings. RG: simply replace the standard Fermat-PRP test with a
		modified one where we add 2 to the computed power and check whether the result == x0^2 (mod n).
		Thus instead of the standard base-x0 Fermat PRP test, [x0^(N-1) = x0^(2^p-2) == 1 (mod N)], we check whether
			x0^(n+1) = x0^(2^p) == x0^2 (mod n), which needs p mod-squarings.
		For a Pepin test of N = F(m) = 2^(2^m) + 1 we already have a (2^m-1)-pure-squaring sequence, no changes needed:
		*/
		if(TEST_TYPE == TEST_TYPE_PRIMALITY) {	// LL does p-2 iterations; Fermat-PRP modified as described in above commentary does p
			maxiter -= 2;
		} else if(TEST_TYPE == TEST_TYPE_PRP) {
			RES_SHIFT = 0ull;	// Must set = 0 here to make sure BASE_MULTIPLIER_BITS array gets set = 0 below
		} else if(TEST_TYPE == TEST_TYPE_PM1) {
			// Compute stage 1 prime-powers product, store in PM1_S1_PRODUCT, store #bits of same in PM1_S1_PROD_BITS:
			pm1_check_bounds();
			s1p_alloc = compute_pm1_s1_product(p);
			maxiter = PM1_S1_PROD_BITS;	// NOTE: In this case we don't want to override the PRP_BASE = 3 value set in compute_pm1_s1_product()
			ASSERT(B1 > 0 && maxiter > B1, "P-1 b1 and/or maxiter unset!");
			RES_SHIFT = 0ull;	// Must set = 0 here to make sure BASE_MULTIPLIER_BITS array gets set = 0 below
		} else
			ASSERT(0,"Unsupported test type! (Neither LL,PRP nor P-1)");
	}
	else if(MODULUS_TYPE == MODULUS_TYPE_FERMAT)
	{
	#ifdef USE_ARM_V8_SIMD
		ASSERT(0, "ARMv8 SIMD builds do not support Fermat-number testing!");
	#endif
		ASSERT(findex >= 13 && findex < 64, "Fermat number index must be in range [13,63]!\n");
		// This takes care of the number-to-char conversion and leading-whitespace-removal
		// in one step - use PSTRING for temporary storage here:
		strcpy(ESTRING, &PSTRING[convert_uint64_base10_char(PSTRING, (uint64)findex)]);
		ASSERT((p >> findex) == 1,"Require (p >> findex) == 1");
		sprintf(BIN_EXP,"%" PRIu64,p);	// May need this for workfile postprocessing if assignment is in KBNC format
		TRANSFORM_TYPE = RIGHT_ANGLE;
		sprintf(PSTRING, "F%u", findex);
		if(TEST_TYPE == TEST_TYPE_PRIMALITY) {
			maxiter -= 1;	// Pepin-test does p-1 iterations
			PRP_BASE = 2;	// v20: Pépin test doesn't use this as the initial seed (that defaults to 3), but rather for the random-shift
							// offsets used to prevent the shift count from modding to 0 as a result of repeated doublings (mod 2^m)
		} else if(TEST_TYPE == TEST_TYPE_PRP) {
			ASSERT(KNOWN_FACTORS[0] != 0, "Fermat-mod PRP test implies a PRP-CF run, but no known-factors provided!");
			RES_SHIFT = 0ull;	// Must set = 0 here to make sure BASE_MULTIPLIER_BITS array gets set = 0 below
		} else if(TEST_TYPE == TEST_TYPE_PM1) {
			// Compute stage 1 prime-powers product, store in PM1_S1_PRODUCT, store #bits of same in PM1_S1_PROD_BITS:
			pm1_check_bounds();
			s1p_alloc = compute_pm1_s1_product(p);
			maxiter = PM1_S1_PROD_BITS;	// NOTE: In this case we don't want to override the PRP_BASE = 3 value set in compute_pm1_s1_product()
			ASSERT(B1 > 0 && maxiter > B1, "P-1 b1 and/or maxiter unset!");
			RES_SHIFT = 0ull;	// Must set = 0 here to make sure BASE_MULTIPLIER_BITS array gets set = 0 below
		} else
			ASSERT(0,"Unsupported test type! (Neither Pepin-primality nor P-1)");

		j = ((ITERS_BETWEEN_CHECKPOINTS+63) >> 6);
		if(RES_SHIFT == 0ull) {
			for(i = 0; i < j; i++) { BASE_MULTIPLIER_BITS[i] = 0ull; }
		} else {
			// In order to avoid shift = 0 after [findex] repeated doublings (mod 2^findex), try using a randomized
			// bitmap, 1 bit read each squaring, if bit = 1 we multiply the residue by 2 and increment the shift by 1:
			// "Prime' the RNG by doing [24-bit random] calls:
		#if 0	// This is problematic in terms of nixing the kind of repeatable-deterministic-pseudorandomness needed for debug
			k = (int)time(NULL) & 0x00ffffff;	itmp64 = 0ull;
			printf("Shift = %u: Priming RNG with %u rand() calls...\n",RES_SHIFT,k);
			for(i = 0; i < k; i++) { itmp64 += rng_isaac_rand(); }	// Use rand() outout to increment itmp64, to eliminate "expression result unused" warns
		#endif
			for(i = 0; i < j; i++) { BASE_MULTIPLIER_BITS[i] = rng_isaac_rand(); }; i = ITERS_BETWEEN_CHECKPOINTS&63;	// i = #low bits used in high limb
			printf("random-bit-array popcount = %u\n",mi64_popcount(BASE_MULTIPLIER_BITS,j) - popcount64(BASE_MULTIPLIER_BITS[j-1] >> i));
		}
	}
	else {
		ASSERT(0,"Unknown Self-Test Modulus Type!");
	}	/* endif(MODULUS_TYPE) */

	// mi64_shlc currently limited to 32-bit shift counts - for technical reasons described in comments at top of that function,
	// the largest exponent testable-with-shift must satisfy condition below, which yields largest M(p) with p = 4294967231 = 2^32-65:
	if(RES_SHIFT && (p+63) > 0xFFFFFFFFull) {
		sprintf(cbuf,"ERROR: Exponents this large do not support residue shift! Please run with '-shift 0'.\n");
		ASSERT(0,cbuf);
	}
	/* In production-run (INTERACT = False) mode, allow command-line-forced FFT lengths which are at most
	"one size too large" relative to the default length for the exponent in question. Supported lengths
	are of the form [8,9,10,11,12,13,14,15]*2^k, so base our acceptance threshold on the largest adjacent-
	FFT-lengths ratio permitted under this schema, 9/8:
	*/
	kblocks = get_default_fft_length(p);
	if(!fft_length || (!INTERACT && MODULUS_TYPE == MODULUS_TYPE_MERSENNE && 8*fft_length > 9*kblocks)) {
		if(!kblocks) {
			fprintf(stderr,"ERROR detected in get_default_fft_length for p = %" PRIu64 ".\n",p);
			return ERR_FFTLENGTH_ILLEGAL;
		}
	} else {
		kblocks = fft_length;
		if(kblocks <= 0) {
			fprintf(stderr, "ERROR: %d K must be >= 0.\n",kblocks);
			return ERR_FFTLENGTH_ILLEGAL;
		}
	}
	/*...calculate the unpadded runlength...	*/
	n = kblocks << 10;

	/* Make sure the FFT length and radix set are supported: */
	if(INTERACT)
	{
		if(radix_set < 0) {
			fprintf(stderr, " Specified radix set %u for self-test : must be >= 0.\n", radix_set);
			return ERR_RADIXSET_UNAVAILABLE;
		}

		/* Now that we have the preferred radix set index, get the corresponding FFT radices: */
		i = get_fft_radices(kblocks, radix_set, &NRADICES, RADIX_VEC, 10);
		if(i == ERR_FFTLENGTH_ILLEGAL)
		{
			fprintf(stderr, "ERROR: length %d = %d K not available.\n",n,kblocks);
			return ERR_FFTLENGTH_ILLEGAL;
		}
		if(i == ERR_RADIXSET_UNAVAILABLE)
		{
			fprintf(stderr, " Specified radix set %u for self-test unavailable.\n", radix_set);
			return ERR_RADIXSET_UNAVAILABLE;
		}

		if(timing_test_iters > maxiter) {
			fprintf(stderr, " This exceeds the primality-test limit; will perform %u iterations for timing test.\n",maxiter);
			timing_test_iters = maxiter;
		}
		else if(maxiter > timing_test_iters)
			maxiter = timing_test_iters;
	}
	else
	{
	SETUP_FFT:
		/* Look for a best-FFT-radix-set entry in the .cfg file: */
		dum = get_preferred_fft_radix(kblocks);
		if(!dum) {	// Need to run a timing self-test at this FFT length before proceeding:
			sprintf(cbuf, "INFO: FFT length %d = %d K not found in the '%s' file.\n", n, kblocks, CONFIGFILE);
			fprintf(stderr, "%s", cbuf);
			/* v21: this return is unconditional. get_preferred_fft_radix() zeroes NRADICES and
			RADIX_VEC[] when it finds no usable cfg entry for the requested length, and nothing
			between here and the FFT-init call repopulates them, so falling through leaves the run
			with leading radix 0 and it dies in dif1_dit1_func_name():
				"ERROR: radix 0 not available for [dif,dit] pass1. Halting..."
			The "|| MODULUS_TYPE == MODULUS_TYPE_MERSENNE" carve-out that used to be here exempted
			exactly one case from the return - a non-Mersenne modulus with a user-forced -fft length -
			and that is the case that crashes. What issue #3 needed is the MODULUS_TYPE_MERSENNE
			clause in the 9/8-rule test further above, which is what keeps kblocks equal to the
			user's forced length for a Fermat run; the remedial self-test this return asks for is
			then run at that same length rather than at the unusable default, and appends a
			fermat.cfg entry for it. NOTE this relies on the remedial-self-test handler in main()
			running with the production run's modulus type (modType = MODULUS_TYPE); with the older
			unconditional modType = MODULUS_TYPE_MERSENNE there, a Fermat run's self-test writes
			mlucas.cfg while the run needs fermat.cfg, and the retry loops. */
			return ERR_RUN_SELFTEST_FORLENGTH + (kblocks << 8);
		}
		else if(dum != kblocks)
		{
			/* If return value != kblocks, extract the FFT length it encodes: */
			i = extractFFTlengthFrom32Bit(dum);
			/* Only allow lengths that are <= 2x default */
			if( !(i >= kblocks && i <= (kblocks<<1) ) )
			{
				/* Should be unreachable now that get_preferred_fft_radix() itself bounds its
				cfg-file scan to i <= 2*kblocks, but guard defensively rather than asserting/
				crashing on a stale or hand-edited cfg file: warn and treat this the same as
				a "not found" (dum == 0) result above, i.e. request a fresh timing self-test
				for the requested length rather than trusting the out-of-range entry.
				*/
				snprintf(cbuf,sizeof(cbuf),"WARN: get_preferred_fft_radix returned out-of-range FFT length: asked for %u, returned %u, packed value= %#8X -- ignoring and treating as 'not found' in '%s'; please rerun the self-test for this length.\n", kblocks, i, dum, CONFIGFILE);
				fprintf(stderr, "%s", cbuf);
				/* Unconditional for the same reason as the not-found case above: NRADICES and
				RADIX_VEC[] are not populated on this path either, so falling through runs radix 0. */
				return ERR_RUN_SELFTEST_FORLENGTH + (kblocks << 8);
			}
			else	/* If length acceptable, extract the FFT-radix data encoded and populate the NRADICES and RADIX_VEC[] globals */
			{
				extractFFTradicesFrom32Bit(dum);
				kblocks = i;
				/* Make sure the FFT length is supported: */
				if(get_fft_radices(kblocks, 0, 0x0, 0x0, 0) != 0)
				{
					ASSERT(get_fft_radices(kblocks, 0, 0x0, 0x0, 0) == ERR_FFTLENGTH_ILLEGAL, "Unexpected return value for get_fft_radices()");
					sprintf(cbuf, "ERROR: length %d = %d K not available.\n",n,kblocks);
					fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf);
				}
			}
		}
	}

	/*...calculate the unpadded runlength...	*/
	n = kblocks << 10;
	if(kblocks != (n>>10)) {
		fprintf(stderr, "ERROR: length %d K overflows N = 1024*K.\n",kblocks);
		return ERR_FFTLENGTH_ILLEGAL;
	}
	// The cofactor-PRP step at the end of a PRP-CF run (Suyama_CF_PRP) seeds a fresh powering with the PRP base at
	// the then-current FFT length, and asserts base < 2^ceil(p/n) for that - but only after the full PRP test. Check
	// it here instead, before any iterations are spent, and again whenever we come back here for a larger FFT length,
	// which lowers the limit. The PRP test itself has the same limit, but only when it starts; see the seeding below:
	if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE && TEST_TYPE == TEST_TYPE_PRP && KNOWN_FACTORS[0] != 0ull && PRP_BASE >= (1u << (uint32)ceil(1.0*p/n))) {
		fprintf(stderr, "ERROR: PRP-CF test of %s with base %u at FFT length %u K: the base must be < 2^%u at this FFT length.\n",PSTRING,PRP_BASE,kblocks,(uint32)ceil(1.0*p/n));
		return ERR_EXPONENT_ILLEGAL;
	}

  #if USE_FFTLEN_REVERSION
	/* If we reached SETUP_FFT from the per-checkpoint FFT-length-reversion attempt (below), decide whether
	get_preferred_fft_radix() actually reduced the FFT length. If it re-selected the same length we were already
	running (e.g. the .cfg file's fastest entry for this exponent is larger than the default length), the reversion is
	a no-op: the residue array and FFT-radix data remain valid for the current length, so resume the iteration loop in
	place instead of falling through into a needless (and error-prone) savefile re-read - this is what breaks the
	restart-every-checkpoint livelock. If the length did change, this is a genuine reversion to a smaller
	FFT (less roundoff headroom), so switch to the max-accuracy carry chain and fall through to the usual
	re-alloc + savefile-reread. */
	if(fft_reversion_kblocks) {
		uint32 fft_reversion_pvs = fft_reversion_kblocks;	fft_reversion_kblocks = 0;
		if(kblocks == fft_reversion_pvs)
			goto FFT_REVERSION_NOOP;
		USE_SHORT_CY_CHAIN = USE_SHORT_CY_CHAIN_MAX;
	}
  #endif

	/* If specified FFT length smaller than default for this exponent [only an issue for user-specified FFT length],
	print a warning if the p/pmax ratio > 1 to an acceptably small degree; error out if the ratio is unreasonably > 1:
	*/
	uint64 pmax_rec = given_N_get_maxP(n);	double exp_ratio =  (double)p/pmax_rec;
	fprintf(stderr, "INFO: Maximum recommended exponent for FFT length (%u Kdbl) = %" PRIu64 "; p[ = %" PRIu64 "]/pmax_rec = %12.10f.\n",kblocks,pmax_rec,p,exp_ratio);
	// Set initial value of USE_SHORT_CY_CHAIN based on how close p/pmax is to 1.0, but only if current chain length is longer
	// (e.g. if ROE-retry logic has led to a shorter-than-default chain length, don't revert to default):
	if(exp_ratio > 0.99 && USE_SHORT_CY_CHAIN < 3)
		USE_SHORT_CY_CHAIN = 3;
	else if(exp_ratio > 0.98 && USE_SHORT_CY_CHAIN < 2)
		USE_SHORT_CY_CHAIN = 2;
	else if(exp_ratio > 0.97 && USE_SHORT_CY_CHAIN < 1)
		USE_SHORT_CY_CHAIN = 1;
	const char *arr_sml[] = {"long","medium","short","hiacc"};
	fprintf(stderr,"Initial DWT-multipliers chain length = [%s] in carry step.\n",arr_sml[USE_SHORT_CY_CHAIN]);
	// v20: If exp_ratio > 0.98, set ITERS_BETWEEN_CHECKPOINTS = 10000 irrespective of #threads or user-forced greater value;
	if(USE_SHORT_CY_CHAIN)
		ITERS_BETWEEN_CHECKPOINTS = MIN(ITERS_BETWEEN_CHECKPOINTS,10000);

	if(kblocks < (i = get_default_fft_length(p))) {
		/* If it's at least close, allow it but print a warning; otherwise error out: */
		if((i << 10) == get_nextlarger_fft_length(n) && exp_ratio < 1.05)
			fprintf(stderr, "INFO: specified FFT length %d K is less than recommended %d K for this p.\n",kblocks,i);
		else {
			sprintf(cbuf, "ERROR: specified FFT length %d K is much too small: Recommended length for this p = %d K ... quitting.\n",kblocks,i);
			ASSERT(0, cbuf);
		}
	}

	// Set the array padding parameters - only use array padding elements for runlengths > 32K:
	if(kblocks > 32) {
		DAT_BITS = DAT_BITS_DEF;
		PAD_BITS = PAD_BITS_DEF;
	} else {	// This causes the padding to go away:
		DAT_BITS =31;
		PAD_BITS = 0;
	}
	/*...If array padding turned on, check that the blocklength divides the unpadded runlength...	*/
	if((DAT_BITS < 31) && ((n >> DAT_BITS) << DAT_BITS) != n)
		ASSERT(0,"ERROR: blocklength does not divide runlength!");

	/*...Find padded array length...	*/
	npad = n + ( (n >> DAT_BITS) << PAD_BITS );	/* length of padded data array.	*/
	/* If the residue and other modulus-size-dependent data arrays too small for the new assignment, deallocate them: */
	if(nalloc > 0 && npad > nalloc)
	{
		ASSERT(a_ptmp != 0x0 && a != 0x0 && b != 0x0 && c != 0x0 && d != 0x0,"Require (a_ptmp,a,b,c,d) != 0x0");
		free((void *)a_ptmp); a_ptmp = a = b = c = d = e = 0x0; b_uint64_ptr = c_uint64_ptr = d_uint64_ptr = e_uint64_ptr = 0x0;
		if(pm1g_ptmp) { free((void *)pm1g_ptmp); pm1g_ptmp = u0 = g2 = g3 = 0x0; pm1g_nalloc = 0; g3_L = 0; }	// v21: p-1 G-check arrays track a[]
		free((void *)arrtmp); arrtmp=0x0;
		free((void *)BIGWORD_BITMAP);	BIGWORD_BITMAP = 0x0;
		free((void *)BIGWORD_NBITS);	BIGWORD_NBITS = 0x0;
		nbytes = nalloc = 0;
	}

	if(nalloc == 0) {
		// If it's a multi-exponent self-test, alloc to the maximum FFT length which will be used:
		if(maxFFT > kblocks) {
			i = (maxFFT << 10);	npad = i + ( (i >> DAT_BITS) << PAD_BITS );
		}	/*** MUST PRESERVE I THROUGH ALLOC OF ARRTMP[] BELOW ***/
		j = 0;
		if(npad & 7)
			j = 8 - (npad & 7);
		nalloc = npad + j;	ASSERT((nalloc & 7) == 0,"nalloc must be a multiple of 8!");	// This is so b,c,d enjoy same 64-byte alignment as a[]
		nbytes = nalloc<<3;
		ASSERT(a_ptmp == 0x0 && a == 0x0 && b == 0x0 && c == 0x0 && d == 0x0 && e == 0x0 && arrtmp == 0x0,"Require (a_ptmp,b,c,d,e,arrtmp) == 0x0");
		if(use_lowmem == 2) {	// Handy for huge-FFT self-tests on low-mem systems
			sprintf(cbuf,"WARN: Low-memory[%u] run mode disallows PRP-testing|Gerbicz-check and p-1 stage 2.\n",use_lowmem);
			mlucas_fprint(cbuf,1);
			j = 1;
		} else {
			j = 5;
		}
		a_ptmp = ALLOC_DOUBLE(a_ptmp, j*nalloc);	if(!a_ptmp){ sprintf(cbuf, "ERROR: unable to allocate array A in main.\n"); fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf); }
		a      = ALIGN_DOUBLE(a_ptmp);
		ASSERT(((intptr_t)a & 63) == 0x0,"a[] not aligned on 64-byte boundary!");
		if(((intptr_t)a & 127) != 0x0)
			fprintf(stderr, "WARN: a[] = %#08" PRIXPTR " not aligned on 128-byte boundary!\n", (intptr_t)a);
		// v19: Add three more full-residue arrays to support 2-input FFT-modmul needed for Gerbicz check (and later, p-1 support):
		if(use_lowmem < 2) {
			b = a + nalloc;	c = b + nalloc;	d = c + nalloc, e = d + nalloc;
			b_uint64_ptr = (uint64 *)b; c_uint64_ptr = (uint64 *)c; d_uint64_ptr = (uint64 *)d; e_uint64_ptr = (uint64 *)e;
		}
	}
	/* v21: p-1 stage 1 Gerbicz check needs three more residue-length arrays (see their declaration). Allocated
	separately from a[]..e[] because those persist across assignments of the same FFT length while the need
	for these depends on the test type: */
	if(TEST_TYPE == TEST_TYPE_PM1 && use_lowmem < 2 && (pm1g_ptmp == 0x0 || pm1g_nalloc < nalloc)) {
		if(pm1g_ptmp) { free((void *)pm1g_ptmp); pm1g_ptmp = u0 = g2 = g3 = 0x0; }
		pm1g_ptmp = ALLOC_DOUBLE(pm1g_ptmp, 3*nalloc);	if(!pm1g_ptmp){ sprintf(cbuf, "ERROR: unable to allocate the p-1 Gerbicz-check arrays in main.\n"); fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf); }
		u0 = ALIGN_DOUBLE(pm1g_ptmp);	g2 = u0 + nalloc;	g3 = g2 + nalloc;	pm1g_nalloc = nalloc;	g3_L = 0;
	}
	{

		// This residue/scratch byte-array is allocated once and reused for every exponent in the run. In a
		// multi-FFT-length self-test the arrays are sized for the largest FFT length used (maxFFT), and the
		// largest exponent processed can be as high as pmax(maxFFT) - not the current (first, smallest) p. The
		// old "2.5 bytes per float-double word" heuristic underestimated the storage: max bits/word is ~21
		// (~2.6 bytes) at these lengths, so a large exponent near pmax overran arrtmp (heap-buffer-overflow
		// writing e.g. M320851's 40107-byte residue into a 38400-byte arrtmp sized for a 15K FFT). Size for 2x
		// the limb-count [ #limbs for x bits = (x+63)>>6, doubled => (x+63)>>5 ] of the largest exponent that can
		// run against these arrays: pmax at the allocated (max) FFT length, or the current p if the warn-path
		// above admitted a p slightly above that pmax:
		// Size for the largest exponent supported at the largest FFT length these arrays will serve:
		arrtmp_alloc = (MAX((uint64)p, given_N_get_maxP(maxFFT > kblocks ? maxFFT << 10 : n)) + 63) >> 5;
		arrtmp = ALLOC_UINT64(arrtmp, arrtmp_alloc);if(!arrtmp ){ sprintf(cbuf, "ERROR: unable to allocate array ARRTMP with %" PRIu64 " limbs in main.\n",arrtmp_alloc); fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf); }

		// For an n-word main-array, BIGWORD_BITMAP and BIGWORD_NBITS have (n/64) elts each, thus need 1/64 + 1/32 the total
		// storage of the main-array. Use uint64 alloc-macro for both, so halve the num-elts arg for the BIGWORD_NBITS alloc.
		// As with above arrays, for multi-length self-test, alloc based on max. FFT length used (i) rather than current length (n).
		// Don't need any array padding on these bitmap arrays, but since nalloc includes padding, no harm in using it:
		BIGWORD_BITMAP =           ALLOC_UINT64(BIGWORD_BITMAP, nalloc>>6);	if(!BIGWORD_BITMAP){ sprintf(cbuf, "ERROR: unable to allocate array BIGWORD_BITMAP in main.\n"); fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf); }
		BIGWORD_NBITS  = (uint32 *)ALLOC_UINT64(BIGWORD_NBITS , nalloc>>7);	if(!BIGWORD_NBITS ){ sprintf(cbuf, "ERROR: unable to allocate array BIGWORD_NBITS in main.\n"); fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf); }
	}
// Multithreaded-code debug: Set address to watch:
#ifdef MULTITHREAD
	ADDR0 = a;
#endif

	/* Make sure we start with primary restart file: */
	RESTARTFILE[0] = ((MODULUS_TYPE == MODULUS_TYPE_MERSENNE) ? 'p' : 'f');
	strcpy(g_cstr, RESTARTFILE);
	// G-check applies to primality/Fermat and PRP/Mersenne (but just to this full-PRP phase, not to any ensuing PRP-CF step):
	DO_GCHECK = ( (TEST_TYPE == TEST_TYPE_PRIMALITY) && (MODULUS_TYPE == MODULUS_TYPE_FERMAT) && (use_lowmem < 2) )
				|| ( (TEST_TYPE == TEST_TYPE_PRP) )
				|| ( (TEST_TYPE == TEST_TYPE_PM1) && (use_lowmem < 2) );	// v21: p-1 stage 1, see below
	/* v21: Gerbicz check for p-1 stage 1.

	Stage 1 computes x <- x^2 * 3^b per iteration, b the next bit of the prime-powers product E, so after each block of
	L = ITERS_BETWEEN_GCHECK_UPDATES iterations x_{(k+1)L} = x_{kL}^(2^L) * 3^(c_k), c_k the value of the L-bit chunk of E
	consumed in block k (first-consumed bit most significant). With b[] the running product of the x_{kL} (seeded with
	the epoch's starting residue u0 = x_0) and d[] its copy from the previous check, the PRP identity b == u0 * d^(2^L)
	acquires one correction factor:

		b == u0 * d^(2^L) * 3^C,    C = sum of c_k over every block of the current epoch up to the check point.

	C is a function of E and the iteration count only, so it is recomputed from PM1_S1_PRODUCT at each check; 3^C is
	formed by running the stage 1 powering machinery itself with the bits of C in place of the exponent bits, and is
	applied as one 2-input modmul. Everything else - the block updates, the redundant d[] copy and its checksums, the
	.G rollback on a failed check - is the PRP code unchanged.

	Two consequences of stage 1 having *live* multiply-by-base bits, which the PRP check never has to think about:
	(a) the check-product squarings and the correction modmuls read their multiply-by-base bit from the same global
	    array the carry step uses for the stage 1 powering, so that array is swapped for a private one (zeroed, or
	    holding the bits of C) around every such call and restored afterwards; (b) the seed u0 is a full residue
	    when an epoch starts from a loaded residue rather than from 3, so it is kept as an array (u0[]).

	Savefiles: the check-product is appended after the error counts (not inserted in the PRP slot, which older
	readers parse positionally), preceded by an 8-byte epoch-start field; a p-1 savefile without it starts a new
	epoch from the residue it holds. Stage 2 has no Gerbicz check; DO_GCHECK is cleared before it starts.

	Why not Jacobi here: squaring maps every value into the quadratic residues, so J(x_{k+1}) = J(3)^b whatever x_k
	was - a residue corrupted at iteration k carries exactly the expected symbol from k+1 on. The stage 1 Jacobi
	checks (restart-file read, final residue) therefore only guard the conversion/savefile path; the arithmetic
	is guarded by this check, and by nothing at all in LowMem=2 mode. */
	if(TEST_TYPE == TEST_TYPE_PM1) {
		if(DO_GCHECK) {
			/* v21: Gerbicz interval for p-1 stage 1. The PRP value (10^6 iterations, block L = 1000) is 14-55 hours of
			exposure at 100M-digit exponents; overhead is ~2/L whatever the interval. Constraints from the block
			bookkeeping: interval = L^2, L | CheckInterval | L^2 - and with the >4-thread CheckInterval default of
			10^5 the only admissible L is 1000, so p-1 defaults CheckInterval to 10^4 unless the user set it (two
			savefile writes per checkpoint are no burden). Then: GerbiczCheckInterval from mlucas.ini if set and
			admissible, else the smallest admissible L >= 100 whose L^2 iterations take at least ~2 hours at the
			mlucas.cfg per-iteration time, capped at L = 1000 - i.e. the automatic rule only shortens the interval
			on slow, large runs: */
			if(!check_interval && ITERS_BETWEEN_CHECKPOINTS > 10000) {
				ITERS_BETWEEN_CHECKPOINTS = 10000;
				snprintf(cbuf,sizeof(cbuf), "p-1: using CheckInterval = 10000 (the >4-thread default of 100000 would force the Gerbicz block to L = 1000; set CheckInterval in %s to override).\n",MLUCAS_INI_FILE);
				mlucas_fprint(cbuf,1);
			}
			{
				const uint32 CI = ITERS_BETWEEN_CHECKPOINTS; uint32 L, Lsel = 0, Lmin = 0, Lmax = 0;
				#define PM1_L_ADMISSIBLE(L) ((CI % (L)) == 0 && (((uint64)(L)*(L)) % CI) == 0 && (uint64)(L)*(L) <= 0x7FFFFFFFull)
				for(L = 100; L <= CI; L++) { if(PM1_L_ADMISSIBLE(L)) { if(!Lmin) Lmin = L; Lmax = L; } }
				ASSERT(Lmin != 0, "No admissible Gerbicz block length for this CheckInterval - it must be a multiple of 100 with a square multiple <= 2^31.");
				if(PM1_GCHECK_INTERVAL) {
					for(L = 100; (uint64)L*L < (uint64)PM1_GCHECK_INTERVAL; L++);
					if((uint64)L*L == (uint64)PM1_GCHECK_INTERVAL && L <= CI && PM1_L_ADMISSIBLE(L)) {
						Lsel = L;
					} else {
						snprintf(cbuf,sizeof(cbuf), "WARN: GerbiczCheckInterval = %d is not usable with CheckInterval = %u: it must be L^2 with L dividing CheckInterval and CheckInterval dividing L^2 (e.g. ",PM1_GCHECK_INTERVAL,CI);
						for(L = Lmin, i = 0; L <= Lmax && i < 6; L++) { if(PM1_L_ADMISSIBLE(L)) { snprintf(cbuf+strlen(cbuf),sizeof(cbuf)-strlen(cbuf),"%s%" PRIu64,(i ? ", " : ""),(uint64)L*L); i++; } }
						snprintf(cbuf+strlen(cbuf),sizeof(cbuf)-strlen(cbuf),"). Using the automatic choice instead.\n");
						mlucas_fprint(cbuf,1);
					}
				}
				if(!Lsel) {
					double t_iter = CFG_MSEC_PER_ITER*1.0e-3, bound = (t_iter > 0.0) ? sqrt(7200.0/t_iter) : 1000.0;
					if(bound > 1000.0) bound = 1000.0;
					for(L = Lmin; L <= Lmax; L++) { if(PM1_L_ADMISSIBLE(L) && (double)L >= bound) { Lsel = L; break; } }
					if(!Lsel) Lsel = (Lmax < 1000) ? Lmax : 1000;	// no admissible L >= bound: take the largest one up to 1000
					while(Lsel > Lmin && !PM1_L_ADMISSIBLE(Lsel)) Lsel--;
				}
				#undef PM1_L_ADMISSIBLE
				ITERS_BETWEEN_GCHECK_UPDATES = (int)Lsel;	ITERS_BETWEEN_GCHECKS = (int)(Lsel*Lsel);
				snprintf(cbuf,sizeof(cbuf), "p-1 stage 1 Gerbicz check every %d iterations (block L = %d%s%s).\n",ITERS_BETWEEN_GCHECKS,ITERS_BETWEEN_GCHECK_UPDATES,
					(PM1_GCHECK_INTERVAL && ITERS_BETWEEN_GCHECKS == PM1_GCHECK_INTERVAL) ? ", from GerbiczCheckInterval" : ", automatic",
					(CFG_MSEC_PER_ITER > 0.0) ? "" : "; no mlucas.cfg timing available");
				mlucas_fprint(cbuf,1);
			}
			j = ((ITERS_BETWEEN_CHECKPOINTS+63) >> 6) + 2;
			if(gchk_bits == 0x0 || gchk_bits_len < (uint32)j) {
				if(gchk_bits_ptmp) free((void *)gchk_bits_ptmp);
				gchk_bits_ptmp = ALLOC_UINT64(gchk_bits_ptmp, j);	if(!gchk_bits_ptmp){ sprintf(cbuf, "ERROR: unable to allocate the p-1 Gerbicz-check bit array in main.\n"); fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf); }
				gchk_bits = ALIGN_UINT64(gchk_bits_ptmp);	gchk_bits_len = j;
			}
			mi64_clear(gchk_bits, gchk_bits_len);
			ASSERT(u0 != 0x0 && g2 != 0x0, "p-1 Gerbicz-check arrays not allocated!");
		} else {
			snprintf(cbuf,sizeof(cbuf), "WARN: Low-memory run mode: p-1 stage 1 will run with NO arithmetic error check (the Gerbicz check needs the extra residue arrays).\n");
			mlucas_fprint(cbuf,1);
		}
	}
	// v19: If PRP test, make sure Gerbicz-checkproduct interval divides checkpoint-writing one:
	if(DO_GCHECK) {
		i = ITERS_BETWEEN_GCHECKS;
		j = ITERS_BETWEEN_GCHECK_UPDATES;
		k = ITERS_BETWEEN_CHECKPOINTS;
		ASSERT(i == j*j, "#iterations between Gerbicz-checksum updates must = sqrt(#iterations between residue-integrity checks)");
		ASSERT(i%k == 0 && k%j == 0, "G-checkproduct update interval must divide savefile-update one, which must divide the G-check interval");
	}
	// v21: The Jacobi residue check applies to production (non-selftest) LL tests of Mersenne numbers - cf. jacobi_check():
	do_jcheck = JACOBI_CHECK && !INTERACT && (TEST_TYPE == TEST_TYPE_PRIMALITY) && (MODULUS_TYPE == MODULUS_TYPE_MERSENNE);

	// PRP-test: Init bitwise multiply-by-base array - cf. comment re. modified Fermat-PRP needed by Gerbicz check
	// above ==> all bits = 0 for Mersenne-PRP-test, rather than all-ones-with-least-significant-bit-0 as for the
	// unmodified Fermat-PRP test of an M(p). Thus no need to call mi64_brev to put bitmap in BRed form used by LR modpow:
	if(TEST_TYPE == TEST_TYPE_PRP) {	// No need to replace with if(DO_GCHECK) here, since Pepin test is all-squarings
		j = (ITERS_BETWEEN_CHECKPOINTS+63) >> 6;
		mi64_clear(BASE_MULTIPLIER_BITS,j);
	}

READ_RESTART_FILE:
	gcheck_passed_ihi = 0;	// Whatever we resume from, nothing past it has been checked yet

	if(!INTERACT)	// Only do the restart-file stuff if it's not a self-test
	{	// 27 Nov 2021: If hit successive G-check errors, on try 2 g_cstr already has the .G extension, end up with doubled .G.G and
		if(ierr == ERR_GERBICZ_CHECK) {	// "file not found" assertion-exit. So add a re-init of g_cstr == RESTARTFILE before strcat()
			strcpy(g_cstr, RESTARTFILE); strcat(g_cstr, ".G");
		} else if(s2_continuation) {
			strcpy(g_cstr, RESTARTFILE); strcat(g_cstr, ".s1");
		} else if(do_jcheck) {
			/* v21: With the Jacobi check on, every restart-file read walks the chain p -> q -> .J -> .J1 -> scratch, indexed by
			jchk_file: a file that fails to read, fails to convert, or fails the Jacobi check on read is skipped for the next.
			On a checkpoint-time Jacobi failure the failure site sets the starting position from the consecutive-failure count,
			so a file which passed on read but led straight to another failure (a corrupt residue passes the check with
			probability 1/2) is not tried twice. Reaching the end of the chain starts the run from scratch: */
			strcpy(g_cstr, RESTARTFILE); g_cstr[0] = ((MODULUS_TYPE == MODULUS_TYPE_MERSENNE) ? 'p' : 'f');
			if(jchk_file == 1) { g_cstr[0] = 'q'; }
			else if(jchk_file == 2) { strcat(g_cstr, ".J"); }
			else if(jchk_file == 3) { strcat(g_cstr, ".J1"); }
		}
		/* See if there's a restart file: */
		if(do_jcheck && jchk_file >= 4)
			fp = 0x0;	// v21: Jacobi rollback chain exhausted - handled as "no restart file" below
		else
			fp = mlucas_fopen(g_cstr, "rb");
		/* If so, read the savefile: */
		if(fp) {
			if(TEST_TYPE == TEST_TYPE_PRP) {
				dum = PRP_BASE;
				ASSERT(use_lowmem < 2, "PRP-test mode not available in Low-memory[2] run mode!");
			}
			i = read_ppm1_savefiles(g_cstr, p, &j, fp, &itmp64,
												(uint8 *)arrtmp      , &Res64,&Res35m1,&Res36m1,	// Primality-test residue
												(uint8 *)e_uint64_ptr, &i1   ,&i2     ,&i3     );// v19: G-check residue
			fclose(fp); fp = 0x0;
			if(!i) {
				/* First print any error message that may have been issued during the above function call: */
				if(strstr(cbuf, "read_ppm1_savefiles"))
					mlucas_fprint(cbuf,1);
				/* And now for the official spokesmessage: */
				snprintf(cbuf,sizeof(cbuf), "ERROR: read_ppm1_savefiles Failed on savefile %s!\n",g_cstr);
				mlucas_fprint(cbuf,1);

				if(ierr == ERR_GERBICZ_CHECK) {
					sprintf(cbuf,"Failed to correctly read last-good-Gerbicz-check data savefile!");
					mlucas_fprint(cbuf,0); ASSERT(0,cbuf);
				} else if(do_jcheck) {	// v21: next file in the Jacobi rollback chain
					jchk_file++;	goto READ_RESTART_FILE;
				} else if(g_cstr[0] != 'q') {
					g_cstr[0] = 'q';	goto READ_RESTART_FILE;
				} else {
					sprintf(cbuf,"Failed to correctly read both primary or secondary savefile!");
					mlucas_fprint(cbuf,0); ASSERT(0,cbuf);
				}
			}
			// read_ppm1_savefiles() writes *ilo (itmp64) only once it has parsed the nsquares field, so itmp64 is meaningless after a failed read.
			// Hence this check and the narrowing to ilo come after the if(!i) fallback above, i.e. only for a savefile that was read successfully:
			// v20: E.g. distributed deep p-1 S2 may use B2 >= 2^32, so the nsquares field in savefiles is r/w
			// as a uint64. ilo is a uint32, so a value that does not fit must be an explicit error: truncating
			// it silently resumes from the wrong iteration, which then drives the stage-1-complete test and
			// PM1_GCHECK_EPOCH_START. read_ppm1_savefiles() range-checks this only on its primality-test branch:
			if(itmp64 > 0xFFFFFFFFull) {
				snprintf(cbuf,sizeof(cbuf), "*** ERROR: Savefile %s has iteration count %" PRIu64 ", which exceeds the uint32 range this code path supports.\n", g_cstr, itmp64);
				ASSERT(0,cbuf);
			}
			ilo = (uint32)itmp64;
			/* v21: Jacobi-check the residue just read, before anything is built on it. This is the one check a freshly loaded
			residue gets: it catches a savefile written from an already-corrupt residue (the S-H checksum triplet only proves the
			file is self-consistent), and it is what makes rolling back through the chain safe. Not counted in NERR_JACOBI - the
			checkpoint-time failure that led here (if any) already was: */
			if(do_jcheck) {
				jsym = jacobi_check(p, arrtmp, (uint32)((p+63)>>6), 2, &jchk_tsec);
				jchk_tlast = getRealTime(); jchk_tdur = jchk_tsec;
				if(jsym == -1) {
					snprintf(cbuf,sizeof(cbuf), "Restart file %s (iteration %" PRIu64 ") passed the Jacobi check (%.1f sec).\n",g_cstr,itmp64,jchk_tsec);
					mlucas_fprint(cbuf,1);
				} else {
					snprintf(cbuf,sizeof(cbuf), "Restart file %s (iteration %" PRIu64 ") FAILED the Jacobi check (symbol = %d, %.1f sec) - its residue is corrupt; trying the next savefile in the chain.\n",g_cstr,itmp64,jsym,jchk_tsec);
					mlucas_fprint(cbuf,1);
					// q is a byte-for-byte copy of p, so a p that read fine but fails the check means q would too - skip it:
					jchk_file = (jchk_file == 0) ? 2 : jchk_file + 1;	goto READ_RESTART_FILE;
				}
			}
			/* v21: p-1 stage 1 restart-file read: Jacobi-check the loaded residue as an integrity check of the savefile and
			conversion path. The residue is 3^(prefix of E) whose parity is the last consumed exponent bit, so its symbol
			must be J(3|N) if that bit is 1, else +1 (the stage 1 seed 3 itself at iteration 0, the whole even E at the end):
			this cannot see an arithmetic error - squaring maps everything into the quadratic residues - but a damaged
			file or a broken FP->integer conversion shows up here. On a mismatch treat the file as unreadable: */
			if(TEST_TYPE == TEST_TYPE_PM1 && JACOBI_CHECK && jacobi_check_available()) {
				uint64 three = 3ull;
				int jexp = jacobi_check(p, &three, 0, 0, 0x0);	// J(3|N) (nlimb 0 = scalar): -1 for both Mersenne and Fermat moduli
				if(itmp64 > 0 && !((PM1_S1_PRODUCT[(itmp64-1)>>6] >> ((itmp64-1)&63)) & 1ull)) jexp = 1;
				jsym = jacobi_check(p, arrtmp, (uint32)((p+63+(MODULUS_TYPE == MODULUS_TYPE_FERMAT))>>6), 0, &jchk_tsec);
				if(jsym == jexp) {
					snprintf(cbuf,sizeof(cbuf), "Restart file %s (stage 1 iteration %" PRIu64 ") passed the Jacobi check (%.1f sec).\n",g_cstr,itmp64,jchk_tsec);
					mlucas_fprint(cbuf,1);
				} else {
					snprintf(cbuf,sizeof(cbuf), "Restart file %s (stage 1 iteration %" PRIu64 ") FAILED the Jacobi check (symbol = %d, expected %d, %.1f sec) - its residue is corrupt.\n",g_cstr,itmp64,jsym,jexp,jchk_tsec);
					mlucas_fprint(cbuf,1);
					if(g_cstr[0] != 'q' && ierr != ERR_GERBICZ_CHECK && !s2_continuation) {
						g_cstr[0] = 'q';	goto READ_RESTART_FILE;
					} else {
						ASSERT(0,"No usable p-1 savefile: the residue fails its Jacobi check. Delete the p-1 savefiles for this exponent to start over.");
					}
				}
			}
			// If user attempts to restart run with different PRP base than it was started with, ignore the new value and continue with the initial one:
			if(TEST_TYPE == TEST_TYPE_PRP && dum != PRP_BASE) {
				fprintf(stderr,"INFO: User-specified PRP-test base %u differs from value of %u read from savefile %s ... using the latter.\n",dum,PRP_BASE,g_cstr);
			}
			// If FFT-length-in-K field returns nonzero and is greater than kblocks (e.g. if ROEs caused switch to larger FFT length),
			// ***and user did not override via cmd-line*** (i.e. fft_length arg not set) reset FFT length and radix set accordingly.
			// v20: If FFTlen was upped due to ROE but err-freq sufficiently low, allow reversion of FFTlen, by skipping the 'if' body:
			//*** Oct 2021: to work safely, this needs to trigger reinit of the default-FFT-length-and-radix-set carry-thread data ***
		  #if USE_FFTLEN_REVERSION
			/* Clause #3: Use larger FFT length in savefile if ROE-frequecy is insufficiently low, defined as
			ROE-frequecy > [one larger-FFT-triggering ROE every 64 checkpoint intervals, on average], thus
			[NERR_ROE > ilo/(64*ITERS_BETWEEN_CHECKPOINTS)], or sans divide, (NERR_ROE<<6)*ITERS_BETWEEN_CHECKPOINTS > ilo]:
			*/
			if((j && j > kblocks) && !fft_length && (NERR_ROE<<6)*ITERS_BETWEEN_CHECKPOINTS > ilo) {
		  #else
			#warning INFO: Disallowing FFT-length reversion for borderline-ROE cases.
			if((j && j > kblocks) && !fft_length) { //^^^^^^^^^^^^^^^^^^^^^^
		  #endif
				kblocks = j;
				// Clear out current FFT-radix data, since get_preferred_fft_radix() expects that:
				for(i = 0; i < NRADICES; i++) { RADIX_VEC[i] = 0; }
				NRADICES = 0;
				goto SETUP_FFT;
			}
			/* On gcheck-error restart, if p near max for the given FFT length, there is a small chance the GEC-failure was caused
			by ROE aliasing, e.g. a floating-point convolution output X.4375 or Y.5625 which gets rounded to X or Y but where the
			exact integer output is really X+1 or Y-1, respectively. In such an case, restart from the last GEC checkpoint data with
			the same circular residue shift will simply reproduce the failure, i.e. report a ROE = |NINT(output) - output| = 0.4375.
			To avoid this infinite-loop-of-GEC-failures scenario, pseudorandomize the FFT inputs by fiddling the residue shift in such
			cases - easiest way is to simple double (mod p) the shift count, then do as normal, i.e. read the shift-removed packed-bit
			residue in last-good savefile and circular-shift it by the modified shift count before calling the convert_res_bytewise_FP()
			function to convert it to balanced-digit floating-point form. There is still a chance that the thus-fiddled FFT inputs will
			again lead to a fatal ROE in the resulting convolution outputs, but the odds of such an ROE again being of the "silent but
			deadly" aliased-ROE type are negligibly small. Even should such an improbability occur, if it does the program will once
			more pseudorandomize the FFT inputs by again mod-doubling the shift count, i.e. we'll never get stuck:
			*/
			if(ierr == ERR_GERBICZ_CHECK || ierr == ERR_JACOBI_CHECK) {	// v21: same reasoning applies to a Jacobi-check rollback
				MOD_ADD64(RES_SHIFT,RES_SHIFT,p,RES_SHIFT);
				snprintf(cbuf,sizeof(cbuf), "%s-check-error restart: Mod-doubling residue shift to avoid repeating any possible fractional-error aliasing in retry, new shift = %" PRIu64 "\n",(ierr == ERR_GERBICZ_CHECK) ? "Gerbicz" : "Jacobi",RES_SHIFT);
				mlucas_fprint(cbuf,1);
			}
			/* Allocate floating-point residue array and convert savefile bytewise residue to floating-point form, after
			first applying required circular shift read into the global RES_SHIFT during the above bytewise-savefile read.
			*/
			if(!convert_res_bytewise_FP((uint8 *)arrtmp, a, n, p)) {
				snprintf(cbuf,sizeof(cbuf), "ERROR: convert_res_bytewise_FP Failed on primality-test residue read from savefile %s!\n",g_cstr);
				mlucas_fprint(cbuf,0);
				if(do_jcheck) {	// v21: next file in the Jacobi rollback chain
					jchk_file++;	goto READ_RESTART_FILE;
				} else if(g_cstr[0] != 'q' && !(ierr == ERR_GERBICZ_CHECK)) {	// Secondary savefile only exists for regular checkpoint files
					g_cstr[0] = 'q';
					goto READ_RESTART_FILE;
				} else {
					ASSERT(0,cbuf);
				}
			}
			// v19: G-check residue - we only create savefile for PRP-phase of any PRP-CF run, i.e. always expect a G-check residue:
		  if(DO_GCHECK && TEST_TYPE == TEST_TYPE_PM1) {
			/* v21: p-1 stage 1: continue the check-product epoch if the file carried the product, else start a new epoch
			from the residue just loaded (which the Jacobi check above has vetted as far as it can): */
			if(PM1_GCHECK_FILE_HAS_PRODUCT) {
				if(!convert_res_bytewise_FP((uint8 *)e_uint64_ptr, b, n, p)) {
					snprintf(cbuf,sizeof(cbuf), "ERROR: convert_res_bytewise_FP Failed on Gerbicz-check residue read from savefile %s!\n",g_cstr);
					mlucas_fprint(cbuf,0); ASSERT(0,cbuf);
				}
				memset(u0, 0, npad*sizeof(double));	u0[0] = PRP_BASE;	PM1_GCHECK_EPOCH_START = 0;
			} else if(ilo % ITERS_BETWEEN_GCHECK_UPDATES == 0) {
				memcpy(b, a, nbytes);	memcpy(u0, a, nbytes);	PM1_GCHECK_EPOCH_START = (uint32)ilo;
				snprintf(cbuf,sizeof(cbuf), "Savefile %s carries no Gerbicz check-product; starting a new check epoch at stage 1 iteration %u.\n",g_cstr,PM1_GCHECK_EPOCH_START);
				mlucas_fprint(cbuf,1);
			} else {
				/* The check-product is a product of residues at multiples of the block length L, so an epoch can only start
				at one. A file written by an interrupt (or by a version without the product) can be at any iteration, so
				leave the check off until the next checkpoint, which after a restart is always a multiple of CheckInterval
				and hence of L, and start the epoch there - see the end of the checkpoint loop below: */
				PM1_GCHECK_EPOCH_START = PM1_GCHECK_EPOCH_PENDING;
				snprintf(cbuf,sizeof(cbuf), "Savefile %s carries no Gerbicz check-product and is at stage 1 iteration %u, not a multiple of the Gerbicz block length %d; the new check epoch starts at the next checkpoint.\n",g_cstr,(uint32)ilo,ITERS_BETWEEN_GCHECK_UPDATES);
				mlucas_fprint(cbuf,1);
			}
			memcpy(d, b, nbytes);	s1 = sum64(b_uint64_ptr, npad); s2 = s3 = s1;
			ierr = 0;
		  } else if(DO_GCHECK) {
			// Cf. the matching comment at the convert_res_FP_bytewise(b,...) write call: the G-check product
			// carries no residue shift, so read it back without applying one (Fermat-mod only - see there):
			uint64 sv_shift = RES_SHIFT; uint32 sv_sign = RES_SIGN;
			if(MODULUS_TYPE == MODULUS_TYPE_FERMAT) { RES_SHIFT = 0ull; RES_SIGN = 0; }
			i = convert_res_bytewise_FP((uint8 *)e_uint64_ptr, b, n, p);
			RES_SHIFT = sv_shift; RES_SIGN = sv_sign;
			if(!i) {
				snprintf(cbuf,sizeof(cbuf), "ERROR: convert_res_bytewise_FP Failed on Gerbicz-check residue read from savefile %s!\n",g_cstr);
				mlucas_fprint(cbuf,0); ASSERT(0,cbuf);
			} else {
				ierr = 0;
				s1 = sum64(b_uint64_ptr, npad); s2 = s3 = s1;	// Init triply-redundant checksum of G-checkproduct
			}
		  }
			if(ierr == ERR_JACOBI_CHECK) ierr = 0;	// v21: Jacobi rollback target read and vetted - resume from it
			jchk_file = 0;	// v21: any later restart-file read starts from the primary savefile again
			if(ilo == 0) {	// Holds no completed iterations - written by an interrupt that arrived before the first one finished.
				// Formerly an assertion, which every relaunch then hit again. Nothing is lost by starting over:
				snprintf(cbuf,sizeof(cbuf), "INFO: restart file %s holds no completed iterations ... starting run from scratch.\n",g_cstr);
				mlucas_fprint(cbuf,1);
				restart = FALSE;
			} else {
				ihi = ilo+ITERS_BETWEEN_CHECKPOINTS;
				/* If for some reason last checkpoint was at a non-multiple of ITERS_BETWEEN_CHECKPOINTS, round down: */
				ihi-= ihi%ITERS_BETWEEN_CHECKPOINTS;
				// Will check below: if ihi > maxiter, will reset == maxiter
				restart = TRUE;
			}
			/*** already closed restart file ***/
		}
		else /* if(!fp) */
		{
			/* If we're on the primary restart file, set up for secondary: */
			if(ierr == ERR_GERBICZ_CHECK) {
				/* The last-good-Gerbicz-check savefile is only written once a check has passed, so it is absent after a
				failure of the run's first check: restart from scratch, as the failure message promises. NERR_GCHECK is
				reset only per assignment, so with no .G file it counts this run's failures; a failure which recurs on
				every retry is not transient, so stop loudly rather than loop (worktodo entry and savefiles are kept): */
				if(NERR_GCHECK > 3) {
					snprintf(cbuf,sizeof(cbuf), "ERROR: %u Gerbicz-check failures and no last-good-Gerbicz-check savefile %s; restarting from scratch has not cleared the error. Please check this machine for hardware errors.\n",NERR_GCHECK,g_cstr);
					mlucas_fprint(cbuf,1); ASSERT(0,cbuf);
				}
				snprintf(cbuf,sizeof(cbuf), "INFO: Last-good-Gerbicz-check savefile %s not found...restarting run from scratch.\n",g_cstr);
				mlucas_fprint(cbuf,1);
				ierr = 0; restart = FALSE;
			} else if(s2_continuation) {	// Secondary savefile only exists for regular checkpoint files
				snprintf(cbuf,sizeof(cbuf), "INFO: Needed restart file %s not found...moving on to next assignment in %s.\n",g_cstr,WORKFILE);
				mlucas_fprint(cbuf,1);
				goto GET_NEXT_ASSIGNMENT;
			} else if(do_jcheck && jchk_file < 4) {	// v21: Jacobi rollback chain: this file is absent, try the next
				if(jchk_file <= 1 || ierr == ERR_JACOBI_CHECK) {	// .J/.J1 are normally absent on a fresh start - don't mention them then
					snprintf(cbuf,sizeof(cbuf), "INFO: restart file %s not found...looking for the next one.\n",g_cstr);
					mlucas_fprint(cbuf,1);
				}
				jchk_file++;	goto READ_RESTART_FILE;
			} else if(do_jcheck) {	// v21: chain exhausted
				if(ierr == ERR_JACOBI_CHECK)
					sprintf(cbuf, "INFO: no restart file passes the Jacobi check...starting run from scratch.\n");
				else
					sprintf(cbuf, "INFO: no restart file found...starting run from scratch.\n");
				mlucas_fprint(cbuf,1);
				ierr = 0; restart = FALSE; jchk_file = 0;
			} else if(g_cstr[0] != 'q') {
				snprintf(cbuf,sizeof(cbuf), "INFO: primary restart file %s not found...looking for secondary...\n",g_cstr);
				mlucas_fprint(cbuf,1);
				g_cstr[0] = 'q';
				goto READ_RESTART_FILE;
			} else {
				sprintf(cbuf, "INFO: no restart file found...starting run from scratch.\n");
				mlucas_fprint(cbuf,1);
			}
		}	/* endif(fp) */
	}	/* endif(!INTERACT)	*/

	if(!restart) {
		/*...set initial iteration loop parameters...	*/
		ilo = 0;
		// A p-1 stage 1 interval must not exceed ITERS_BETWEEN_CHECKPOINTS: the loop below copies only that many bits of the
		// stage 1 prime-powers product into BASE_MULTIPLIER_BITS per interval, and the carry step reads bit (iter-1) % ITERS_BETWEEN_CHECKPOINTS.
		// A command-line p-1 run is INTERACT, and its timing_test_iters is the full product bit length, which is normally larger:
		if(INTERACT && TEST_TYPE == TEST_TYPE_PM1)
			ihi = MIN(timing_test_iters, (uint32)ITERS_BETWEEN_CHECKPOINTS);
		else if(INTERACT)
			ihi = timing_test_iters;
		else
			ihi = ITERS_BETWEEN_CHECKPOINTS;
	}

	ASSERT(MODULUS_TYPE,"MODULUS_TYPE not set!");
	ASSERT(MODULUS_TYPE <= MODULUS_TYPE_MAX,"MODULUS_TYPE out of range!");

	/* If at the start of a p-1 or primality test, set the initial seed for the run: */
	ASSERT(TEST_TYPE <= TEST_TYPE_MAX,"Given TEST_TYPE not supported!");
	if(ilo == 0)
	{
		/* The G-check power-of-2 correction belongs to the b[] product being (re)seeded below, so restart it too.
		On resume it comes back from the savefile instead, but a from-scratch start - the next assignment of a
		multi-exponent run, or a restart after a failed G-check with no .G savefile - would otherwise inherit
		the previous run's value: the Fermat-mod accumulator would carry it straight into the first check, and
		the Mersenne-mod first-check recovery only overwrites it when the new run has a nonzero shift: */
		GCHECK_SHIFT = 0ull;
		// A Mersenne PRP test seeds the residue with the PRP base, and the first squaring of that seed is only known to
		// be exact if the base fits in one FFT word: much larger bases can give a wrong residue that the Gerbicz check
		// cannot see, since it only checks the squarings that follow. Only the FFT length the seed is squared at matters,
		// so a restart at a larger FFT length is not checked again:
		if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE && TEST_TYPE == TEST_TYPE_PRP && PRP_BASE >= (1u << (uint32)ceil(1.0*p/n))) {
			fprintf(stderr, "ERROR: PRP test of %s with base %u at FFT length %u K: the base must be < 2^%u at this FFT length.\n",PSTRING,PRP_BASE,kblocks,(uint32)ceil(1.0*p/n));
			return ERR_EXPONENT_ILLEGAL;
		}
		memset(a, 0, npad*sizeof(double));
		if(b) memset(b, 0, npad*sizeof(double));
		if(c) memset(c, 0, npad*sizeof(double));
		if(d) memset(d, 0, npad*sizeof(double));

		/* Always use 3 as the p-1 and Pepin-test seed, and 4 for the LL-test seed. For PRP-test, use seed set in worktodo assignment line: */
		if(TEST_TYPE == TEST_TYPE_PM1) {
			iseed = PRP_BASE;
			if(DO_GCHECK) {	// v21: Gerbicz check-product and epoch seed both start from the stage 1 seed:
				b[0] = d[0] = PRP_BASE;	s1 = s2 = s3 = PRP_BASE;
				memset(u0, 0, npad*sizeof(double));	u0[0] = PRP_BASE;	PM1_GCHECK_EPOCH_START = 0;
			}
		} else if(TEST_TYPE == TEST_TYPE_PRP) {	// v21: Enable G-check also for Fermat Pepin test, but use separate clause below due to the PRP_BASE-used-for-something-else issue
			iseed = b[0] = d[0] = PRP_BASE;	// Init the Gerbicz residue-product accumulator b[] and its redundant copy d[].
											// On restart b[] inited via full-bytewise-array read from savefile.
			s1 = s2 = s3 = PRP_BASE;	// Init triply-redundant checksum of G-checkproduct
		} else if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE && TEST_TYPE == TEST_TYPE_PRIMALITY)
			iseed = 4;
		else	// Pepin test: If using G-check, init these = 3 rather than = PRP_BASE, since for Fermat moduli, PRP_BASE
			iseed = b[0] = d[0] = s1 = s2 = s3 = 3;	// instead is used to implement the random-residue-shift offset scheme

		// In theory could allow residue-shift during P-1, at least in stage 1, but in practice need the BASE_MULTIPLIER_BITS array
		// to hold the part of the stage 1 prime-powers product needed for the current iteration interval of the stage 1 powering:
		if(TEST_TYPE == TEST_TYPE_PM1) {
			ASSERT(RES_SHIFT == 0ull, "Shifted residues unsupported for p-1!\n");
			RES_SHIFT = 0ull; a[0] = iseed;
		} else if(RADIX_VEC[0] < 16) {
			// v21 (#119): The CY (carry) routines for a leading FFT radix < 16 do not support nonzero
			// residue shifts - they WARN + return ERR_ASSERT on RES_SHIFT != 0 (see e.g. the guard at the
			// top of radix8_ditN_cy_dif1.c). Fermat-mod, however, applies a random default shift whenever
			// the user specifies none, so a leading-radix-<16 radix set (e.g. the 2K {8,8,16} set) would
			// abort mid-carry-step even for an otherwise-valid production invocation, and even an explicit
			// '-shift 0' does not help in the cases where the shift is (re)randomized below. So for a leading
			// radix < 16, force shift 0 - as in the p-1 branch above, a zero shift simply routes the initial
			// seed straight into a[0] - and if a nonzero shift was requested (explicitly via -shift, or
			// implicitly via the Fermat-mod random default), emit an informational note rather than aborting:
			if(parse_cmd_args_get_shift_value() != 0ull) {	// != 0 catches both an explicit nonzero -shift and -1 = "-shift unspecified" (=> would-be random)
				snprintf(cbuf,sizeof(cbuf), "INFO: Leading FFT radix %u is < 16, which does not support shifted residues; setting residue shift = 0.\n", RADIX_VEC[0]);
				mlucas_fprint(cbuf,-INTERACT);
			}
			RES_SHIFT = 0ull; a[0] = iseed;
		} else {
			// Apply initial-residue shift - if user has not set one via cmd-line or current value >= p, randomly choose a value in [0,p).
			// [Note that the RNG is inited as part of the standard program-start-sequence, via function host_init().]
			if(RES_SHIFT == -1ull || RES_SHIFT >= p) {	// Since 0 a valid value of RES_SHIFT, treat -1 as "uninited"
				itmp64 = 0ull;
				while(!itmp64) {	// Eliminate the small probability of the roulette wheel coming up 0
					itmp64 = rng_isaac_rand() % p;
				}
				RES_SHIFT = itmp64;
			} else if(RES_SHIFT == 0) {	// This is needed for multi-exponent runs in which the first assignment is a partially-complete v17 run:
				itmp64 = parse_cmd_args_get_shift_value();
				if(itmp64 == -1ull)	// -1 indicates "-shift not specified on command line", in which case we init-to-random since this is a v18 run-from-scratch
					RES_SHIFT = rng_isaac_rand() % p;
				else	// Otherwise set shift to whatever value was specified on command line
					RES_SHIFT = itmp64 % p;
			}
			// Since residue is otherwise 0, use shifted-carryin function on double-precision padded-array residue:
			itmp64 = shift_word(a, n, p, RES_SHIFT, (double)iseed);	// Note return value (specifically high 7 bytes thereof) is an unpadded index
			ASSERT((itmp64 >>  8) < n                , "Return value of shift_word(): unpadded-array-index out of range!");
			ASSERT((itmp64 & 255) < ceil((double)p/n), "Return value of shift_word(): bit-in-array-word value out of range!");
		}
		/* Mersenne-PRP: the seed is a user-settable base < 2^32, but both branches above store it as one un-normalized
		double - a[0] = iseed, or shift_word()'s iseed * 2^(bit offset in word) * DWT weight - and b[0] = d[0] = PRP_BASE
		likewise. The rounding error of that single pre-weighted word, once squared, can exceed 0.5 unless the base is
		small: depending on the shift this gives a silent wrong residue for bases as small as 1001, or a roundoff error,
		and a b[0] wider than its FFT word trips convert_res_FP_bytewise() at the first checkpoint. So rebuild all three
		from the packed-integer seed with the balanced-digit conversion a restart uses: a[] shifted, b[] and d[] unshifted: */
		if(TEST_TYPE == TEST_TYPE_PRP && MODULUS_TYPE == MODULUS_TYPE_MERSENNE) {
			j = (p+63)>>6;
			mi64_clear(arrtmp, j);	arrtmp[0] = PRP_BASE;	// convert_res_bytewise_FP applies RES_SHIFT to its input in place
			memset(a, 0, npad*sizeof(double));
			i = convert_res_bytewise_FP((uint8 *)arrtmp, a, n, p);
			ASSERT(i, "convert_res_bytewise_FP failed on PRP seed!");
			// mers_mod_square() skips its initial forward-DWT weighting when ilo == 0 and a[1] == 0, because it expects
			// such an input to be a single word that shift_word() has already weighted. In that case, weight the now
			// pure-integer seed digits here; otherwise (a[1] != 0) leave them unweighted, as mers_mod_square() will weight them:
			if(a[1] == 0.0) {
				const uint32 sw_seed = n - (uint32)(p % n);
				for(i = 0; i < (uint32)n; i++) {
				#ifdef USE_AVX512
					k = (i & mask03) + br16[i&15];
				#elif defined(USE_AVX)
					k = (i & mask02) + br8[i&7];
				#elif defined(USE_SSE2)
					k = (i & mask01) + br4[i&3];
				#else
					k = i;
				#endif
					k += ( (k >> DAT_BITS) << PAD_BITS );
					if(a[k] != 0.0)	// Same forward weight 2^((i*sw mod n)/n) as shift_word() applies:
						a[k] *= pow(2.0, (double)(((uint64)i*sw_seed) % n)/n);
				}
			}
			if(b) {
				const uint64 shift_save = RES_SHIFT;	RES_SHIFT = 0ull;
				mi64_clear(arrtmp, j);	arrtmp[0] = PRP_BASE;
				memset(b, 0, npad*sizeof(double));
				i = convert_res_bytewise_FP((uint8 *)arrtmp, b, n, p);
				RES_SHIFT = shift_save;
				ASSERT(i, "convert_res_bytewise_FP failed on Gerbicz-check PRP seed!");
				if(d) memcpy(d, b, npad*sizeof(double));
				s1 = sum64(b_uint64_ptr, npad); s2 = s3 = s1;	// Init triply-redundant checksum of G-checkproduct, as on restart
			}
		}
	} else if(DO_GCHECK) {
		/* v21: The "Shifted residues unsupported for Pépin test with Gerbicz check!" assertion that used to sit
		here is gone: the Fermat-mod G-check now carries its own (mod 2p) power-of-2 correction accumulator, so a
		nonzero shift works. Note the assertion only ever guarded the *resume* path anyway (a from-scratch Pépin
		run happily picked a random nonzero shift and then failed its first G-check), so it turned "wrong check"
		into "cannot resume", rather than preventing the combination. */
		memcpy(d, b, nbytes);	// If doing a PRP test, init redundant copy d[] Gerbicz residue-product accumulator b[].
	}

	if(restart) {
		if (MODULUS_TYPE == MODULUS_TYPE_FERMAT) snprintf(cbuf,sizeof(cbuf), "Restarting %s at iteration = %u, residue shift count = %" PRIu64 ".\nRes64,Res35m1,Res36m1: %016" PRIX64 ",%" PRIu64 ",%" PRIu64 "\n",PSTRING,ilo,RES_SHIFT,Res64,Res35m1,Res36m1);
		else snprintf(cbuf,sizeof(cbuf), "Restarting %s at iteration = %u. Res64: %016" PRIX64 ", residue shift count = %" PRIu64 "\n",PSTRING,ilo,Res64,RES_SHIFT);
		mlucas_fprint(cbuf,0);
	}

	/*...Restart and FFT info.	*/
	snprintf(cbuf,sizeof(cbuf),"%s: using FFT length %uK = %u 8-byte floats, initial residue shift count = %" PRIu64 "\n",PSTRING,kblocks,n,RES_SHIFT);
	sprintf(g_cstr,"This gives an average %20.15f bits per digit\n",1.0*p/n);	strcat(cbuf,g_cstr);
	if(TEST_TYPE == TEST_TYPE_PRP) {
		sprintf(g_cstr,"The test will be done in form of a %u-PRP test.\n",PRP_BASE);	strcat(cbuf,g_cstr);
	}
	// If self-test (INTERACT = True), echo only to stderr (uint32 flag > 1);
	// otherwise echo only to logfile (flag = 0); use -INTERACT to set flag appropriately
	mlucas_fprint(cbuf,-INTERACT);

/*...main loop...	*/
/******************* AVX debug stuff: *******************/
#if 0
	int jj,ipad;
	// Use RNG to populate data array:
	rng_isaac_init(TRUE);
	double pow2_dmult = 1024.0*128.0;	// Restrict inputs to 18 bits, which in balanced-digit representation
										// means restricting multiplier of random-inputs-in-[-1,+1] below to 2^17
	for(jj = 0; jj < n; jj += 16) {
		ipad = jj + ( (jj >> DAT_BITS) << PAD_BITS );	/* padded-array fetch index is here */
		// All the inits are w.r.to an un-SIMD-rearranged ...,re,im,re,im,... pattern:
	#ifdef USE_AVX512
		a[ipad+br16[ 0]] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re0
		a[ipad+br16[ 1]] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im0
		a[ipad+br16[ 2]] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re1
		a[ipad+br16[ 3]] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im1
		a[ipad+br16[ 4]] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re2
		a[ipad+br16[ 5]] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im2
		a[ipad+br16[ 6]] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re3
		a[ipad+br16[ 7]] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im3
		a[ipad+br16[ 8]] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re4
		a[ipad+br16[ 9]] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im4
		a[ipad+br16[10]] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re5
		a[ipad+br16[11]] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im5
		a[ipad+br16[12]] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re6
		a[ipad+br16[13]] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im6
		a[ipad+br16[14]] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re7
		a[ipad+br16[15]] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im7
	#elif defined(USE_AVX)
		a[ipad+br8[0]  ] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re0
		a[ipad+br8[1]  ] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im0
		a[ipad+br8[2]  ] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re1
		a[ipad+br8[3]  ] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im1
		a[ipad+br8[4]  ] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re2
		a[ipad+br8[5]  ] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im2
		a[ipad+br8[6]  ] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re3
		a[ipad+br8[7]  ] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im3
		a[ipad+br8[0]+8] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re4
		a[ipad+br8[1]+8] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im4
		a[ipad+br8[2]+8] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re5
		a[ipad+br8[3]+8] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im5
		a[ipad+br8[4]+8] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re6
		a[ipad+br8[5]+8] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im6
		a[ipad+br8[6]+8] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re7
		a[ipad+br8[7]+8] = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im7
	#elif defined(USE_SSE2)
		a[ipad+br4[0]   ]= DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re0
		a[ipad+br4[1]   ]= DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im0
		a[ipad+br4[2]   ]= DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re1
		a[ipad+br4[3]   ]= DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im1
		a[ipad+br4[0]+4 ]= DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re2
		a[ipad+br4[1]+4 ]= DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im2
		a[ipad+br4[2]+4 ]= DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re3
		a[ipad+br4[3]+4 ]= DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im3
		a[ipad+br4[0]+8 ]= DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re4
		a[ipad+br4[1]+8 ]= DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im4
		a[ipad+br4[2]+8 ]= DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re5
		a[ipad+br4[3]+8 ]= DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im5
		a[ipad+br4[0]+12]= DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re6
		a[ipad+br4[1]+12]= DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im6
		a[ipad+br4[2]+12]= DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re7
		a[ipad+br4[3]+12]= DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im7
	#else
		a[ipad+ 0]       = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re0
		a[ipad+ 1]       = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im0
		a[ipad+ 2]       = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re1
		a[ipad+ 3]       = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im1
		a[ipad+ 4]       = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re2
		a[ipad+ 5]       = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im2
		a[ipad+ 6]       = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re3
		a[ipad+ 7]       = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im3
		a[ipad+ 8]       = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re4
		a[ipad+ 9]       = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im4
		a[ipad+10]       = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re5
		a[ipad+11]       = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im5
		a[ipad+12]       = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re6
		a[ipad+13]       = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im6
		a[ipad+14]       = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// re7
		a[ipad+15]       = DNINT( rng_isaac_rand_double_norm_pm1() * pow2_dmult );	// im7
	#endif
	}
#endif
/********************************************************/

	// Set function pointer to point to [mers|fermat]_mod_square based on modulus type:
	int	(*func_mod_square)(double [], int [], int, int, int, uint64, uint64, int, double *, int, double *)
						= ((MODULUS_TYPE == MODULUS_TYPE_MERSENNE) ? mers_mod_square : fermat_mod_square);
	int update_shift = (RES_SHIFT != 0ull);	// If shift = 0 at outset, don't update (only need for Fermat-mod, due to the random-bit aspect there)
	// ...in which case the Fermat-mod sign-flip flag is never updated either, so clear it here: it is a global and
	// convert_res_FP_bytewise() now acts on it also for RES_SHIFT = 0, so a stale 1 from a preceding shifted
	// assignment in the same multi-exponent run must not leak into this one.
	if(!update_shift) RES_SIGN = 0;

	if(TEST_TYPE == TEST_TYPE_PM1 && ilo >= maxiter) {
		// For a genuinely-completed Stage 1 we expect ilo == maxiter == PM1_S1_PROD_BITS. If instead
		// ilo *exceeds* the current-B1 product length, the savefile was produced with a larger B1 (e.g. a low-memory
		// run bumps B1 up ~25%, or a Stage 2 continuation assignment gives a smaller B1 than its .s1 file was run to) and
		// compute_pm1_s1_product() could not recover/adopt the original B1. Do NOT proceed to Stage 2 - a partial powering
		// to the larger B1 is not a completed Stage 1 at this B1, and treating it as such silently loses factors. Fail with
		// actionable guidance.
		if(ilo != maxiter || ilo != PM1_S1_PROD_BITS) {
			snprintf(cbuf,sizeof(cbuf), "ERROR: %s P-1 restart-file Stage 1 iteration count [%u] exceeds the Stage 1 prime-powers-product length [%u] for the current B1 = %u.\n"
				"The savefile was written with a larger B1, which could not be recovered automatically from its '.s1_prod' product-savefile.\n"
				"Re-run with the original (larger) '-b1 <N>', or delete this exponent's P-1 savefiles to start a fresh run.\n", PSTRING, ilo, PM1_S1_PROD_BITS, B1);
			mlucas_fprint(cbuf,1);	ASSERT(0, "P-1 Stage 1 restart B1-mismatch: see preceding message.");
		}
		snprintf(cbuf,sizeof(cbuf), "%s: P-1 Stage 1 to B1 = %u already done -- proceeding to Stage 2.\n",PSTRING,B1);
		fprintf(stderr,"%s",cbuf);
		ilo = ihi;		// Need this to differentiate between just-completed S1 and S1 residue read from restart file,
		goto PM1_STAGE2;// in terms of whether we need to do a GCD before proceeding to S2
	} else if(KNOWN_FACTORS[0] != 0ull) {	// PRP-CF - but if ilo < (p-1) it's in the PRP-phase, handle like regular PRP run until that completes
		ASSERT(TEST_TYPE == TEST_TYPE_PRP,"One or more known-factors in workfile entry requires a PRP= assignment type!");
		if( ((MODULUS_TYPE == MODULUS_TYPE_MERSENNE) && (ilo >= p))
		 || ((MODULUS_TYPE == MODULUS_TYPE_FERMAT) && (ilo >= p-1)) ) {
			// Suyama_CF_PRP() below the label takes its completed-squaring count from ihi, which the loop leaves
			// == maxiter. Skipping the loop leaves ihi at the next-checkpoint value set on savefile read instead, so
			// hand over the savefile's count: ilo = p-1 for the Pepin residue docs/Fermat-testing.md has the user
			// run first. (Mersenne is left alone: Mlucas never writes a PRP savefile at ilo = p, and ASSERT(ihi == p)
			// below keeps rejecting one, rather than reading the still-shifted arrtmp[] it would hold.)
			if(MODULUS_TYPE == MODULUS_TYPE_FERMAT)
				ihi = ilo;
			goto PM1_STAGE2;	// The CF-handling is a clause of the if/else beginning at this label
		}
	}

	/* v21: recent checkpoint residues, for the stalled-iteration check below. A short history rather
	than just the previous one, because a stalled iteration need not sit on a fixed point - it can cycle
	through a few values. LL has a genuine absorbing cycle of exactly that shape: s == 0 gives -2, then
	2, then 2 forever, and the degenerate "Res64 = ...0002" seen from defective carry paths is that
	fixed point. A ring of RESHIST_LEN catches any cycle up to that period. Reset here so the history is
	per-run; a restart from savefile legitimately re-enters with none. */
	#define RESHIST_LEN	32
	struct { uint64 r0, r1, r2; uint32 iter; } reshist[RESHIST_LEN];
	uint32 reshist_n = 0;	// Total checkpoints recorded; ring slot is (reshist_n % RESHIST_LEN)

	for(;;)
	{
		ASSERT(maxiter > 0,"Require (uint32)maxiter > 0");
		if(ihi > maxiter)
			ihi = maxiter;
		/* v21: The end-of-run G-check flag is set and consumed within a single iteration interval, so clear it here.
		This also keeps it from going stale across the various mid-interval error-recovery gotos (ROE FFT-length
		bump, ERR_CARRY savefile-rollback), any of which can restart an interval in which it had already been set: */
		gchk_final = FALSE;
		// If p-1: start of each iteration cycle, copy bits ilo:ihi-1 of PM1_S1_PRODUCT into low bits of BASE_MULTIPLIER_BITS vector:
		if(TEST_TYPE == TEST_TYPE_PM1) {
			k = (ihi+63)>>6;// #limbs of PM1_S1_PRODUCT needed, INCL. BITS 0:ILO-1 WHICH WILL BE GETTING OFF-SHIFTED - only extract ilo:ihi-1
			j = ITERS_BETWEEN_CHECKPOINTS;	// Need full iter-interval's worth of bits here because for interval ilo:ihi-1, cy-routines
			// read bits starting with bit (ilo % ITERS_BETWEEN_CHECKPOINTS). If user stops run, rebuilds with higher value of the latter
			// and restarts, cy-routine will read bits (ilo % ITERS_BETWEEN_CHECKPOINTS):(ihi % ITERS_BETWEEN_CHECKPOINTS - 1) of the
			// BASE_MULTIPLIER_BITS vector. That further means my original mi64_shrl(PM1_S1_PRODUCT,BASE_MULTIPLIER_BITS, ilo, k,i) call
			// below needs ilo to be replaced by ilo - (ilo % ITERS_BETWEEN_CHECKPOINTS), which simply == ilo in the absence of such
			// within-run ITERS_BETWEEN_CHECKPOINTS-fiddling. 1st-release of v20 had this bug, which hosed my 1st run of F33 s1.
			i = (j+63)>>6; j &= 63;			// i = #limbs needed to hold current bit ilo:ihi-1 window; j = #low bits set in high uint64 of same
			// Copy the needed limbs from arrtmp into BASE_MULTIPLIER_BITS...
			mi64_shrl(PM1_S1_PRODUCT,BASE_MULTIPLIER_BITS, ilo - (ilo % ITERS_BETWEEN_CHECKPOINTS), k,i);
			itmp64 = ~(-1ull << j); BASE_MULTIPLIER_BITS[i-1] &= itmp64;// ...and zero any excess bits at the high end.
			for(i = 0, itmp64 = 0ull; i < s1p_alloc; i++) { itmp64 += PM1_S1_PRODUCT[i]; }
			if(itmp64 != PM1_S1_PROD_RES64) {
				snprintf(cbuf,sizeof(cbuf),"PM1_S1_PRODUCT (mod 2^64_ checksum mismatch! (Current[%" PRIu64 "] != Reference[%" PRIu64 "]). Aborting due to suspected data corruption.\n",itmp64,PM1_S1_PROD_RES64);
				mlucas_fprint(cbuf,0); ASSERT(0,cbuf);
			}
		}
		/* Here's the big one - (ITERS_BETWEEN_CHECKPOINTS) squaring steps.
		XYZ_mod_square returns 0 if no errors detected during this iteration cycle.
		If fatal error was encountered, skip to next assignment in worktodo file
		but keep restart files for current assignment around (can finish using hiacc code.)
		*/
		AME = MME = 0.0;	/* Init Avg. & Max. RO Error */
		AME_ITER_START = 30;/* Start collecting AME after allowing residue to "fill up" in initial few tens of iters */
	#ifdef USE_FGT61
		ierr = func_mod_square  (a,c, (int*)arrtmp, n, ilo, ihi, 0ull, p, scrnFlag, &tdiff, update_shift);
	#else
	  // v19 Gerbicz-checkproduct updates: break iteration loop into subsegments of length ITERS_BETWEEN_GCHECK_UPDATES.
	  if(DO_GCHECK) {
		// Do the checkproduct updates whenever the interval crosses an update point, i.e. a multiple of
		// ITERS_BETWEEN_GCHECK_UPDATES. Testing the interval's length (ihi-ilo >= ITERS_BETWEEN_GCHECK_UPDATES) instead
		// missed one case: a resume from an interrupt savefile written within ITERS_BETWEEN_GCHECK_UPDATES iterations of
		// the next checkpoint leaves a short interval that still crosses an update point. It took the partial-interval
		// branch below, which does no update, yet the check gate further down (ilo/j < ihi/j) still ran the check on the
		// one-update-short checkproduct, and it failed - or, before the first .G file existed, dropped the assignment.
		// A short interval is just a single subinterval that is both first and last, which the loop handles (mode_flag 0):
		if(MLUCAS_KEEP_RUNNING && ilo/ITERS_BETWEEN_GCHECK_UPDATES < ihi/ITERS_BETWEEN_GCHECK_UPDATES) {
			i = ilo;	tdiff = 0.0;	// Need 2 timers here - tdif2 for the individual func_mod_square calls, accumulate in tdiff
			while(!ierr && MLUCAS_KEEP_RUNNING && i < ihi) {
				/* If restart-after-interrupt and thus ilo neither a non-multiple of ITERS_BETWEEN_CHECKPOINTS nor of
				ITERS_BETWEEN_GCHECK_UPDATES, round first i-update > ilo to nearest multiple of ITERS_BETWEEN_GCHECK_UPDATES:
				*/
				uint32 itodo = ITERS_BETWEEN_GCHECK_UPDATES - i%ITERS_BETWEEN_GCHECK_UPDATES;
				// And this handles case of final odd-length iteration interval:
				if(i+itodo > maxiter)
					itodo = maxiter-i;
				/* iteration 0: Both [a],[b] in pure-integer form; do fwt-weight and initial-fwd-FFT-pass of [a], followed by
				ITERS_BETWEEN_GCHECK_UPDATES FFT mod-squarings.
				mode_flag = 0 for all this since we are FFT-auto-squaring, not FFT-based 2-input modmul, thus fwd_fft_only = 0:
				*/
				first_sub = (i == ilo); last_sub = (i+itodo == ihi);
			// First subinterval: [a] needs fwd-weighting and initial-fwd-FFT-pass done on entry, !undone on exit: mode_flag = 10_2
			// Last  subinterval: [a] !need fwd-weighting and initial-fwd-FFT-pass done on entry but done on exit: mode_flag = 01_2
			// Intermediate subs: [a] !need fwd-weighting and initial-fwd-FFT-pass done on entry, !undone on exit: mode_flag = 11_2
				mode_flag = 3 - first_sub - (last_sub<<1);
				ierr = func_mod_square  (a, (int*)arrtmp, n, i,i+itodo, (uint64)mode_flag, p, scrnFlag, &tdif2, update_shift, 0x0);	tdiff += tdif2;
				if(ierr) {
					fprintf(stderr,"At iteration %d: mod_square returned with error code[%u] = %s\n",ROE_ITER,ierr,returnMlucasErrCode(ierr));
					/* If interrupt *and* we're past the first subinterval, need to undo initial-fwd-FFT-pass and DWT-weighting on b[],
					whose value will reflect the last multiple-of-ITERS_BETWEEN_GCHECK_UPDATES iteration - prior to writing it,
					along with the current PRP residue, to savefile: */
					// This b[]-undo is only to make b[] savefile-consistent for the ensuing interrupt
					// checkpoint-write. Its return must NOT land in ierr, which has to stay ERR_INTERRUPT so
					// the downstream savefile-write-and-exit handling fires (else the interrupt is lost and
					// the PRP test spins to maxiter and aborts in the post-test residue step) - but it is
					// still worth reporting, since a failure here means the Gerbicz checkproduct written to
					// the savefile is not the one the residue expects, and the mismatch would only surface
					// as a spurious G-check failure after the next resume:
					if(ierr == ERR_INTERRUPT && !first_sub) {
						int ierr_undo = func_mod_square(b, (int*)arrtmp, n, i,i+1, 8ull, p, scrnFlag, &tdif2, FALSE, 0x0);
						if(ierr_undo) {
							snprintf(cbuf,sizeof(cbuf),"WARNING: b[]-undo prior to the interrupt checkpoint returned error code[%u] = %s. The Gerbicz checkproduct in the savefile may be inconsistent with the residue; if the next resume reports a Gerbicz-check failure, restart from an earlier savefile.\n",ierr_undo,returnMlucasErrCode(ierr_undo));
							mlucas_fprint(cbuf,1);
						}
					}
					break;
				}
				/* At end of each subinterval, do a single modmul of current residue a[] with Gerbicz-checkproduct to update the latter:
				Make a copy of a[], e.g. c[] = a[], undo the fwd-FFT-radix pass via a call to radix*_dit_pass1(), then fwd-transform that, then
				compute b *= c (mod n). But again wasteful, would rather just complete the fwd-FFT of c[] instead of undoing and then immediately
				redoing the initial fwd-FFT-radix pass of it. But, we do this infrequently enough that we don't care!
				[EWM: Update: Added the FFT mode_flag control mechanism to eliminate this redundant work] */
				i += itodo;
				/* v21: Only iteration counts which are multiples of L = ITERS_BETWEEN_GCHECK_UPDATES may be folded
				into the checkproduct: the Gerbicz identity [b == u0.d^(2^L)] holds only if the update points are
				equally spaced L apart. The sole non-multiple-of-L endpoint is that of the final partial subinterval
				(itodo clipped to maxiter-i above), so skip the b[]-update for it. Instead the run's final G-check is
				done at the last L-aligned update point, i.e. at iteration L*(maxiter/L) - see the G-check block below.
				(Self-tests never reach that check, so leave their b[]-handling exactly as it was.)
				*/
				if(!INTERACT && (i % ITERS_BETWEEN_GCHECK_UPDATES)) continue;
				if(TEST_TYPE == TEST_TYPE_PM1 && PM1_GCHECK_EPOCH_START == PM1_GCHECK_EPOCH_PENDING) continue;	// v21: no epoch yet, nothing to update
				/* Is this the last checkproduct update of the run, i.e. the one our end-of-run G-check must use?
				(No further update can occur, since the next L-aligned iteration count exceeds maxiter.) Snapshot the
				iteration count and first_sub, since the check itself may not run until a later iteration interval: */
				gchk_final = !INTERACT && (i + ITERS_BETWEEN_GCHECK_UPDATES > maxiter);
				if(gchk_final) {
					gchk_iter = i; gchk_first_sub = first_sub;
				}
				memcpy(c, a, nbytes);	// Copy a into c and do fwd-FFT-only of c:
				// If going to proceed to actual Gerbicz-check, need to save an un-updated copy of the checkproduct:
			//	fprintf(stderr,"At Iter %u: copy a[] -> c[]\n",i);
				if(i % ITERS_BETWEEN_GCHECKS == 0 || gchk_final) {
					memcpy(d, b, nbytes);
				}
			// All-but-Last  sub: [c] !need fwd-weighting and initial-fwd-FFT-pass done on entry, exit moot since fwd-FFT-only: mode_flag = 01_2:
			// Last  subinterval: [c] needs fwd-weighting and initial-fwd-FFT-pass done on entry, exit moot since fwd-FFT-only: mode_flag = 00_2:
			/* Note: Interrupt during this step should not be a problem, except in the sense that the resulting MLUCAS_KEEP_RUNNING = False
			would prevent the ensuing func_mod_square call to compute FFT(b)*FFT(c) from doing so ... so instead break out of loop: */
				mode_flag = 1 - last_sub;
				ierr = func_mod_square  (c, (int*)arrtmp, n, i,i+1,      4ull + (uint64)mode_flag, p, scrnFlag, &tdif2, FALSE, 0x0);
				if(ierr) {
					if(ierr == ERR_INTERRUPT) {
						/* v21: Breaking out here left a[] unconvertible for the interrupt savefile, which then asserted on non-integer
						data ("Input float-residue elements must have 0 fractional part!") in every subinterval, the last included.
						Exit without a savefile instead, as for an interrupt in the check itself: the relaunch resumes from the last
						checkpoint, which is what the assertion left behind as well. */
						snprintf(cbuf,sizeof(cbuf),"Received signal %d during a Gerbicz-checkproduct update at iteration %u: exiting without a savefile; the relaunch resumes from iteration %u.\n",(int)MLUCAS_INTERRUPT_SIGNO,i,ilo);
						mlucas_fprint(cbuf,1);
						exit(0);
					} else {
						snprintf(cbuf,sizeof(cbuf),"Unhandled Error of type[%u] = %s in fFFT(c) step - please send e-mail to ewmayer@aol.com with copy of the p*.stat file attached. Proceeding to next assignment...\n",ierr,returnMlucasErrCode(ierr));
						mlucas_fprint(cbuf,0); ASSERT(0,cbuf);
					//	goto GET_NEXT_ASSIGNMENT;
					}
				}
			//	fprintf(stderr,"fFFT(c), mode = %u\n",mode_flag);

				// prior to each b[]-update, check integrity of array data:
				if(!mi64_cmp_eq(b_uint64_ptr,d_uint64_ptr,npad)) {	// Houston, we have a problem
					s1 = consensus_checksum(s1,s2,s3);
					if(s1 == sum64(b_uint64_ptr, npad)) {	/* b-data good; no-op */
					} else if(s1 == sum64(d_uint64_ptr, npad)) {	// d-data good, copy back into b
						memcpy(b, d, nbytes);
					} else	// Catastrophic data corruption
						ASSERT(0, "Catastrophic data corruption detected in G-checkproduct integrity validation ... rolling back to last good G-check. ");
				}

			// First subinterval: [b] needs fwd-weighting and initial-fwd-FFT-pass done on entry, !undone on exit: mode_flag = 10_2
			// Intermediate subs: [b] !need fwd-weighting and initial-fwd-FFT-pass done on entry, !undone on exit: mode_flag = 11_2
			// Last  subinterval: [b] !need fwd-weighting and initial-fwd-FFT-pass done on entry,  undone on exit: mode_flag = 01_2
			/* Note: Interrupt during this step should not be a problem, the handling code in func_mod_square will complete the FFT-mul
			step and force the undo-initial-FFT-pass-and-DWT-weighting step, leaving a pure-int G-check residue ready for savefile-writing: */
			// v21: If this is the run's last checkproduct update, b[] gets no further FFT ops, so it must be returned
			// to pure-int form here - the skipped final-partial-subinterval update would otherwise have done that:
				mode_flag = 3 - first_sub - ((last_sub || gchk_final)<<1);
			//	printf("Iter %u: FFT(b)*FFT(c) step.\n",i);
				/* v21: p-1: this modmul's carry step would read the live stage 1 exponent bit for iteration i and multiply the
				check-product by 3 wherever it is set - the product must be the plain product of the block-boundary residues,
				so run it against the zeroed private bit array (found by the oracle test, which compares b[] against a Python
				product of the same residues): */
				if(TEST_TYPE == TEST_TYPE_PM1) { bmb_save = BASE_MULTIPLIER_BITS; mi64_clear(gchk_bits, gchk_bits_len); BASE_MULTIPLIER_BITS = gchk_bits; }
				ierr = func_mod_square  (b, (int*)arrtmp, n, i,i+1, (uint64)(uintptr_t)c + (uint64)mode_flag, p, scrnFlag, &tdif2, FALSE, 0x0);
				if(TEST_TYPE == TEST_TYPE_PM1) { BASE_MULTIPLIER_BITS = bmb_save; }
				if(ierr) {
					if(ierr == ERR_INTERRUPT) {
						fprintf(stderr,"Caught interrupt in FFT(b)*FFT(c) step.\n");
						// v21: In the interval's last subinterval func_mod_square has completed the multiply and left a[] and b[] in
						// integer form, so the interrupt savefile is good. In any earlier one a[] is still in partial-FFT form, as
						// in the fFFT(c) step above, so exit without a savefile as that step does:
						if(last_sub) break;
						snprintf(cbuf,sizeof(cbuf),"Received signal %d during a Gerbicz-checkproduct update at iteration %u: exiting without a savefile; the relaunch resumes from iteration %u.\n",(int)MLUCAS_INTERRUPT_SIGNO,i,ilo);
						mlucas_fprint(cbuf,1);
						exit(0);
					} else {
						snprintf(cbuf,sizeof(cbuf),"Unhandled Error of type[%u] = %s in FFT(b)*FFT(c) step - please send e-mail to ewmayer@aol.com with copy of the p*.stat file attached. Proceeding to next assignment...\n",ierr,returnMlucasErrCode(ierr));
						mlucas_fprint(cbuf,0); ASSERT(0,cbuf);
					//	goto GET_NEXT_ASSIGNMENT;
					}
				}
			//	fprintf(stderr,"FFT(b)*FFT(c), mode = %u\n",mode_flag);
				/* v21: Fermat-mod accumulation of the Gerbicz-check power-of-2 correction. With x_i the shifted
				residue after i squarings, u_i = 3^(2^i) (mod Fm) the true one and s_i = RES_SHIFT, we have
					x_i = (-1)^q_[i-1] . u_i . 2^s_i (mod Fm),  q_[i-1] = [s_[i-1] >= p/2] = RES_SIGN,
				and the check-product b, which starts at the *unshifted* seed 3 and is multiplied by x_[kL] at
				each of the check-product updates k = 1,2,3,..., therefore satisfies
					b = 3 . [prod_k u_[kL]] . (-1)^[sum_k q_[kL-1]] . 2^[sum_k s_[kL]] .
				The check squares an L-iterations-older copy of b L times, which - since 2^(2^L) == 1 (mod Fm)
				for L >= m+1, i.e. with vast margin at the L = 1000 default - kills every one of those powers of
				2 and leaves exactly [prod_k u_[kL]]. So the correction needed to bring the two sides back
				together is 2^GCHECK_SHIFT with GCHECK_SHIFT the running sum below, taken (mod 2p) since
				2^(2p) == 1 (mod Fm), and with the sign flips folded in via -1 == 2^p (mod Fm).
				Contrast the Mersenne-mod case, where all q = 0 and s_[kL] = 2^L.s_[(k-1)L] (mod p) makes the sum
				telescope down to the single term s_L - which is what the ihi == ITERS_BETWEEN_GCHECKS branch of
				the check code below recovers, and which is *not* correct for Fermat-mod, because there the
				shift update is 'mod-double *and add a random bit*' and thus does not telescope: */
				if(MODULUS_TYPE == MODULUS_TYPE_FERMAT) {
					// RES_SIGN is only maintained while the shift is being updated; with shift 0 there are no sign
					// flips at all, and gating on update_shift also stops a stale 1 left over by a preceding shifted
					// assignment of a multi-exponent run from perturbing an unshifted one:
					GCHECK_SHIFT += RES_SHIFT + ((update_shift && RES_SIGN) ? p : 0ull);
					GCHECK_SHIFT %= (p << 1);
				}
				// If not going to proceed to actual Gerbicz-check, save a post-updated copy of the checkproduct,
				// in order to guard against single-bit or other data corruption in b[] (h/t George Woltman):
				if(i % ITERS_BETWEEN_GCHECKS != 0 && !gchk_final) {
					memcpy(d, b, nbytes);
					s1 = sum64(b_uint64_ptr, npad); s2 = s3 = s1;	// Init triply-redundant checksum of G-checkproduct
				}
				/**************************************************************************************************************
				Here is some simple *nix bc code illustrating the G-check algorithm extended to circularly-shifted
				PRP initial seeds, in which the b-checkproduct is updated every 100 iters (ITERS_BETWEEN_GCHECK_UPDATES = 1000
				in Mlucas) and the d-product is checked every 1000 iters (10^6 iters in Mlucas). Note to run this code
				one needs to convert the C++ //-comments to C-style ones:

					define gerbicz(p,shift) {
						auto i,j, n,x,b,d,s;
						n = 2^p-1;
						i = 0; s = shift; x = 3*2^s % n; b = x;
						print "Initial residue u0 = 3 shifted s = ",s," places, u*2^s (mod n) = ",x,"\n";
						while(i < p) {
							i = i+1;
							s = 2*s % p;
							x = x^2 % n;
							if(i%100 == 0) {
								// Every so often, supplement Gerbicz checksum-update (*= current residue (mod n)) [2] with check [3]:
								if(i%1000 == 0) {
									d = b; j = 0;
									while(j < 100) {
										j = j+1;
										d = d^2 % n;
									}
									print "Iteration ",i,": Doing Gerbicz check, current shift count s = ",s,"\n";
									// d needs initial-shift applied prior to final scalar multiply:
									d = d*2^shift % n;
									d = 3*d % n;	// Update needed for Gerbicz check [3]
									b = b*x % n;	// Update Gerbicz checksum of form [2]
									if(b == d) {
										print "i = ",i,": Gerbicz checksums match.\n";
									} else {
										print "i = ",i,": Gerbicz checksums mismatch!\n";
										if(shift != 0) {
											j = 0;
											while(j < p) {
												j = j+1;
												if((d*2^j % n) == b) {
													print "Checksums match for b == d*2^",j," (mod n), i.e. d == b*2^",p-j," (mod n)\n";
												}
											}
										}
									}
								} else {	// Every L iters, do Gerbicz checksum-update of form [2]:
									b = b*x % n;
									print "Iteration ",i,": Updated Gerbicz checksum, current shift count s = ",s,"\n";
								}
							}
						}
						print "Final residue = ",x,"\n";
					}
				**************************************************************************************************************/
			}	// end while(!ierr && MLUCAS_KEEP_RUNNING && i < ihi)
		} else if(MLUCAS_KEEP_RUNNING) {	// Final partial-length interval skips G-check
			ierr = func_mod_square  (a, (int*)arrtmp, n, ilo,ihi, 0ull, p, scrnFlag, &tdiff, update_shift, 0x0);
		} else {
			/* v21: An interrupt that arrived *between* intervals - during the checkpoint write or the Gerbicz check - left
			MLUCAS_KEEP_RUNNING clear with no mod-square call in flight to report it. Formerly neither branch above ran,
			ierr stayed 0, and the loop went on "completing" interval after interval with an unchanged residue (MaxErr 0),
			writing it to every checkpoint and, since the G-check is also gated on MLUCAS_KEEP_RUNNING, reaching maxiter
			with a frozen, wrong residue and exit code 0. Treat it as the interrupt it is, at the last completed iteration: */
			ierr = ERR_INTERRUPT;	ROE_ITER = ilo;
		}
	  } else {
			// For straight LL-test there is (at least at this writing) no known analog of the Gerbicz check:
			ierr = func_mod_square  (a, (int*)arrtmp, n, ilo,ihi, 0ull, p, scrnFlag, &tdiff, update_shift, 0x0);
	  }	// endif(DO_GCHECK)
	#endif	// #ifdef USE_FGT61 [strictly experimental]

		// Roundoff-retry scheme is detailed in comments of the above func_mod_square() function:
		if(ierr) {
			// v19: For "nonzero exit carry" errors due to residue data corruption (not uncommon on e.g. cellphones)
			// added handling - if at least one previous savefile write, try restart from that:
			if((ierr == ERR_CARRY) && !INTERACT && ihi > ITERS_BETWEEN_CHECKPOINTS) {
				sprintf(cbuf,"Retrying from most-recent savefile, in case the issue was due to residue-data corruption.\n");
				mlucas_fprint(cbuf,1);
				goto READ_RESTART_FILE;
			}
			// v20: Simplify the logic here - skip previous interval-retry step:
			if((ierr == ERR_ROUNDOFF) && !INTERACT) {
				ASSERT(ROE_ITER > 0, "ERR_ROUNDOFF returned but ROE_ITER <= 0!");
				// get_nextlarger_fft_length() returns 0 at the top of the FFT-length table; carrying on with n = 0 only
				// ends in an unrelated-looking "FFT length 0 K not available" abort, so stop here and say why:
				i = get_nextlarger_fft_length(n);
				if(!i) {
					snprintf(cbuf,sizeof(cbuf),"ERROR: Roundoff error at FFT length %uK, the largest supported FFT length, so there is no larger length to switch to. Quitting.\n",kblocks);
					mlucas_fprint(cbuf,1);
					exit(EXIT_FAILURE);
				}
				n = i;	kblocks = (n >> 10);
				sprintf(cbuf," Switching to next-larger available FFT length %uK and restarting from last checkpoint file.\n",kblocks);
				mlucas_fprint(cbuf,1);
				NERR_ROE++;
				USE_SHORT_CY_CHAIN = 0;
				ROE_ITER = 0;
				ierr = 0;	// v19: Need to explicitly clear ierr flag here, otherwise get oo retry loop in PRP-test mode
				// Clear out current FFT-radix data, since get_preferred_fft_radix() expects that:
				for(i = 0; i < NRADICES; i++) { RADIX_VEC[i] = 0; }
				NRADICES = 0;
				goto SETUP_FFT;
			}
			else if(ierr == ERR_UNKNOWN_FATAL)
				return(EXIT_FAILURE);
			if(ierr != ERR_INTERRUPT)	// Unknown error ... try simply going to next assignment
				goto GET_NEXT_ASSIGNMENT;
		}

	/*...Every (ITERS_BETWEEN_CHECKPOINTS)th iteration, print timings to stdout or STATFILE.
	If it's a regular (i.e. non-timing) test, also write current residue to restart files.
	*/
		/* v18: Moved term-output below convert_res_FP_bytewise call since in the presence of cshifted residues
		need convert_res_FP_bytewise call to remove cshift and compute SH residues: */
		// Zero high uint64s of target arrays, since double-to-int residue conversion is bytewise & may leave >=1 MSBs in high word untouched:
		// Fermat-mod residue formally needs an extra bit, though said bit should == 1
		// only in the highly unlikely case of a prime-Fermat Pepin-test result:
	#ifdef MLUCAS_FAULT_INJECT
		/* Test-only fault injector - build with -DMLUCAS_FAULT_INJECT, never in a release build. At the checkpoint whose
		iteration count equals $MLUCAS_FAULT_ITER, add 1.0 to balanced digit $MLUCAS_FAULT_WORD (default 0) of the residue,
		i.e. perturb the residue by 2^(bit offset of that digit). The perturbed value is what gets checked, saved and iterated
		on from here, exactly as a memory fault in the residue array would be - which makes the ensuing check/rollback path
		testable deterministically (a given (iteration, digit) always yields the same verdict). Fires once per process, so
		the retry after a rollback runs clean. Iterations below 64 are refused: the residue is not full-size before
		~log2(p) iterations, so an early injection tests nothing about the real arithmetic path: */
		{
			static int fi_parsed = 0, fi_done = 0; static uint32 fi_iter = 0, fi_word = 0;
			if(!fi_parsed) {
				const char *fi_e = getenv("MLUCAS_FAULT_ITER"), *fi_w = getenv("MLUCAS_FAULT_WORD");
				fi_parsed = 1;
				if(fi_e) {
					fi_iter = (uint32)strtoul(fi_e,0x0,10);	if(fi_w) fi_word = (uint32)strtoul(fi_w,0x0,10);
					ASSERT(fi_iter >= 64, "MLUCAS_FAULT_ITER must be >= 64: the residue is not full-size before ~log2(p) iterations.");
					ASSERT(fi_word < (uint32)n, "MLUCAS_FAULT_WORD must be less than the FFT length.");
				}
			}
			if(fi_iter && !fi_done && ihi == fi_iter && ierr == 0 && !INTERACT) {
				uint32 fi_j1 = fi_word + ((fi_word >> DAT_BITS) << PAD_BITS);	// padded-array index of digit fi_word
				a[fi_j1] += 1.0;	fi_done = (getenv("MLUCAS_FAULT_REPEAT") == 0x0);	// MLUCAS_FAULT_REPEAT: re-fire on every visit, i.e. a reproducible fault
				snprintf(cbuf,sizeof(cbuf), "FAULT INJECTION: added 1.0 to residue digit %u at iteration %u.\n",fi_word,ihi);
				mlucas_fprint(cbuf,1);
			}
		}
	#endif
		j = (p+63+(MODULUS_TYPE == MODULUS_TYPE_FERMAT))>>6;	arrtmp[j-1] = 0ull;
		convert_res_FP_bytewise(	a, (uint8 *)      arrtmp, n, p, &Res64, &Res35m1, &Res36m1);	// LL/PRP-test/[p-1 stage 1] residue
		// G-check residue...must not touch i1,i2,i3 again until ensuing write_ppm1_savefiles call!
		if(DO_GCHECK) {
			e_uint64_ptr[j-1] = 0ull;
			/* The G-check product is *not* a shifted residue - it is a plain product (mod N) - so it must
			round-trip through the savefile unchanged. convert_res_[FP_bytewise|bytewise_FP] read the shift
			from the RES_SHIFT global, and in the Fermat-mod case they are not mutually inverse when it is
			nonzero: the write does an lcshift by (p - RES_SHIFT) and a RES_SIGN-conditioned negation, the read
			an lcshift by RES_SHIFT, composing to a full p-bit negacyclic rotation, i.e. multiplication by
			2^p == -1 (mod Fm). For the main residue a[] that sign error is harmless (the next mod-squaring
			wipes it), but b[] is compared, not squared, so it would corrupt the check on every resume.
			Mersenne-mod is left alone: there 2^p == +1, the round-trip is exact as-is, and changing what goes
			in the file would break every in-progress PRP savefile with a nonzero shift. */
			uint64 sv_shift = RES_SHIFT; uint32 sv_sign = RES_SIGN;
			if(MODULUS_TYPE == MODULUS_TYPE_FERMAT) { RES_SHIFT = 0ull; RES_SIGN = 0; }
			convert_res_FP_bytewise(b, (uint8 *)e_uint64_ptr, n, p, &i1,&i2,&i3);
			RES_SHIFT = sv_shift; RES_SIGN = sv_sign;
		}

		// In interactive-timing-test (e.g. self-tests) mode, do immediate-exit-sans-savefile-write on signal:
		if(INTERACT && (ierr == ERR_INTERRUPT))
			exit(0);

		// In non-interactive (production-run) mode, write a consistent savefile and exit gracefully on signal.
		// This block runs on the main thread at a safe point: the inner mod-squaring loop exited cleanly
		// *between* squarings (it polls MLUCAS_KEEP_RUNNING every iteration), so the residue just converted
		// into arrtmp[] above is the exact last-completed-iteration residue - nothing is torn or in-flight.
		// We do NOT exit here: we fall through to the normal checkpoint-write code below (which then does
		// 'if(ierr == ERR_INTERRUPT) exit(0);' after the savefile has been safely written and fclosed).
		if(ierr == ERR_INTERRUPT) {
			/* v21: No interrupt checkpoint in the final interval of a Gerbicz-checked run. Its savefile cannot support the
			end-of-run check: if written after the last checkproduct update, the relaunch resumes past that update with no
			copy of the checkproduct from before it, never sets gchk_final, and reports the result with the last update
			unchecked; and the b[]-undo above is wrong for an update that already returned b[] to integer form. Exit
			without writing one instead - the savefiles from the last regular checkpoint stay, and the relaunch redoes
			this interval (at most ITERS_BETWEEN_CHECKPOINTS iterations), final update and check included: */
			if(DO_GCHECK && ihi == maxiter) {
				snprintf(cbuf,sizeof(cbuf),"Received signal %d in the final iteration interval: exiting without an interrupt savefile; the relaunch resumes from iteration %u and redoes the end-of-run Gerbicz check.\n",(int)MLUCAS_INTERRUPT_SIGNO,ilo);
				mlucas_fprint(cbuf,1);
				exit(0);
			}
			ihi = ROE_ITER;	// Last-iteration-completed-before-interrupt saved here; savefile is written for this iter
			// The handlers are installed once per process, so a signal can arrive before the first iteration of a later
			// assignment (or of a restart from scratch) completes. There is nothing to save then; a savefile at iteration 0
			// would only make the relaunch start over, so leave any existing one alone and exit:
			if(ihi == 0) {
				snprintf(cbuf,sizeof(cbuf),"Received signal %d before the first iteration completed: no savefile to write, exiting.\n",(int)MLUCAS_INTERRUPT_SIGNO);
				mlucas_fprint(cbuf,1);
				exit(0);
			}
			// Report the signal safely here on the main thread (the async handler only recorded the number):
			const char *signame;
			switch(MLUCAS_INTERRUPT_SIGNO) {
				case SIGINT:  signame = "SIGINT";  break;
				case SIGTERM: signame = "SIGTERM"; break;
			#ifndef __MINGW32__
				case SIGHUP:  signame = "SIGHUP";  break;
				case SIGALRM: signame = "SIGALRM"; break;
				case SIGUSR1: signame = "SIGUSR1"; break;
				case SIGUSR2: signame = "SIGUSR2"; break;
			#endif
				default:      signame = "unknown"; break;
			}
			snprintf(cbuf,sizeof(cbuf),"Received %s signal: writing savefile at Iter = %u and exiting.\n",signame,ihi);
			mlucas_fprint(cbuf,1);
			// Fall through to the checkpoint-write path below.
		}

		/*...Done?	*/
		if(!INTERACT && ihi > ilo) {	// ihi == ilo only for an interrupt caught between intervals: nothing to report for a zero-length interval
			AME /= (ihi - ilo);	// Don't /= ITERS_BETWEEN_CHECKPOINTS here since final interval is a partial one
			/*...get a quick timestamp...	*/
			calendar_time = time(NULL); local_time = localtime(&calendar_time);
			strftime(timebuffer,SIZE,"%Y-%m-%d %H:%M:%S",local_time);
			const char *iter_or_stage[] = {"Iter#","S1 bit"};	// Tag indicates Primality/PRP-test or p-1 S1 iteration
			/*...print [date in hh:mm:ss | p | iter-count-or-stage progress | %-complete | time | per-iter time | Res64 | max ROE | residue-shift] */
			snprintf(cbuf,sizeof(cbuf), "[%s] %s %s = %u [%5.2f%% complete] clocks =%s [%8.4f msec/iter] Res64: %016" PRIX64 ". AvgMaxErr = %10.9f. MaxErr = %10.9f. Residue shift count = %" PRIu64 ".\n"
				, timebuffer, PSTRING, iter_or_stage[TEST_TYPE == TEST_TYPE_PM1], ihi, (float)ihi / (float)maxiter * 100,get_time_str(tdiff)
				, 1000*get_time(tdiff)/(ihi - ilo), Res64, AME, MME, RES_SHIFT);
			mlucas_fprint(cbuf,scrnFlag);
		}

		/* v21: Identically-zero-residue sanity guard, production runs only.
		Rationale: the roundoff-error check is structurally blind to a zeroed residue. fracmax measures the
		distance of the inverse-weighted data from the nearest integer, and zero *is* an integer, so a run
		whose residue vector has been zeroed - by a miscompiled or defective FFT/carry routine, by failing
		hardware, or by memory corruption - reports MaxErr/AvgMaxErr = 0, i.e. the health signal users rely
		on reads maximally *good* precisely when the answer is entirely wrong. Absent this check nothing in
		the program notices, and the wrong result is written to the savefile and eventually reported.

		Why this state cannot occur in a healthy run of any test type which uses this loop:

		o Pepin (Fermat primality), PRP (both moduli) and p-1 stage 1 all compute s^e (mod N) for a fixed
		  seed s - 3 for Pepin, PRP_BASE (3 by default) for PRP and p-1 - and some exponent e. The seed is a
		  unit for every N these paths can be handed: N = 2^p-1 is odd and == 1 (mod 3) for odd p, and
		  N = F_m = 2^2^m+1 is odd and == 2 (mod 3) for m >= 1, so gcd(s,N) = 1 in both cases. A power of a
		  unit is a unit, hence nonzero. Zero is *impossible*, at every iteration, not merely unlikely.

		o LL is the one exception, and its zero residue is a *result*, not an error: M(p) is prime iff the
		  residue after the final (p-2)nd squaring is identically zero. That is literally the isprime test a
		  few hundred lines below, so ihi == maxiter is exempted. Before the last iteration a zero cannot
		  occur when M(p) is prime: s_i == 0 forces s_(i+1) == -2, s_(i+2) == 2 and s_j == 2 thereafter, so
		  s_(p-2) == 2 != 0, contradicting primality. When M(p) is composite an intermediate zero is not
		  formally impossible, but it has heuristic probability 2^-p per checkpoint (~1e-4515000 at p = 15M),
		  and such a run would have gone on to report the same "composite" verdict a rerun will reproduce.
		  So the cost of that outcome is one restarted assignment, against catching a whole class of silent
		  wrong answers.

		No other test type has a distinguished zero: Pepin signals primality with residue N-1, PRP with
		residue 1 (or PRP_BASE^2 for the Gerbicz-modified Mersenne form), and p-1 stage 1 has no
		distinguished residue value at all.

		Deliberately *not* part of the condition: MaxErr. Requiring MME == 0.0 as well would narrow the guard
		for no safety gain - a zero residue is already impossible on its own - while letting through the cases
		where the data are zeroed only part-way through the interval, or where a nonzero MME from earlier in
		the interval survives. (MaxErr == 0.0 is in any case a legitimate value in its own right: it is what
		the first few iterations of a healthy run report, while the residue is still a small integer.)

		Deliberately not extended to a "residue looks too sparse" test, which would additionally catch the
		failure mode where the residue collapses to a single power of two rather than to zero: that test is
		probabilistic rather than impossible-by-construction, and it would need a final-iteration exemption
		for *every* test type, because at ihi == maxiter the correct answer is exactly what it looks for -
		0 for an LL prime, N-1 = 2^2^m for a Pepin prime, 1 or PRP_BASE^2 for a PRP. Three chances to abort a
		multi-week run on its single most important iteration is not a trade worth making here.

		Scope: !INTERACT only. In timing-test/self-test mode (-iters, -s) the residue is checked against the
		built-in reference tables by the caller and a bad radix set must not abort the sweep; strengthening
		that pass criterion is a separate matter. We fire before the savefile is written, so the last good
		checkpoint survives and a restart resumes from known-good data.
		*/
		if(!INTERACT && mi64_iszero(arrtmp, j)
			&& !(TEST_TYPE == TEST_TYPE_PRIMALITY && MODULUS_TYPE == MODULUS_TYPE_MERSENNE && ihi == maxiter))
		{
			snprintf(cbuf,sizeof(cbuf), "ERROR: %s at iteration %u: the residue is identically zero (Res64 = %016" PRIX64 ", MaxErr = %10.9f).\n"
				"This is not a possible result. For a PRP, Pepin or p-1 stage-1 run every iterate is a power of\n"
				"a unit (mod N) and so can never be 0; for an LL run a zero residue is the \"M(p) is prime\"\n"
				"verdict, which can only arise at the final iteration %u, not here. It therefore indicates a\n"
				"broken build (e.g. a miscompiled or defective FFT/carry routine), failing hardware, or memory\n"
				"corruption.\n"
				"Note that the roundoff-error check cannot detect this by construction: it measures distance from\n"
				"the nearest integer, and zero is exactly an integer, so MaxErr/AvgMaxErr read healthy no matter\n"
				"how wrong the residue is. That is why this is checked separately.\n"
				"Aborting *before* the savefile update, so the last good checkpoint is preserved. Please report\n"
				"this, quoting the above line and attaching the %s file.\n"
				,PSTRING,ihi,Res64,MME,maxiter,STATFILE);
			mlucas_fprint(cbuf,1);
			ASSERT(0,"Residue is identically zero - see preceding message.");
		}

		/* v21: LL Jacobi residue check on the shift-removed residue just converted into arrtmp[] (cf. jacobi_check()).
		Runs on the final residue - the value about to be reported - and otherwise once JACOBI_CHECK_HOURS have elapsed
		since the previous check (at every checkpoint if that is 0), but never on an interrupt-driven checkpoint (a
		shutdown must not stall for the ~30 sec a 100M-bit check takes; the residue is checked on the ensuing restart
		instead), and never sooner than 100x the previous check's duration, which caps the overhead near 1% however
		slow the host. Must precede the loop_exit break below, since LL writes no final savefile: */
		jchk_passed = FALSE;
		if(do_jcheck && ierr == 0) {
			double tnow = getRealTime(), twait = MAX(JACOBI_CHECK_HOURS*3600.0, 100.0*jchk_tdur);
			if(ihi == maxiter || JACOBI_CHECK_HOURS == 0.0 || (tnow - jchk_tlast) >= twait) {
				jsym = jacobi_check(p, arrtmp, j, 2, &jchk_tsec);
				jchk_tlast = getRealTime(); jchk_tdur = jchk_tsec;
				if(jsym == -1) {
					snprintf(cbuf,sizeof(cbuf), "At iteration %u, shift = %" PRIu64 ": Jacobi check passed (%.1f sec).\n",ihi,RES_SHIFT,jchk_tsec);
					mlucas_fprint(cbuf,scrnFlag);
					/* Only a pass at or beyond the last failure point clears the failure count: after a rollback the earlier
					checkpoints pass again on the way back up, and letting them reset the count made a *reproducible* fault at
					one iteration walk the chain forever (scratch -> passes -> fail -> ... , observed) instead of aborting: */
					if(ihi >= jchk_fail_iter) jchk_nfail = 0;
					jchk_passed = TRUE;
				} else if(jsym == 0) {
					/* Symbol 0 means gcd(s - 2, M(p)) > 1. Exponents are checked prime when the worktodo entry is parsed (the
					composite case, where M(q) | M(p) for q | p and the LL sequence collapses mod M(q), never gets here), so for
					a genuine LL residue this has probability ~1/q per iteration over the factors q of M(p) - i.e. it does not
					happen. A residue that lands on it is corrupt in a way no rollback is likely to clear, so stop rather than
					retry, and say what was seen: */
					snprintf(cbuf,sizeof(cbuf), "Jacobi check at iteration %u failed with symbol 0: residue - 2 shares a factor with the modulus, which cannot happen for a correct LL residue of a prime exponent. Aborting rather than retrying; %s savefiles left in place - please check this machine for hardware errors.\n",ihi,PSTRING);
					mlucas_fprint(cbuf,1); ASSERT(0,cbuf);
				} else {
					NERR_JACOBI++; jchk_nfail++; jchk_fail_iter = ihi;
					if(jchk_nfail >= 5) {
						snprintf(cbuf,sizeof(cbuf), "Jacobi check at iteration %u failed %u times in a row, the last after restarting from scratch - the error is not being cleared by rolling back, so it is not transient. Aborting rather than retrying without bound; %s savefiles left in place. Please check this machine for hardware errors.\n",ihi,jchk_nfail,PSTRING);
						mlucas_fprint(cbuf,1); ASSERT(0,cbuf);
					}
					/* Rollback target from the failure count: the current savefiles first (the corruption may postdate them);
					then the two Jacobi-passed checkpoints; then scratch. Each candidate is itself Jacobi-checked on read: */
					jchk_file = (jchk_nfail == 1) ? 0 : (jchk_nfail == 2) ? 2 : (jchk_nfail == 3) ? 3 : 4;
					snprintf(cbuf,sizeof(cbuf), "Jacobi check at iteration %u FAILED (symbol = %+d, %.1f sec)! Restarting from %s.\n",ihi,jsym,jchk_tsec,
						(jchk_file == 0) ? "the current savefile" : (jchk_file == 2) ? "the last Jacobi-passed savefile" : (jchk_file == 3) ? "the previous Jacobi-passed savefile" : "scratch");
					mlucas_fprint(cbuf,1);
					ierr = ERR_JACOBI_CHECK;
					goto READ_RESTART_FILE;
				}
			}
		}

		/* v21: A checkpoint residue identical to the previous checkpoint's means the iteration is not
		advancing - the squaring chain has stalled or reached a fixed point. Distinct intervals cannot
		produce the same (Res64, Res35m1, Res36m1) triple by chance: that is a 135-bit coincidence.
		Note this is a *production*-run check; a self-test case runs a single checkpoint and so has no
		earlier interval to compare against - the self-test analogue is the cross-case duplicate check
		in the selfTest driver in main(). */
		{
			uint32 ih, nh = (reshist_n < RESHIST_LEN) ? reshist_n : RESHIST_LEN;
			for(ih = 0; ih < nh; ih++) {
				/* Only *distinct* intervals are evidence, which is what the check rests on. The same
				interval can reach here twice: an interrupt arriving between intervals - a signal during
				the checkpoint write, or MLUCAS_KEEP_RUNNING cleared - sends the loop back through this
				block to write the savefile at the iteration just completed. Comparing that residue with
				its own history entry is a tautology, and reporting it told the user to go looking for
				hardware errors after an ordinary ^C. */
				if(reshist[ih].iter == ihi) continue;
				if(reshist[ih].r0 != Res64 || reshist[ih].r1 != Res35m1 || reshist[ih].r2 != Res36m1) continue;
				snprintf(cbuf,sizeof(cbuf)," ***   Stalled-iteration Error   ***\n Res64 %016" PRIX64 " at iteration %u is identical to that at iteration %u.\n Distinct intervals cannot repeat a residue by chance; the iteration is not advancing.\n", Res64, ihi, reshist[ih].iter);
				mlucas_fprint(cbuf,1);
				return ERR_DUPLICATE_RES64;
			}
			ih = reshist_n % RESHIST_LEN;
			reshist[ih].r0 = Res64; reshist[ih].r1 = Res35m1; reshist[ih].r2 = Res36m1; reshist[ih].iter = ihi;
			reshist_n++;
		}

		// Do not save a final residue unless p-1 (if not, still leave penultimate residue file intact).
		// We don't save "final residue" in cofactor-PRP mode, since in the (mod M(p)) case this is for p+1 squarings (G-check needs this),
		// i.e. needs a mod-div-by-base^2 postprocessing step to put in form of the p-1 squarings of the standard Fermat-PRP test:
		// Comment by Catherine Cowie, 2024: for Pepin tests we actually do need a final residue saved, as the worktodo format for a Pepin test does not include possibility of cofactor testing. See https://github.com/primesearch/Mlucas/pull/11 for more information.
		// v21: ...but if the run's final Gerbicz check is still pending, defer this exit until after the G-check
		// block below has done it. (Without this deferral no Mersenne-PRP run ever performs a final G-check.)
		loop_exit = (ihi == maxiter) && (INTERACT || (TEST_TYPE != TEST_TYPE_PM1 && !(TEST_TYPE == TEST_TYPE_PRIMALITY && MODULUS_TYPE == MODULUS_TYPE_FERMAT)));
		if(loop_exit && !gchk_final)
				break;
		/* v21: A signal that arrives after the final interval's last squaring has been polled leaves no ierr, but its
		cleared MLUCAS_KEEP_RUNNING skips the end-of-run check below, after which the deferred exit would report the
		result unchecked. Exit as for an interrupt anywhere else in the final interval, without a result or savefile: */
		if(loop_exit && gchk_final && !MLUCAS_KEEP_RUNNING) {
			snprintf(cbuf,sizeof(cbuf),"Received signal %d before the end-of-run Gerbicz check: exiting without a result; the relaunch resumes from iteration %u and redoes the check.\n",(int)MLUCAS_INTERRUPT_SIGNO,ilo);
			mlucas_fprint(cbuf,1);
			exit(0);
		}

		/* If Mersenne/PRP or Fermat test, do Gerbicz-check every million squarings. Make sure current run has done at least
		one intermediate G-checkproduct update. How do we know that current iter-interval (ilo,ihi] contains such an update?
		(That is, a multiple of ITERS_BETWEEN_GCHECK_UPDATES): Set j =  ITERS_BETWEEN_GCHECK_UPDATES, test if ihi/j > ilo/j.
		Examples, all using ITERS_BETWEEN_GCHECK_UPDATES = 1000:
		o ilo = 0, ihi = 1000: integer divide gives ilo/1000 = 0, ihi/1000 = 1 difference > 0, thus contains an update
		o ilo = 1000, ihi = 1507: ilo/1000 = 1, ihi/1000 = 1 difference = 0, thus !contains an update
		*/
		/* v21: gchk_final adds the run's last check, at iteration gchk_iter = L*(maxiter/L) <= ihi - the latest
		iteration count at which the Gerbicz identity is applicable, since it needs L-aligned update points. That
		update was made during the current iteration interval, so the (ilo/j < ihi/j) precondition is met by
		construction; and gchk_iter need not equal ihi, so use it in place of ihi throughout the block below.
		*/
		i = ITERS_BETWEEN_GCHECKS; j = ITERS_BETWEEN_GCHECK_UPDATES;
		if(!gchk_final) gchk_iter = ihi;
		if(MLUCAS_KEEP_RUNNING && DO_GCHECK && !(TEST_TYPE == TEST_TYPE_PM1 && PM1_GCHECK_EPOCH_START == PM1_GCHECK_EPOCH_PENDING)
			&& (gchk_final || ((ilo/j < ihi/j) && (ihi % i) == 0))) {
			// Un-updated copy of the checkproduct saved in [d]; square that ITERS_BETWEEN_GCHECK_UPDATES times...
			/*
			Mar 2022: User hit assertion-exit below ... had set CheckInterval = 1000 = ITERS_BETWEEN_GCHECK_UPDATES,
			smallest allowable value, in his mlucas.ini ... that means the iter-interval between 999-1000k, leading
			up to first G-check, had both first_sub - last_sub = 1.
			My original version of the mode_flag setting below implicitly assumed first_sub = 0, last_sub = 1.
			*/
			// Last subinterval always TRUE at this point, i.e. [d] needs fwd-weighting and initial-fwd-FFT-pass undone on exit: mode_flag = 0*_2
			// If First subinterval also TRUE, [d] needs fwd-weighting and initial-fwd-FFT-pass done on entry: mode_flag = 00_2.
			/* Note: Interrupt during this step should not be a problem, the handling code in func_mod_square will complete the FFT-mul
			step and force the undo-initial-FFT-pass-and-DWT-weighting step, leaving a pure-int G-check residue ready for savefile-writing: */
			// v21: for the end-of-run check, use the first_sub value in effect when [d] was snapshotted:
			mode_flag = 1 - (gchk_final ? gchk_first_sub : first_sub);
			/* v21: p-1: the squarings must not pick up the live stage 1 exponent bits. They run against the private bit
			array, which pm1_gcheck_prepare() fills with the low L bits of the correction exponent C (bit-reversed, at
			the index offset these iterations read from), so d^(2^L) * 3^(C mod 2^L) comes out of them for free; the
			high part of C is applied afterwards by pm1_gcheck_apply(): */
			if(TEST_TYPE == TEST_TYPE_PM1) { gchk_H = pm1_gcheck_prepare(gchk_iter, gchk_bits, gchk_bits_len); bmb_save = BASE_MULTIPLIER_BITS; BASE_MULTIPLIER_BITS = gchk_bits; }
			ierr = func_mod_square  (d,0x0, n, gchk_iter,gchk_iter+ITERS_BETWEEN_GCHECK_UPDATES, (uint64)mode_flag, p, scrnFlag, &tdiff, FALSE, 0x0);
			if(TEST_TYPE == TEST_TYPE_PM1) { BASE_MULTIPLIER_BITS = bmb_save; }
			if(ierr) {
				if(ierr == ERR_INTERRUPT) {
					fprintf(stderr,"Caught interrupt in Gerbicz-checkproduct mod-squaring update ... skipping G-check and savefile-update and performing immediate-exit.\n");
					exit(1);
				} else {
					snprintf(cbuf,sizeof(cbuf),"Unhandled Error of type[%u] = %s in Gerbicz-checkproduct mod-squaring update - please send e-mail to ewmayer@aol.com with copy of the p*.stat file attached. Proceeding to next assignment...\n",ierr,returnMlucasErrCode(ierr));
					mlucas_fprint(cbuf,0); ASSERT(0,cbuf);
				//	goto GET_NEXT_ASSIGNMENT;
				}
			}
			// ...then multiply squaring result by initial PRP seed and compare result to updated copy of the checkproduct saved in b[].
			// First zero the high uint64s of the target array, since the double-to-int residue conversion is bytewise, i.e. may leave
			// 1 or more MSBs in high word untouched:
			j = (p+63)>>6;	/*** Jun 2021: cf. convert_res_FP_bytewise() for why we don't include the extra Fermat-modulus bit here ***/
			c_uint64_ptr[j-1] = 0ull;
			/* v21: p-1 stage 1: apply the rest of the correction factor, u0 * 3^(H * 2^L) with H = C >> L, to d[] (see the
			DO_GCHECK comment above); the low L bits of C already went into the squarings. 3^(2^L) is computed once per
			assignment (L squarings) and kept in g3[]; g2 = g3^H is ~2*log2(H) modmuls. Every modmul runs against the private
			bit array so the live exponent bits stay out of it. On exit d[] is pure-int as the PRP path expects: */
			if(TEST_TYPE == TEST_TYPE_PM1) {
				if(g3_L != (uint32)ITERS_BETWEEN_GCHECK_UPDATES) {
					ierr = pm1_gcheck_g3(g3, gchk_bits, gchk_bits_len, n, npad, p, func_mod_square, scrnFlag, &tdif2);
					if(ierr) { snprintf(cbuf,sizeof(cbuf),"Unhandled Error of type[%u] = %s computing 3^(2^L) for the p-1 Gerbicz check.\n",ierr,returnMlucasErrCode(ierr)); mlucas_fprint(cbuf,0); ASSERT(0,cbuf); }
					g3_L = (uint32)ITERS_BETWEEN_GCHECK_UPDATES;
				}
				ierr = pm1_gcheck_apply(d, c, g2, u0, g3, gchk_H, gchk_bits, gchk_bits_len, n, npad, p, func_mod_square, scrnFlag, &tdif2);
				if(ierr) {
					snprintf(cbuf,sizeof(cbuf),"Unhandled Error of type[%u] = %s in p-1 Gerbicz-check correction step - please report this with the p*.stat file attached.\n",ierr,returnMlucasErrCode(ierr));
					mlucas_fprint(cbuf,0); ASSERT(0,cbuf);
				}
				c_uint64_ptr[j-1] = 0ull;	// c[] was scratch above; re-zero the top limb the bytewise conversion below leaves untouched
			}
			// [1] Convert b[],d[] to bytewise form, former assumed already in e[] doubles-array, latter into currently-unused c[] doubles-array:
			// d[] holds the L-times-squared G-check product, which carries no residue shift - so, exactly as for the
			// b[] savefile round-trip above, keep convert_res_FP_bytewise() from applying the main chain's shift and
			// sign to it. (Mersenne-mod is deliberately left alone: there the shift removal is a plain cyclic
			// rotation applied to b[] and d[] alike, so it cancels between the two sides of the comparison below,
			// and suppressing it would change what goes into every in-progress PRP savefile.)
			{
				uint64 sv_shift = RES_SHIFT; uint32 sv_sign = RES_SIGN;
				if(MODULUS_TYPE == MODULUS_TYPE_FERMAT) { RES_SHIFT = 0ull; RES_SIGN = 0; }
				convert_res_FP_bytewise(d, (uint8 *)c_uint64_ptr, n, p, 0x0,0x0,0x0);
				RES_SHIFT = sv_shift; RES_SIGN = sv_sign;
			}
		  if(TEST_TYPE != TEST_TYPE_PM1) {	// v21: p-1 applied its seed and correction factor in FP form above; no shift, no scalar multiply
			// Only need to compute this for initial interval - after that the needed adjustment-shift remains constant.
			// v21: '<=' rather than '==' so that a run too short to ever hit iteration ITERS_BETWEEN_GCHECKS - for which
			// the end-of-run check below is the *only* check, hence the first - also gets GCHECK_SHIFT computed:
			if(gchk_iter <= (uint32)ITERS_BETWEEN_GCHECKS && RES_SHIFT) {
				if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE) {
					/* d[] needs initial-shift applied prior to final scalar multiply, but don't explicitly,
					store the initial shift, so need to recompute it from a current value s at iteration i:
						s = s0.2^i (mod p)
					Repeatedly div-by-2 (mod p) of y = 2.x (mod p):
						y even: y = y>>1
						y odd : y = (y+p)>>1
					*/
					itmp64 = RES_SHIFT;
					// v21: halve down from iteration ihi, at which RES_SHIFT currently stands (== ITERS_BETWEEN_GCHECKS
					// for the regular first-interval check, but > gchk_iter for an end-of-run one):
					for(i = ITERS_BETWEEN_GCHECK_UPDATES; i < ihi; i++) {	// Recover shift at initial ITERS_BETWEEN_GCHECK_UPDATES-iteration subinterval from that at initial savefile-checkpoint
						if(itmp64 & 1)	// y odd
							itmp64 = (itmp64+p)>>1;
						else			// y even
							itmp64 >>= 1;
					}

					fprintf(stderr,"Recovered initial shift %" PRIu64 "\n",itmp64);
					ASSERT((itmp64>>32) == 0ull,"Shift must be < 2^32!");
					GCHECK_SHIFT = itmp64;
				}
				/* Fermat-mod needs nothing here: GCHECK_SHIFT is the running (mod 2p) accumulator maintained at
				each check-product update (see the derivation there), so there is no initial shift to recover. The
				logfile-scraping fallback this arm used to carry is both unnecessary and wrong once that accumulator
				exists - and could not satisfy the < 2^32 assertion above for large m in any case. */
			}
			/* Apply the 2^GCHECK_SHIFT correction. In the Fermat-mod case GCHECK_SHIFT lives (mod 2p) rather than
			(mod p), the high half encoding a sign flip via 2^p == -1 (mod Fm), so split it accordingly: */
			itmp64 = GCHECK_SHIFT;	i = 0;	// i = "needs explicit negation" flag
			if(MODULUS_TYPE == MODULUS_TYPE_FERMAT && itmp64 >= p) { itmp64 -= p; i = 1; }
			ASSERT((itmp64>>32) == 0ull,"Shift must be < 2^32!");
			mi64_shlc(c_uint64_ptr, c_uint64_ptr, (uint32)p, (uint32)itmp64, j, (MODULUS_TYPE == MODULUS_TYPE_FERMAT));
			/*** Now that have undone shift, include extra modulus bit for Fermat-mod case ***/
			if(MODULUS_TYPE == MODULUS_TYPE_FERMAT) {
				// Negation (mod Fm) is Fm - c = ~c + 2 over the low p bits; the add can only carry out in the
				// c == 1 case, whose negative 2^p is then exactly represented by the extra high bit:
				if(i) {
					for(i = 0; i < j; i++) { c_uint64_ptr[i] = ~c_uint64_ptr[i]; }
					c_uint64_ptr[j] = mi64_add_scalar(c_uint64_ptr, 2ull, c_uint64_ptr, j);
					j++;
				} else {
					c_uint64_ptr[j++] = 0ull;
				}
			}
			// Use mi64 routines to compute d[]*PRP_BASE and do ensuing equality check:
			itmp64 = ((MODULUS_TYPE == MODULUS_TYPE_FERMAT) ? 3ull : (uint64)PRP_BASE);	// Fermat-mod uses PRP_BASE to store 2 for random-shift-offset scheme
			c_uint64_ptr[j] = mi64_mul_scalar(c_uint64_ptr, itmp64, c_uint64_ptr, j);
			// Carryout from d[]*PRP_BASE must be < PRP_BASE ; the mod-reduction loop just below folds any such
			// carry back in. (For p == 63 (mod 64) the top limb has only 1 spare bit, so a carry of up to
			// PRP_BASE-1 is a normal, legal outcome here, not an error.)
			ASSERT(c_uint64_ptr[j] < itmp64, "d[]*PRP_BASE result has unexpected carryout!");
			// Need to (mod N) ... store modulus N in d[] doubles-array, which is freed up by above convert_res_FP_bytewise(d,...) call:
			if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE) {
				// Loop rather than call to mi64_set_eq_scalar here, since need to set all elts = -1:
				for(i = 0; i < j; i++) { d_uint64_ptr[i] = -1ull; }
				d_uint64_ptr[j-1] >>= 64-(p&63);	// Leading word needs >> to leave just low p%64 bits set
			} else {
				// j = uint64 vector length; init sans the leading '1' word, then increment prior to mi64_div
				mi64_clear(d_uint64_ptr,j);
				d_uint64_ptr[j-1] = d_uint64_ptr[0] = 1ull;
			}
			for(i = 1; i < itmp64; i++) {
				if(!c_uint64_ptr[j] && mi64_cmpult(c_uint64_ptr,d_uint64_ptr,j)) break;
				cy = mi64_sub(c_uint64_ptr,d_uint64_ptr,c_uint64_ptr,j);	// c -= d, with d = 2^p-1
				c_uint64_ptr[j] -= cy;	//ASSERT(cy == 0ull, "mi64_sub result has unexpected borrow!");
			}
			ASSERT(mi64_cmpult(c_uint64_ptr,d_uint64_ptr,j), "Gerbicz checkproduct reduction (mod 2^p-1) failed!");
		  }
			if(mi64_cmp_eq(e_uint64_ptr,c_uint64_ptr,j)) {
				sprintf(cbuf,"At iteration %u, shift = %" PRIu64 ": Gerbicz check passed.\n",gchk_iter,RES_SHIFT);
				mlucas_fprint(cbuf,0);
				if(gchk_iter >= gchk_fail_iter) gchk_nfail = 0;	// v21: a pass at or beyond the last failure point clears the retry count
				// In G-check case we need b[] for that, thus skipped the d = b redundancy-copy ... do that now:
				memcpy(d, b, nbytes);
				s1 = sum64(b_uint64_ptr, npad); s2 = s3 = s1;	// Init triply-redundant checksum of G-checkproduct
			} else {
				// mi64_shlc_bits_align() takes a 32-bit bit count; above the residue-shift exponent limit enforced at startup
				// (p+63 > 2^32-1), skip the shifted-match diagnostic rather than pass it a truncated p:
				i = ((p+63) <= 0xFFFFFFFFull) ? mi64_shlc_bits_align(e_uint64_ptr,c_uint64_ptr,(uint32)p) : (uint32)-1;
				if(i != -1) {
					sprintf(cbuf,"Gerbicz check passes if D *= 2^%u (mod 2^p-1)\n",i);
					mlucas_fprint(cbuf,0);
					if(gchk_iter >= gchk_fail_iter) gchk_nfail = 0;	// v21: as above - once a rollback has mod-doubled the shift, every later pass comes this way
					// In G-check case we need b[] for that, thus skipped the d = b redundancy-copy ... do that now:
					memcpy(d, b, nbytes);
					s1 = sum64(b_uint64_ptr, npad); s2 = s3 = s1;	// Init triply-redundant checksum of G-checkproduct
				} else {
					/* v21: A failure of the end-of-run check rolls back exactly as any other G-check failure does, but
					since it recurs at the very end of every retry, an error which the rollback cannot clear (i.e. a
					reproducible one, not the transient data corruption this machinery targets) would retry forever
					and the run would never terminate. So bound the retries and hard-exit with a diagnostic instead of
					looping - the savefiles and the worktodo entry are left intact, and no result is emitted: */
					/* v21: bound the retries for every check, not just the end-of-run one: a reproducible error at one
					iteration otherwise rolls back to .G and fails there again forever. The count clears only when a check
					passes at or beyond the failure point (see the pass branch), so the earlier checkpoints passing again on
					the way back up do not reset it: */
					gchk_fail_iter = gchk_iter;
					if(++gchk_nfail > 3) {
						snprintf(cbuf,sizeof(cbuf),"%sGerbicz check at iteration %u failed %u times in a row - the error is not being cleared by restarting from the last-good-Gerbicz-check data, so it is not transient. Aborting rather than retrying without bound; %s savefiles left in place. Please check this machine for hardware errors.\n",gchk_final ? "Final " : "",gchk_iter,gchk_nfail,PSTRING);
						mlucas_fprint(cbuf,1); ASSERT(0,cbuf);
					}
					if(gchk_iter <= (uint32)ITERS_BETWEEN_GCHECKS)
						sprintf(cbuf,"Gerbicz check iteration %u failed! Restarting from scratch.\n",gchk_iter);
					else
						sprintf(cbuf,"Gerbicz check iteration %u failed! Restarting from last-good-Gerbicz-check data.\n",gchk_iter);
					mlucas_fprint(cbuf,0);
					ierr = ERR_GERBICZ_CHECK;
					NERR_GCHECK++;
					goto READ_RESTART_FILE;
				}
			}
			gcheck_passed_ihi = ihi;	// Only reached if the check passed: a failure jumps to READ_RESTART_FILE above
		}
		// v21: p-1: start a pending check epoch (see the restart-file read) here, where a[] is a plain residue:
		if(TEST_TYPE == TEST_TYPE_PM1 && DO_GCHECK && PM1_GCHECK_EPOCH_START == PM1_GCHECK_EPOCH_PENDING
			&& MLUCAS_KEEP_RUNNING && !loop_exit && ihi % ITERS_BETWEEN_GCHECK_UPDATES == 0) {
			memcpy(b, a, nbytes);	memcpy(u0, a, nbytes);	memcpy(d, b, nbytes);	PM1_GCHECK_EPOCH_START = ihi;
			s1 = sum64(b_uint64_ptr, npad); s2 = s3 = s1;
			snprintf(cbuf,sizeof(cbuf), "Starting a new Gerbicz check epoch at stage 1 iteration %u.\n",ihi);
			mlucas_fprint(cbuf,1);
		}
		// v21: Deferred loop-exit: the final Gerbicz check has now been done, so leave without a final-residue write,
		// exactly as the pre-check exit above would have. (No-op unless the check just done was the end-of-run one.)
		if(loop_exit)
			break;

		// A self-test (INTERACT) run only gets here between intervals of a multi-interval command-line p-1 stage 1. Don't write
		// savefiles for it: nothing reads them back, and they would clobber those of a production run of the same exponent:
		if(INTERACT) goto SKIP_SAVEFILE_WRITES;

		/* Make sure we start with primary restart file: */
		RESTARTFILE[0] = ((MODULUS_TYPE == MODULUS_TYPE_MERSENNE) ? 'p' : 'f');

		/* Oct 2014: Add every-10-million-iter file-checkpointing: deposit a unique-named restart file
		             p[exponent].xM every 10 million iterations, on top of the usual checkpointing.
		To avoid having to write an extra copy of the p-savefile, wait for the *next* checkpoint -
		i.e. ihi = (x million + ITERS_BETWEEN_CHECKPOINTS), or more simply, ilo = (x million) -
		then simply rename the (not yet updated) p-savefile to add the -M extension, and open a
		new version of the p-savefile on the ensuing checkpointing:
		*/
		if((ilo > 0) && (ilo%10000000 == 0)) {
			sprintf(cbuf, ".%dM", ilo/1000000);
			strcpy(g_cstr, RESTARTFILE);
			strcat(g_cstr, cbuf);
			// v21: mlucas_rename(), not rename(): the latter ignored MLUCAS_PATH (so under a nonempty prefix it
			// renamed a nonexistent cwd-relative name and always failed) and cannot replace an existing
			// destination on Windows. Same for the other rename() calls below:
			if(mlucas_rename(RESTARTFILE, g_cstr)) {
				snprintf(cbuf,sizeof(cbuf),"ERROR: unable to rename %s restart file ==> %s ... skipping every-10M-iteration restart file archiving\n",WORKFILE,g_cstr);
				fprintf(stderr,"%s",cbuf);
			}
		}	// ilo a multiple of 10 million?

	WRITE_RESTART_FILE:

		itmp64 = ihi;
		// If Pepin test is at final iteration, change PRP base to 3 for final write to file (cf. earlier assignment at line 1214). More info: https://github.com/primesearch/Mlucas/pull/11
		if (ihi == maxiter && TEST_TYPE == TEST_TYPE_PRIMALITY && MODULUS_TYPE == MODULUS_TYPE_FERMAT) PRP_BASE = 3;
		// v21: _atomic: stage the new checkpoint in a scratch file and rename it over the savefile, so that
		// a crash/kill/power-loss partway through the write cannot leave a truncated savefile behind:
		fp = mlucas_fopen_atomic(RESTARTFILE, "wb");
		if(fp) {		// In the non-PRP-test case, write_ppm1_savefiles() treats the latter 4 args as null:
			write_ppm1_savefiles(RESTARTFILE,p,n,fp, itmp64, (uint8 *)arrtmp,Res64,Res35m1,Res36m1, (uint8 *)e_uint64_ptr,i1,i2,i3);
			close_savefile(RESTARTFILE,fp); fp = 0x0;
			/* If we're on the primary restart file, set up for secondary: */
			if(RESTARTFILE[0] != 'q') {
				RESTARTFILE[0] = 'q';	goto WRITE_RESTART_FILE;
			} else {
				RESTARTFILE[0] = ((MODULUS_TYPE == MODULUS_TYPE_MERSENNE) ? 'p' : 'f');
			}
		} else {
			snprintf(cbuf,sizeof(cbuf), "ERROR: unable to open restart file %s for write of checkpoint data.\n",RESTARTFILE);
			mlucas_fprint(cbuf,1);
			/*
			Don't want to assert here - asllow processing to continue, in case this is a transient failure-to-open.
			e.g. due to a backup utility having temporarily locked the savefile, or an out-of-disk-space problem.
			*/
		}

		// v19: For PRP tests, add every-ITERS_BETWEEN_GCHECKS-iter last-good-Gerbicz-check savefile,
		// whose content gets updated that frequently but whose name remains fixed:
		RESTARTFILE[0] = ((MODULUS_TYPE == MODULUS_TYPE_MERSENNE) ? 'p' : 'f');
		if(DO_GCHECK) {
			/* The .G file is the last-good state that a failed check rolls back to, so it may only ever hold a residue and
			checkproduct that passed a check. ihi being a multiple of ITERS_BETWEEN_GCHECKS does not mean the check ran: it is
			skipped when an interrupt arrives, and an interrupt checkpoint can land on such an ihi - if the signal comes during
			the last subinterval of a check interval, or between its last squaring and the checkproduct update, the latter of
			which leaves b[] one update short. Writing that unchecked state here made every later check fail, and the rollback
			then restarted from it each time, so the run never finished. Require a check that passed at this very iteration: */
			if(ihi%ITERS_BETWEEN_GCHECKS == 0 && gcheck_passed_ihi == ihi) {
				strcpy(g_cstr, RESTARTFILE);
				strcat(g_cstr, ".G");
				fp = mlucas_fopen_atomic(g_cstr, "wb");	// v21: atomic-replace, as for the p/q savefiles above
				if(fp) {
					write_ppm1_savefiles(g_cstr,p,n,fp, itmp64, (uint8 *)arrtmp,Res64,Res35m1,Res36m1, (uint8 *)e_uint64_ptr,i1,i2,i3);
					close_savefile(g_cstr,fp); fp = 0x0;
				} else {
					snprintf(cbuf,sizeof(cbuf), "ERROR: unable to open Gerbicz-check savefile %s for write of checkpoint data.\n",g_cstr);
					mlucas_fprint(cbuf,1);
				}
			}	// ihi a multiple of ITERS_BETWEEN_GCHECKS?
		}

		/* v21: LL Jacobi check - on a passing check keep the two most recent Jacobi-passed checkpoints, p[exp].J (this one)
		and p[exp].J1 (the previous). A failing check normally implies the corruption postdates the last passing one (the
		symbol is invariant under the recurrence, so an earlier corruption that passed would go on passing), which makes .J
		the natural rollback target. .J1 covers the two ways that can fail: .J unreadable or failing its on-read check, and
		a corruption that landed exactly at a checked checkpoint, passed that check (so .J holds it) and fails every later
		one - the retry from .J then fails at the same iteration and the chain advances to .J1. Both exercised in tests: */
		if(do_jcheck && jchk_passed) {
			strcpy(g_cstr, RESTARTFILE);	strcat(g_cstr, ".J");
			snprintf(jchk_fname,STR_MAX_LEN, "%s.J1",RESTARTFILE);
			fp = mlucas_fopen(g_cstr, "rb");	// Only rotate if a .J exists yet (rename would just fail noisily otherwise)
			if(fp) {
				fclose(fp); fp = 0x0;
				if(mlucas_rename(g_cstr, jchk_fname)) {
					snprintf(cbuf,sizeof(cbuf), "WARN: unable to rename %s ==> %s; the previous Jacobi-passed checkpoint is lost.\n",g_cstr,jchk_fname);
					mlucas_fprint(cbuf,1);
				}
			}
			fp = mlucas_fopen_atomic(g_cstr, "wb");
			if(fp) {
				write_ppm1_savefiles(g_cstr,p,n,fp, itmp64, (uint8 *)arrtmp,Res64,Res35m1,Res36m1, (uint8 *)e_uint64_ptr,i1,i2,i3);
				close_savefile(g_cstr,fp); fp = 0x0;
			} else {
				snprintf(cbuf,sizeof(cbuf), "ERROR: unable to open Jacobi-check savefile %s for write of checkpoint data.\n",g_cstr);
				mlucas_fprint(cbuf,1);
			}
		}

	#ifdef MLUCAS_FAULT_INJECT
		/* Test-only: $MLUCAS_FAULT_STOP_AT=<iter> clears the run flag right here, *between* intervals - after this
		checkpoint's savefiles are written and before the next interval starts - which is exactly what a signal arriving
		during the checkpoint write does. Without the between-intervals interrupt handling the run went on with a
		frozen residue; with it, the next interval reports the interrupt and the run saves and exits: */
		{
			static int fs_done = 0; const char *fs_e = getenv("MLUCAS_FAULT_STOP_AT");
			if(fs_e && !fs_done && ihi == (uint32)strtoul(fs_e,0x0,10) && ierr == 0 && !INTERACT) {
				fs_done = 1;	MLUCAS_KEEP_RUNNING = 0;	MLUCAS_INTERRUPT_SIGNO = SIGINT;
				snprintf(cbuf,sizeof(cbuf), "FAULT INJECTION: run flag cleared between intervals at iteration %u.\n",ihi);
				mlucas_fprint(cbuf,1);
			}
		}
	#endif
	SKIP_SAVEFILE_WRITES:
		if(ierr == ERR_INTERRUPT) exit(0);

		// For Fermats and cofactor-PRP tests of either modulus type, exit only after writing final-residue checkpoint file:
		if( ihi == maxiter ) break;

		if((TEST_TYPE == TEST_TYPE_PRIMALITY || TEST_TYPE == TEST_TYPE_PRP) && p >= (1ull << 32) && ihi >= MAX_SELFTEST_ITERS) {
			fprintf(stderr,"Full-length LL/PRP tests on exponents this large not supported; exiting at self-test limit of %u.\n",MAX_SELFTEST_ITERS);
			exit(0);
		}

	  #if USE_FFTLEN_REVERSION
		/* If FFTlen was pvsly auto-increased due to ROE but latest interval clean and err-freq sufficiently low, revert
		FFTlen to default. Gating clauses in the if():
			- NERR_ROE > 0     : only attempt reversion if a roundoff error actually drove an FFT-length increase.
			                     Without this clause, a run whose in-use FFT exceeds the default purely because the .cfg
			                     file's fastest entry for this exponent is larger (i.e. not due to any ROE) reverted at
			                     *every* checkpoint; get_preferred_fft_radix() then immediately re-selected the same
			                     larger length and control fell through into the restart-file read path -> the
			                     restart-every-checkpoint livelock.
			- kblocks > default: only revert a larger-than-default in-use length.
			- kblocks > fft_length : don't revert below a user-forced FFT length.
			- (64*NERR_ROE)*ITERS_BETWEEN_CHECKPOINTS <= ihi ==> NERR_ROE <= ihi/ITERS_BETWEEN_CHECKPOINTS/64 , i.e.
			  "if cumulative count of worrisome ROEs <= 1 every 64th iteration interval, on average, revert".
		The SETUP_FFT path below completes the reversion: should get_preferred_fft_radix() re-select the same length we
		are already running (making this attempt a no-op), it resumes the loop in place rather than needlessly re-reading
		the savefile - see the fft_reversion_kblocks handling just after SETUP_FFT.
		*/
		if(NERR_ROE > 0 && kblocks > get_default_fft_length(p) && kblocks > fft_length && (NERR_ROE<<6)*ITERS_BETWEEN_CHECKPOINTS <= ihi) {
			fft_reversion_kblocks = kblocks;	// remember in-use length so SETUP_FFT can detect a no-op reversion
			kblocks = get_default_fft_length(p);	// Default FFT length in Kdoubles for this exponent
			// Clear out current FFT-radix data, since get_preferred_fft_radix() expects that:
			for(i = 0; i < NRADICES; i++) { RADIX_VEC[i] = 0; }
			NRADICES = 0;
			goto SETUP_FFT;
		}
	  #endif
		/*...reset loop parameters and begin next iteration cycle...	*/
	  #if USE_FFTLEN_REVERSION
	FFT_REVERSION_NOOP:	// a no-op FFT-length-reversion attempt resumes here, skipping the needless savefile re-read
	  #endif
		ilo = ihi;
		ihi = ilo+ITERS_BETWEEN_CHECKPOINTS;
		/* If Pépin-test-with-residue-shift, re-init the random-offset-bit array. Note the TEST_TYPE clause: the
		random-bit scheme (residue *= 2 whenever the shift update picks up a 1 bit) exists only for the Pépin test,
		where PRP_BASE is set to 2 for exactly that purpose. A Fermat-mod *PRP* test - i.e. the PRP phase of a
		PRP-CF run - shares this code path but has its own, unrelated use for BASE_MULTIPLIER_BITS (the LR-modpow
		multiply-by-base bits), which the TEST_TYPE_PRP clause far above deliberately zeroes because the G-check
		needs an all-squarings chain. Without the clause, this refill overwrote those zeros from the second
		checkpoint interval on, and the carry step then multiplied the residue by PRP_BASE - 3 for a 3-PRP test -
		while the shift bookkeeping credited it with a factor of 2, silently corrupting the residue: */
		if(MODULUS_TYPE == MODULUS_TYPE_FERMAT && TEST_TYPE == TEST_TYPE_PRIMALITY && update_shift) {
			j = ((ITERS_BETWEEN_CHECKPOINTS+63) >> 6);
			for(i = 0; i < j; i++) { BASE_MULTIPLIER_BITS[i] = rng_isaac_rand(); }; i = ITERS_BETWEEN_CHECKPOINTS&63;	// i = #low bits used in high limb
		//	fprintf(stderr,"Iter %u: random-bit-array popcount = %u\n",ilo,mi64_popcount(BASE_MULTIPLIER_BITS,j) - popcount64(BASE_MULTIPLIER_BITS[j-1] >> i));
		}
	}

	/*...For timing tests, print timing and 64-bit residue and return timing via arglist runtime ptr...	*/
	*runtime = tdiff;

	/* If Selftest mode... */
	if(INTERACT) {
		fprintf(stderr, "%u iterations of %s with FFT length %u = %u K, final residue shift count = %" PRIu64 "\n",timing_test_iters,PSTRING,n,kblocks,RES_SHIFT);
		// If TEST_TYPE non-default (e.g. PRP for Mersennes), add text indicating that:
		if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE && TEST_TYPE == TEST_TYPE_PRP)
			sprintf(cbuf,"PRP-%u ",PRP_BASE);
		else
			cbuf[0] = '\0';

		/* If Fermat number, make sure exponent a power of 2: */
		if(MODULUS_TYPE == MODULUS_TYPE_FERMAT)
			ASSERT((p >> findex) == 1,"Require (p >> findex) == 1");

		if(timing_test_iters > AME_ITER_START) {
			AME /= (timing_test_iters - AME_ITER_START);
			fprintf(stderr, "%sRes64: %016" PRIX64 ". AvgMaxErr = %10.9f. MaxErr = %10.9f. Program: E%s\n", cbuf, Res64, AME, MME, VERSION);
		} else {
			fprintf(stderr, "%sRes64: %016" PRIX64 ". AvgMaxErr N/A. MaxErr = %10.9f. Program: E%s\n", cbuf, Res64, MME, VERSION);
		}
		/* MSVC/.NET incorrectly output these when using uint64 and %20" PRIu64 " format, so cast to double and print: */
		fprintf(stderr, "Res mod 2^35 - 1 = %20.0f\n",(double)Res35m1);
		fprintf(stderr, "Res mod 2^36 - 1 = %20.0f\n",(double)Res36m1);

		/* v21: two self-test sanity checks the Selfridge-Hurwitz comparison below cannot make.
		#184 adds the equivalent zero-residue guard for production runs and explicitly leaves the
		self-test side alone ("strengthening that pass criterion is a separate matter"); this is that.

		1. An identically-zero residue. The comparison below cannot catch it, because the (*sh0 != 0)
		tests treat a zero reference as "no data yet" and *store* the computed value rather than
		checking it - so an all-zero result is accepted and then becomes the expected answer for
		every later run. A genuine residue is zero with probability ~2^-64, and all three of Res64,
		Res35m1 and Res36m1 being zero together means the transform produced nothing. */
		if(Res64 == 0ull && Res35m1 == 0ull && Res36m1 == 0ull
		 // An LL test run to exactly p-2 iterations on a prime M(p) legitimately ends at zero:
		 && !(TEST_TYPE == TEST_TYPE_PRIMALITY && MODULUS_TYPE == MODULUS_TYPE_MERSENNE && (uint64)timing_test_iters == p-2ull) ) {
			fprintf(stderr, "  ***   Zero-residue Error   ***\n");
			fprintf(stderr, " The residue is identically zero - the transform produced no data.\n");
			return ERR_ZERO_RESIDUE;
		}
		/* 2. A roundoff error of exactly zero over the whole run. fracmax measures distance from the
		nearest integer and zero is exactly an integer, so a transform running on all-zero or otherwise
		trivial data reports a *perfect* error while computing nothing - the roundoff check is blind to
		precisely the case it most needs to catch. radix1008/4032 did exactly this, returning Res64 = 0
		with a flawless AvgMaxErr.
		Gated on AME having actually been accumulated: MaxErr == 0.0 is legitimate for the first few
		tens of iterations of a healthy run, while the residue is still a small integer, which is why
		AME collection only starts at AME_ITER_START. Measured across a full self-test sweep the
		smallest AvgMaxErr at any FFT length, down to 2K, is 0.216 - a real run is nowhere near zero. */
		if(timing_test_iters > AME_ITER_START && (AME == 0.0 || MME == 0.0)) {
			fprintf(stderr, "  ***   Zero-roundoff Error   ***\n");
			fprintf(stderr, " AvgMaxErr = %10.9f, MaxErr = %10.9f over %u iterations: a roundoff error of exactly\n", AME, MME, timing_test_iters);
			fprintf(stderr, " zero means the transform is operating on trivial data, not that it is unusually accurate.\n");
			return ERR_ZERO_ROUNDOFF;
		}

		/* If they are provided, check the Selfridge-Hurwitz residues.
		NB: each of the three checks below may only *set* resFlag, never clear it. Prior to v21 the
		match arms did 'resFlag = 0', so a Res64 mismatch was erased by a subsequent Res35m1 match. */
		if(sh0) {
			if(*sh0 != 0) {
				if (Res64 != *sh0) {
					resFlag = 1;	/* False */
					fprintf(stderr, "  ***   Res64 Error   ***\n");
					fprintf(stderr, " current   = %20.0f\n", (double)Res64);
					fprintf(stderr, " should be = %20.0f\n", (double) *sh0);
				}
			} else
				*sh0 = Res64;
		}
		if(sh1) {
			if(*sh1 != 0) {
				if (Res35m1 != *sh1) {
					resFlag = 1;	/* False */
					fprintf(stderr, "  ***   Res35m1 Error   ***\n");
					fprintf(stderr, " current   = %20.0f\n", (double)Res35m1);
					fprintf(stderr, " should be = %20.0f\n", (double) *sh1);
				}
			} else
				*sh1 = Res35m1;
		}
		if(sh2) {
			if(*sh2 != 0) {
				if (Res36m1 != *sh2) {
					resFlag = 1;	/* False */
					fprintf(stderr, "  ***   Res36m1 Error   ***\n");
					fprintf(stderr, " current   = %20.0f\n", (double)Res36m1);
					fprintf(stderr, " should be = %20.0f\n", (double) *sh2);
				}
			} else
				*sh2 = Res36m1;
		}
		/*...print runtime in hh:mm:ss format.	*/
		{
			double mhz = cpuset_mean_mhz();	// sampled once, now, at the end of the run
			if(mhz > 0)
				fprintf(stderr, "Clocks =%s  [core clock at end of run: %.0f MHz]\n",get_time_str(tdiff), mhz);
			else
				fprintf(stderr, "Clocks =%s\n",get_time_str(tdiff) );
		}
		// Command-line p-1: take the Stage 1 GCD, as the workfile-driven path does below, so a factor gets reported:
		if(TEST_TYPE == TEST_TYPE_PM1) {
			j = (p+63+(MODULUS_TYPE == MODULUS_TYPE_FERMAT))>>6; arrtmp[j-1] = 0ull;
			convert_res_FP_bytewise(a,(uint8 *)arrtmp,n,p,0x0,0x0,0x0);
			mi64_sub_scalar(arrtmp,1ull, arrtmp,j);	// S1 GCD needs residue-1; borrow across limbs, since the low one can be 0
			gcd(1,p,arrtmp,0x0,j,gcd_str);
		}
		/*exit(EXIT_SUCCESS);*/
 		return(resFlag);
	}	/* endif(INTERACT) */

PM1_STAGE2:	// Stage 2 invocation is several hundred lines below, but this needs to go at start of big if/else block containing that.
	/*...Check (probable) primality:	*/
	if(TEST_TYPE == TEST_TYPE_PRIMALITY || TEST_TYPE == TEST_TYPE_PRP)
	{
		/* v19: for Mersenne-mod PRP, we use a Gerbicz-check modified-PRP test with 2 more squarings than standard Fermat-mod PRP,
		at the end of which PRP-ness is indicated by the final residue == PRP_BASE^2. Since PRP_BASE is a uint32, the latter is
		as large as 64 bits, thus simply check whether Res64 == PRP_BASE^2 and infer all-higher-words-0-ness by additionally
		checking whether Res64 % 2^35-1 == Res35m1 and Res64 % 2^36-1 == Res36m1:
		*/
		if(TEST_TYPE == TEST_TYPE_PRP && MODULUS_TYPE != MODULUS_TYPE_FERMAT)	// Applies only to mod-M(p) case,
		{																		// Pepin-test and LL are handled in next clause.
			ASSERT(ihi == p, "Gerbicz-check-modified PRP-test requires p mod-squarings!");
			/* Final PRP-residue which is *reported*, OTOH, is the standard Fermat-style (p-2)-squaring one.
			That requires us to do 2 mod-divs of the 2-squares-too-many prp-residue r by the PRP-test base b.
			If b divides r, we're good. Otherwise, need to find multiple of modulus m = 2^p-1 which needs to
			be added to r to make result divisible by b, i.e. k such that (r + k.m) == 0 (mod b); here's how:

			Compute r' := r (mod b) and m' := m (mod b). Then, since b small (typically O(1)) can simply start
			with r' and loop, each pass adding m' until sum == 0 (mod b), needing at most b-1 loop execs.
			Or better, use mod-inverses to solve
									r' + k.m' == 0 (mod b)	[*]
			Compute mi' such that m'.mi' == 1 (mod b). Then multiplying [*] by mi' we have
									r'.mi' + k.m'.mi' == r'.mi' + k == 0 (mod b),
			which we solve for k:
									k = -r'.mi' (mod b) .
			The best part of the mod-inverse approach is that since b is 32-bit, we can handle both mod-div-by-b steps
			in one go, by instead working the above computations (mod b^2):
				1. Compute r" := r (mod b^2) and m" := m (mod b^2);
				2. Compute mi" such that m".mi" == 1 (mod b^2)
				3. Solve for k = -r".mi" (mod b^2) .
			*/
			uint64 kprod[2];	// 128-bit r".mi" product in [3]
			j = (p+63)>>6;	itmp64 = PRP_BASE*(uint64)PRP_BASE;
			// Init vector to hold m = 2^p-1:
			d_uint64_ptr[j-1] = (1ull<<(p&63)) - 1ull;	for(i = 0; i < (j-1); i++) { d_uint64_ptr[i] = -1ull; }
		  // [1]:
			mi64_div(arrtmp, &itmp64, j,1, 0x0,&rmodb);	// Omit quotient computation; remainder r" in rmodb
			mmodb = twopmmodq64(p,itmp64);				// m"
			// In the most common case PRP_BASE = 3, use that 2^6 == 1 (mod 9), thus 2^p == 2^(p mod 6) (mod 9)
			if(PRP_BASE == 3)
				ASSERT(mmodb == (1ull<<(p % 6)) % 9,"2^p == 2^(p mod 6) (mod 9) fails!");
			// mmodb = (2^p-1) % base ... for reasons unknown, the macro MOD_SUB64 was not inlined properly under gdb
			if(mmodb)
				mmodb--;
			else
				mmodb = itmp64-1ull;	//MOD_SUB64(mmodb,1ull,itmp64, mmodb);
		  // [2]: mi" in i1:
			i1 = modinv64(mmodb,itmp64);
		  // [3]: k ends up in i2, and may need reduction (mod b^2):
			MUL_LOHI64(rmodb,i1, i2, i3);
			// r" and mi" are both < b^2, so for b >= 2^16 their product needs up to 128 bits - reduce all of it:
			kprod[0] = i2; kprod[1] = i3;
			mi64_div(kprod, &itmp64, 2,1, 0x0,&i2);
			if(i2) i2 = itmp64 - i2;	// if(k) k = -r".mi" (mod b^2) = b^2 - r".mi" .
			// i2 contains the needed multiplier k. Since ensuing quotient computation needs separate arrays
			// for dividend and quotient, stash output of mi64_mul_scalar_add_vec2 in c[] and ensuing quotient back in arrtmp[]:
			c_uint64_ptr[j] = mi64_mul_scalar_add_vec2(d_uint64_ptr,i2,arrtmp, c_uint64_ptr, j);
			// Now short-div - allowing for the possibility of a carryout from above mi64_mul_scalar_add_vec2() call -
			// by base and check that remainder 0. Note that we do want the quotient now, as that is our reside/base:
			mi64_div(c_uint64_ptr, &itmp64, j+1,1, arrtmp,&rmodb);	ASSERT(rmodb == 0ull,"After short-div, R != 0 (mod B)");
			// And recompute the S-H residues:
			res_SH(arrtmp,j,&Res64,&Res35m1,&Res36m1);
			// Now that residue is standard Fermat-PRP-test one, check if == 1:
			isprime = (arrtmp[0] == 1ull);
			if(isprime) { // Check the arrtmp[] array for non-zero elements; see https://github.com/primesearch/Mlucas/issues/15
				for(i = 1; i < j; i++) {
					if(arrtmp[i] != 0x0) { isprime = 0; break; }
				}
			}
		} else if(MODULUS_TYPE == MODULUS_TYPE_FERMAT) {
			/* Pépin test: F_m is prime iff the final residue == N-1 == -1 (mod N). That comparison -
			unlike the LL test's "residue == 0" in the else-clause below - is NOT invariant under the
			circular residue shift, so it must not be read off the *shifted* double-float array a[]:
			doing so reports a genuine Fermat prime as composite whenever the run ends with a nonzero
			RES_SHIFT, which is the default (the shift is randomized at the start of a fresh run).
			So use the shift-removed uint64 residue in arrtmp[] - filled by the convert_res_FP_bytewise()
			call at the end of the iteration loop - which is the same array the Mersenne-PRP clause above
			tests. It holds the residue fully reduced (mod N) but truncated to p bits, so N-1 = 2^p shows
			up as all-limbs-zero; a Pépin residue of 0 cannot occur (gcd(3,F_m) = 1), so no ambiguity.
			[The one route here which bypasses that loop-end call is the PRP-CF restart shortcut above the
			iteration loop, which leaves arrtmp[] holding the savefile residue with the shift re-applied by
			convert_res_bytewise_FP(). The verdict below is then stale, but harmlessly so: that shortcut is only
			taken when KNOWN_FACTORS[0] != 0, in which case Suyama_CF_PRP() overwrites isprime further down and
			rebuilds arrtmp[] from a[] itself.] */
			isprime = 1;
			j = (p+63)>>6;	// # of 64-bit limbs in the p-bit residue
			for(i = 0; i < j; i++) {
				if(arrtmp[i] != 0ull) { isprime = 0; break; }
			}
		} else {	// older impl. of LL-test isprime parsed the entire double-float residue array:
			/* LL test: prime iff residue == 0, which *is* shift-invariant, so the shifted a[] is fine here: */
			isprime = 1;
			for(i = 0; i < n; i++) {
				j = i + ( (i >> DAT_BITS) << PAD_BITS );
				if(a[j] != 0.0) { isprime = 0; break; }
			}
		}

	/************************************************************************************************************************/
	// At this point, for LL-test-of-M(p)/Pepin-test-of-F(m) we have redundant uint64/double residues in arrtmp[] and a[].
	// For PRP-test of M(p), arrtmp[] = uint64 base-3 Fermat-PRP residue gotten via above a[]/9 (mod M(p)) postprocessing step.
	// Thus, for PRP-CF code below, for M(p) we're good to go; for F(m) we need 1 more FFT-square of a[] and convert-to-int,
	// which logic is handled in the Suyama_CF_PRP() routine.
	// At present the Primenet server handles PRP-CF reporting by way of the Res64 for the preceding M(p) PRP-test,
	// the list of known factors used, and the basic "is PRP?" result for the corresponding cofactor.
	/************************************************************************************************************************/

		char Res2048[513];
		// Must save Res2048 before PRP cofactor test: https://github.com/primesearch/Mlucas/issues/25
		if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE)
			for (int i = 31; i >= 0; i--) sprintf(Res2048+496-i*16, "%016" PRIX64, arrtmp[i]);

		// v21: PRP-CF: Cofactor-PRP test applies to primality/Fermat (which we follow by 1 additional mod-squaring
		// to convert the base^((N-1)/2) Pepin/Euler-PRP residue to a base^(N-1) Fermat-PRP one) and PRP/Mersenne residues:
		if(KNOWN_FACTORS[0])	// This is automatically false for LL-test
			// v21: hand over the number of mod-squarings actually completed - that is ihi, which the loop
			// above leaves == maxiter. ilo is only the *start* of the final checkpoint interval (the `ilo = ihi`
			// update sits after the loop's break), so it carries no information about test completion:
			isprime = Suyama_CF_PRP(p, &Res64, nfac, a,b,arrtmp, ihi, func_mod_square, n, scrnFlag, &tdiff, gcd_str);

		// JSON-formatted result report for LL/PRP/cofactor-PRP tests of M(p):
		if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE) {
			// UTC is for the result as submitted to the server:
			calendar_time = time(NULL);
			gm_time = gmtime(&calendar_time);
			if(!gm_time)	// If UTC not available for some reason, just substitute the local time:
				gm_time = localtime(&calendar_time);
			// Want 'UTC' instead of 'GMT', so include that in lieu of the %Z format specifier (but also see https://www.mersenneforum.org/showthread.php?p=653672#post653672 as UTC is actually redundant)
			strftime(timebuffer,SIZE,"%Y-%m-%d %H:%M:%S",gm_time);
			// Trio of p-1 fields all 0; g_cstr holds the formatted output line here. Need to differentiate
			// between this PRP-CF result and the preceding PRP; set the otherwise-unused s2_partial flag:
			generate_JSON_report(isprime,p,n,Res64,Res2048,timebuffer, 0,0ull,0x0,s2_partial, g_cstr);
		}
		// For Non-cofactor LL/PRP runs, print summary status to logfile:
		if(!KNOWN_FACTORS[0]) {
			// Unbelievable - I must be hallucinating:
			if(isprime) {
				if(MODULUS_TYPE == MODULUS_TYPE_FERMAT) {
					/*... this gets written both to file and to stdout, the latter irrespective of whether the run is in interactive mode...	*/
					snprintf(cbuf,sizeof(cbuf), "%s is a new FERMAT PRIME!!!\nPlease send e-mail to ewmayer@aol.com.\n",PSTRING);
					mlucas_fprint(cbuf,1);
				}
				else if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE)
				{
					for(i=0; knowns[i] != 0; i++) {
						if(p == knowns[i])
							break;
					}
					if(knowns[i] != 0) {
						snprintf(cbuf,sizeof(cbuf), "%s is a known MERSENNE PRIME.\n",PSTRING);
						mlucas_fprint(cbuf,(INTERACT || scrnFlag));	// Latter clause == "Echo output to stderr?"
					} else {
						// This gets written both to file and to stderr, the latter irrespective of whether the run is in interactive mode:
						snprintf(cbuf,sizeof(cbuf), "%s is a (probable) new MERSENNE PRIME!!!\nPlease send e-mail to ewmayer@aol.com and woltman@alum.mit.edu.\n",PSTRING);
						mlucas_fprint(cbuf,1);
					}
				}
				else
					ASSERT(0, "Unsupported modulus type!");
			}
			/*
			The more likely scenario - it's not prime, so we form a 64-bit residue and write that.
			If residue has < 64 bits, print a warning.
			*/
			else {
				// Otherwise, write the 64-bit hex residue. As of v19, we write the old-style HRF-formatted result
				// just to the exponent-specific logfile, and the server-expected JSON-formatted result to the results file:
				// Note that Fermat primality tests are not submitted to server, so accordingly we slightly modify the output. More info: https://github.com/primesearch/Mlucas/pull/11
				snprintf(cbuf,sizeof(cbuf), "%s is not prime. Program: E%s. Final residue shift count = %" PRIu64 ".\n",PSTRING,VERSION,RES_SHIFT);
				mlucas_fprint(cbuf,1);
				if (MODULUS_TYPE == MODULUS_TYPE_FERMAT) snprintf(cbuf,sizeof(cbuf), "Selfridge-Hurwitz residues Res64,Res35m1,Res36m1 = %016" PRIX64 ",%11" PRIu64 ",%11" PRIu64 ".\n",Res64,Res35m1,Res36m1);
				else {
					snprintf(cbuf,sizeof(cbuf), "If using the manual results submission form at mersenne.org, paste the following JSON-formatted results line:\n%s\n",g_cstr);
					// v19: Finish with the JSON-formatted result line:
					append_result_line(OFILE,g_cstr);
				}
				mlucas_fprint(cbuf,1);
			}
		} else if (MODULUS_TYPE == MODULUS_TYPE_MERSENNE) {	// Cofactor-PRP run:
			snprintf(cbuf,sizeof(cbuf),"If using the manual results submission form at mersenne.org, paste the following JSON-formatted results line:\n%s\n",g_cstr);
			mlucas_fprint(cbuf,1);
			// Write JSON-formatted result line to results file:
			append_result_line(OFILE,g_cstr);
		}
	} else if(TEST_TYPE == TEST_TYPE_PM1) {
		DO_GCHECK = FALSE;	// v21: the Gerbicz check covers stage 1 only; stage 2's savefile I/O must not look for its product
		// If just completed S1, do a GCD. (ihi == maxiter) is true of both just-completed S1 and completed-S1 residue read from savefile,
		// but in the latter case set ilo == ihi to differentiate between the two. ***6/22/21: BUT! If run halted mid-GCD, on restart
		// will have ilo == ihi ... supplement with what amounts to 'grep GCD [STATFILE]', if found, then GCD completed.
		// That grep only says a GCD finished, not that its result reached the results file: the "GCD" line goes to the .stat
		// file before the JSON result is written, and a .stat file left by an earlier run on this exponent also matches.
		// Skipping is only safe when a stage 2 follows, since its GCD finds any factor stage 1 would have. With no stage 2
		// (B2 <= B1, or LowMem set) this GCD is the only report the assignment gets, so always redo it:
		const int s2_follows = !use_lowmem && B2 > B1 && B2_start < B2;
		if( ilo < ihi || !s2_follows || !filegrep(STATFILE,"GCD",cbuf,0))
		{	// j = #limbs; clear high limb before filling arrtmp[0:j-1] with bytewise residue just to be sure:
			j = (p+63+(MODULUS_TYPE == MODULUS_TYPE_FERMAT))>>6; arrtmp[j-1] = 0ull;
			convert_res_FP_bytewise(a,(uint8 *)arrtmp,n,p,0x0,0x0,0x0);
			/* v21: Jacobi-check the exact integer about to go to the GCD (and, renamed, to any later stage 2 run): E is
			even, so J(3^E | N) must be +1. This guards the FP->integer conversion path, which the Gerbicz check cannot
			see (both of its operands go through it). A failure here means a corrupt final residue; stop rather than
			hand it on - the p/q savefiles are intact and a restart re-reads and re-checks them: */
			{
				int jthr_started = 0, jchk_on = JACOBI_CHECK && jacobi_check_available();
				struct jacobi_thread_args jargs = { p, 0x0, (uint32)j, 0, 0.0 };
			  #if defined(MULTITHREAD) && defined(USE_PTHREAD)
				pthread_t jthr;
				/* Overlap the check with the GCD: it needs the residue *before* the -1 below, so give the thread its own
				copy in c[] (free scratch at this point; absent in LowMem = 2, where the check runs inline instead): */
				if(jchk_on && c_uint64_ptr != 0x0) {
					memcpy(c_uint64_ptr, arrtmp, j*sizeof(uint64));	jargs.res = c_uint64_ptr;
					jthr_started = (pthread_create(&jthr, 0x0, jacobi_thread_main, &jargs) == 0);
				}
			  #endif
				if(jchk_on && !jthr_started) { jargs.jsym = jacobi_check(p, arrtmp, j, 0, &jargs.tsec); }
				mi64_sub_scalar(arrtmp,1ull, arrtmp,j);	// S1 GCD needs residue-1; borrow across limbs, since the low one can be 0
				i = gcd(1,p,arrtmp,0x0,j,gcd_str);	// 1st arg = stage just completed
			  #if defined(MULTITHREAD) && defined(USE_PTHREAD)
				if(jthr_started) pthread_join(jthr, 0x0);
			  #endif
				/* A wrong residue cannot produce a false factor - any nontrivial gcd(res-1, N) divides N - so acting on the GCD
				before the verdict is safe; a failed check still stops the run, since the residue also goes to .s1 and to any
				later stage 2: */
				if(jchk_on) {
					jsym = jargs.jsym; jchk_tsec = jargs.tsec;
					if(jsym == 1) {
						snprintf(cbuf,sizeof(cbuf), "Stage 1 final residue passed the Jacobi check (%.1f sec%s).\n",jchk_tsec,jthr_started ? ", overlapped with the GCD" : "");
						mlucas_fprint(cbuf,1);
					} else {
						NERR_JACOBI++;
						snprintf(cbuf,sizeof(cbuf), "Stage 1 final residue FAILED the Jacobi check (symbol = %d, expected +1, %.1f sec): the residue handed to the GCD is corrupt. Aborting; %s savefiles left in place - restarting re-reads and re-checks them.\n",jsym,jchk_tsec,PSTRING);
						mlucas_fprint(cbuf,1); ASSERT(0,cbuf);
					}
				}
			}
			// If factor found, gcd() will have done needed status-file-writes:
			if(i || !s2_follows) {	// Report now if a factor was found or no stage 2 follows (B2 <= B1, or LowMem set)
				// Write JSON output and go to next assignment:
				B2_start = B2 = 0ull;	// Need JSON output to reflect that no S2 was run
				calendar_time = time(NULL);
				gm_time = gmtime(&calendar_time);
				if(!gm_time)	// If UTC not available for some reason, just substitute the local time:
					gm_time = localtime(&calendar_time);
				strftime(timebuffer,SIZE,"%Y-%m-%d %H:%M:%S UTC",gm_time);
				generate_JSON_report(0,p,n,0ull,NULL,timebuffer, B1,B2,gcd_str,s2_partial, g_cstr);	// g_cstr holds JSONified output
				snprintf(cbuf,sizeof(cbuf), "If using the manual results submission form at mersenne.org, paste the following JSON-formatted results line:\n%s\n",g_cstr);
				mlucas_fprint(cbuf,0);
				append_result_line(OFILE,g_cstr);
			}
		}
		// Huge-FFT runs on low-mem systems only allow Stage 1:
		if(!use_lowmem) {
			// Stage 2: set #buffers based on available system RAM
			if(B2_start < B2) {
				// Must clear BASE_MULTIPLIER_BITS in prep for S2:
				j = ((ITERS_BETWEEN_CHECKPOINTS+63) >> 6);
				for(i = 0; i < j; i++) {
					BASE_MULTIPLIER_BITS[i] = 0ull;
				}
				// If user did not preset via -pm1_s2_nbuf, set PM1_S2_NBUF based on available RAM.
				// n doubles need n/2^17 MB; use KB and double-math for the intermediates here:
				j = SYSTEM_RAM*(double)MAX_RAM_USE*0.01;
				if(!PM1_S2_NBUF) {
				#ifdef OS_TYPE_LINUX
					printf("INFO: %u MB of free system RAM detected; will use up to %u%% = %u MB of that for p-1 stage 2.\n",SYSTEM_RAM,MAX_RAM_USE,j);
				#else
					printf("INFO: %u MB of available system RAM detected; will use up to %u%% = %u MB of that for p-1 stage 2.\n",SYSTEM_RAM,MAX_RAM_USE,j);
				#endif
					// Assume 5 of those n-double chunks are already used for Stage 1 residue and other stuff.
					// Guard the '- 5' against unsigned wraparound when fewer than 5 residue-sized buffers fit
					// in the available RAM (e.g. a large Fermat whose residue is several GB): without this the
					// uint32 subtraction underflows to ~2^32, the 'need >= 24 buffers' assert below is fooled
					// into passing, and Stage 2 then aborts trying to allocate billions of buffers (see #120).
					PM1_S2_NBUF = (uint32)(j*1024./(n>>7));
					PM1_S2_NBUF = (PM1_S2_NBUF > 5) ? (PM1_S2_NBUF - 5) : 0;
					fprintf(stderr,"Available memory allows up to %u Stage 2 residue-sized memory buffers.\n",PM1_S2_NBUF);
				} else {
					fprintf(stderr,"User specified a maximum of %u Stage 2 residue-sized memory buffers.\n",PM1_S2_NBUF);
					// '+ 5' on the left rather than '- 5' on the right, to avoid the same unsigned underflow (see #120):
					if( PM1_S2_NBUF + 5 > (uint32)(j*1024./(n>>7)) )
						fprintf(stderr,"WARNING: User-specified maximum number of Stage 2 buffers may exceed %u MB of available RAM.\n",j);
				}
				ASSERT(PM1_S2_NBUF >= 24,"p-1 Stage 2 requires at least 24 residue-sized memory buffers!\n");
				// See if S2 restart file exists:
				strcpy(g_cstr,RESTARTFILE); g_cstr[0] = ((MODULUS_TYPE == MODULUS_TYPE_MERSENNE) ? 'p' : 'f'); strcat(g_cstr, ".s2");
				// If a regular (non-continuation, i.e. B2_start = B1) stage 2 and S2 restart file exists, read
				// bounds and bigstep D from logfile to infer relocation-prime psmall from D and seed the call to
				// pm1_bigstep_size() with that to ensure our restart-run bigstep shares the same relocation-prime:
				if(!s2_continuation) {
					fp = mlucas_fopen(g_cstr,"rb");
					if(fp) {
						// This snip reads the relocation-prime from the high byte of the nsquares field, byte 10 of the S2 savefile:
						i = fgetc(fp);
						if(!test_types_compatible(i, TEST_TYPE)) {
							snprintf(cbuf,sizeof(cbuf), "%s: TEST_TYPE != fgetc(fp)\n",g_cstr); ASSERT(0,cbuf);
						}
						if((i = fgetc(fp)) != MODULUS_TYPE) {
							snprintf(cbuf,sizeof(cbuf), "ERROR: %s: MODULUS_TYPE != fgetc(fp)\n",g_cstr); ASSERT(0,cbuf);
						}
						// Must check for EOF on *every* one of the 8 nsquares bytes, not just the last one: the stage 2
						// checkpoint-write opens this file in "wb" mode, i.e. truncates it, so a kill/crash/power-loss
						// during such a write leaves a < 10-byte .s2 behind. Folding the resulting EOF (= -1) returns
						// into itmp64 as 0xFF bytes would yield a garbage stage 2 q of checkpoint; treat any short read
						// as "no usable checkpoint data" instead, and leave psmall and the S2 bounds at their defaults,
						// which makes the ensuing pm1_stage2() call redo stage 2 from B2_start:
						int ibyte;	// Needs to be a signed int to allow an unambiguous compare vs EOF
						itmp64 = 0ull;
						for(j = 0; j < 8; j++) {
							if((ibyte = fgetc(fp)) == EOF) break;
							itmp64 += (uint64)ibyte << (8*j);
						}
						fclose(fp); fp = 0x0;
						if(j < 8) {
							snprintf(cbuf,sizeof(cbuf),"WARNING: stage 2 savefile %s is truncated [< 10 bytes] ... ignoring its checkpoint data; stage 2 will restart from B2_start.\n",g_cstr);
							mlucas_fprint(cbuf,1);
						} else {
							psmall = (uint32)(itmp64 >> 56);	// Relocation-prime psmall is stored in the high byte of the nsquares field
							itmp64 &= 0x00FFFFFFFFFFFFFFull;	// Mask off psmall to get stage 2 q of checkpoint data
							fprintf(stderr,"Read iter = %" PRIu64 " and relocation-prime psmall = %u from savefile %s.\n",itmp64,psmall,g_cstr);
							// Now parse logfile to get proper B2 and validate corresponding B2_start vs B2/[psmall from .s2 file].
							// Logfiles can be messy and include one or more aborted-restarts; we want the last B2_start-containing
							// entry followed by a savefile-write entry, as inferred from presence of a "% complete" substring:
							j = filegrep(STATFILE,"% complete",cbuf,-1);	// Trailing -1 means return last such match, if any, in cbuf
							filegrep(STATFILE,"B2_start = ",cbuf,j);	// Trailing j-arg means return last such match before line j, if any, in cbuf
							// If match "B2_start =", read bigstep D from match-line and infer relocation-prime psmall from D:
							if(strlen(cbuf)) {
								char_addr = strstr(cbuf,"B2_start = ");
								B2_start = (uint64)strtoull(char_addr+11, &cptr, 10);	ASSERT(B2_start != -1ull, "strtoull() overflow detected.");
								char_addr = strstr(cbuf,"B2 = ");
								B2 = (uint64)strtoull(char_addr+5, &cptr, 10);	ASSERT(B2 != -1ull, "strtoull() overflow detected.");
								// Relocation-prime as inferred from the logfile's bigstep D. Init = the .s2 file's own psmall,
								// so that a logfile line lacking a "Bigstep = " field means "nothing to cross-check against"
								// rather than "psmall = 0"; a *malformed* bigstep does set this to 0, so that the mismatch
								// is caught by the ensuing ASSERT:
								uint32 psmall_log = psmall;
								char_addr = strstr(cbuf,"Bigstep = ");
								if(char_addr) {
									i = strtoul(char_addr+10, &endp, 10);
									if((i%210) == 0)
										psmall_log = 11;
									else if((i%330) == 0)
										psmall_log = 7;
									else {
										fprintf(stderr,"WARNING: Bigstep value %u read from logfile %s unsupported ... ignoring.\n",i,g_cstr);
										psmall_log = 0;
									}
								}
								// Now compare the params from the restartfile vs those captured in the log:
								if(psmall)
									ASSERT(psmall == psmall_log && (B2_start == (uint64)psmall * B1 || B2_start == B2 / psmall), "Stage 2 params mismatch those captured in the .stat logfile!");
								else
									psmall = psmall_log;
								// Note we do *not* shortcut to the stage 2 GCD if the checkpoint's q >= B2: only pm1_stage2()
								// reads the stage 2 residue from the .s2 savefile, so jumping straight to the GCD from here
								// would hand it the stage 1 residue, and gcd(3^E1 (mod N),N) == 1 always, i.e. any factor
								// found by the completed stage 2 would be reported as "no factor" and the .s2 savefile
								// holding it then deleted. pm1_stage2() handles a completed-stage-2 checkpoint itself, taking
								// the same early-return-to-GCD path but with the stage 2 residue properly read in first.
								// Must reset B2_start = B1, since stage 2 code expects that to properly (re)init relocation-params:
								B2_start = B1;
							}
						}
					}	// endif( S2 restart file exists? )
				}
				// Now feed any relocation-prime value (psmall, stored in i here) to the pm1_bigstep_size() call, which resets
				// PM1_S2_NBUF to the largest S2 buffer count <= (input PM1_S2_NBUF value) which is also compatible with psmall:
				pm1_bigstep_size(&PM1_S2_NBUF, &pm1_bigstep, &pm1_stage2_mem_multiple, psmall);
				fprintf(stderr,"Using %u Stage 2 memory buffers, D = %u, M = %u, psmall = %u.\n",PM1_S2_NBUF,pm1_bigstep,pm1_stage2_mem_multiple,psmall);
				double *mult[4] = {b,c,d,e};	// Pointers to scratch storage in form of 4 residue-length subarrays
				ierr = pm1_stage2(p, pm1_bigstep, pm1_stage2_mem_multiple,
					a,mult,arrtmp,	// Pointers stage 1 residue in a[], double ** scratch storage 4-vector mult[], arrtmp
					func_mod_square, n, scrnFlag, &tdiff, gcd_str);
				// pm1_stage2() returns either a single raw ERR_INTERRUPT code (check that first, via exact match) or
				// a bitmask in which bit ierr_code is set if modmul-error type ierr_code occurred 1-or-more times
				// among the batch of stage 2 modmuls done since the last such check - so test for specific error
				// types via bit tests, not equality or (as used pre-bitmask, to work around distinct hits of the
				// same error type within one batch summing to an integer multiple of it) modulo tests:
				if(ierr == ERR_INTERRUPT) {
					// p-1 stage 2 does its own interior checkpointing (see pm1.c); on interrupt we resume
					// from the last stage-2 checkpoint, so just report and exit. The async handler only
					// recorded the signal number, so build the message here on the main thread:
					snprintf(cbuf,sizeof(cbuf),"Received quit signal (%d) in p-1 stage 2: exiting; will resume from last stage-2 checkpoint.\n",(int)MLUCAS_INTERRUPT_SIGNO);
					mlucas_fprint(cbuf,1);
					exit(1);
				} else if(ierr & (1<<ERR_ROUNDOFF)) {	// One or more modmuls hit a roundoff error - bump FFT length and restart
					i = get_nextlarger_fft_length(n);
					if(!i) {	// Top of the FFT-length table, as in the primality-test ROE handling above
						snprintf(cbuf,sizeof(cbuf),"ERROR: Roundoff error in p-1 stage 2 at FFT length %uK, the largest supported FFT length, so there is no larger length to switch to. Quitting.\n",kblocks);
						mlucas_fprint(cbuf,1);
						exit(EXIT_FAILURE);
					}
					n = i;	kblocks = (n >> 10);
					// Clear out current FFT-radix data, since get_preferred_fft_radix() expects that:
					for(i = 0; i < NRADICES; i++) { RADIX_VEC[i] = 0; }		NRADICES = 0;
					goto SETUP_FFT;
				} else if(ierr & (1<<ERR_CARRY)) {	// One or more modmuls hit a nonzero-exit-carry (residue-corruption) error
					snprintf(cbuf,STR_MAX_LEN*2,"p-1 stage 2 hit a carry error, retrying from most-recent savefile in case the issue was due to residue-data corruption.\n");
					mlucas_fprint(cbuf,1);
					goto READ_RESTART_FILE;
				} else if(ierr) {
					sprintf(cbuf,"p-1 stage 2 hit an unhandled error of type[%u] = %s! Aborting.",ierr,returnMlucasErrCode(ierr));
					ASSERT(0,cbuf);
				}
				// If gcd_str non-empty on return, it means one of the intermediate S2 GCDs turned up a factor,
				// prompting an early-return, In this case the S2 code will have reset B2 to reflect the actual interval run.
				// Otherwise do end-of-scheduled-S2 GCD - S2 residue returned in arrtmp, no need to call convert_res_FP_bytewise():
				if(strlen(gcd_str)) {
					s2_partial = TRUE;	// Clue the JSON-generating function to partial-s2-ness
				} else {
					j = (p+63+(MODULUS_TYPE == MODULUS_TYPE_FERMAT))>>6;
					i = gcd(2,p,arrtmp,0x0,j,gcd_str);	// 1st arg = stage just completed
				}
				// If factor found, gcd() will have done needed status-file-writes; unlike S1, leave B2 as-is, need it for the JSON output.
				// Write JSON output and go to next assignment:
				calendar_time = time(NULL);
				gm_time = gmtime(&calendar_time);
				if(!gm_time)	// If UTC not available for some reason, just substitute the local time:
					gm_time = localtime(&calendar_time);
				strftime(timebuffer,SIZE,"%Y-%m-%d %H:%M:%S UTC",gm_time);
				generate_JSON_report(0,p,n,0ull,NULL,timebuffer, B1,B2,gcd_str,s2_partial, g_cstr);	// g_cstr holds JSONified output
				snprintf(cbuf,sizeof(cbuf), "If using the manual results submission form at mersenne.org, paste the following JSON-formatted results line:\n%s\n",g_cstr);
				mlucas_fprint(cbuf,0);
				append_result_line(OFILE,g_cstr);
			}
		} else {
			fprintf(stderr,"User specified low-mem run mode ... no stage 2.\n");
		}
	} else {
		ASSERT(0, "Unrecognized test type!");
	}	/* endif(TEST_TYPE == TEST_TYPE_PRIMALITY) */

	/*...If successful completion, delete the secondary restart files...save the primary in case it's a prime,
	so we can re-run the last (p % ITERS_BETWEEN_CHECKPOINTS) iterations by way of quick partial verification: */
	/* v20.1: If not an assignment-to-split and just-completed test was a regular (non-stage-2-continuation) p-1
	run, rename the primary savefile add a ".s1" to the name so as to not collide with any ensuing LL/PRP test.
	***BUT:*** If our restart ended up being from the secondary q-savefile due to a missing/corrupted p-savefile,
	we want to rename *that* one to [p|f][expo].s1.
		And in fact we have a similar scenario for LL/PRP tests - we want to preserve 1 copy of final savefile
	in case we need to rerun-last-few-thousand iters for an alleged prime discovery, so fiddle logic for both cases.
	*/
	// Start with the primary savefile, loop over both, if needed
	RESTARTFILE[0] = ((MODULUS_TYPE == MODULUS_TYPE_MERSENNE) ? 'p' : 'f');
	if(TEST_TYPE == TEST_TYPE_PM1) {
		/*
		Dec 2021: If just-completed p-1 run, delete any .s2 savefile created during stage 2, in case user wants to do
		one or more stage 2 continuation runs. Using the s2 residue instead of the s1 should be OK in such cases, but
		it offers no advantage in terms of covering the s2 primes, and if the s2 residue was somehow silently corrupted,
		re-using it would kibosh subsequent stage 2 continuation runs. Safer to start with s1 residue for those:
		*/
		strcpy(g_cstr, RESTARTFILE); strcat(g_cstr, ".s2");
		if(mlucas_remove(g_cstr)) {
			snprintf(cbuf,sizeof(cbuf),"INFO: Unable to remove stage 2 savefile %s.\n",g_cstr);
			mlucas_fprint(cbuf,1);
		}
		if(!s2_continuation) {
			strcpy(g_cstr, RESTARTFILE); strcat(g_cstr, ".s1");	// g_cstr = [p|f][expo].s1
		}
	} else if(TEST_TYPE == TEST_TYPE_PRIMALITY || TEST_TYPE == TEST_TYPE_PRP) {
		strcpy(g_cstr, RESTARTFILE); g_cstr[0] = 'q';		// g_cstr = q[expo]
	}
	/* At most two passes: the primary [p|f]<expo> savefile, then the secondary q<expo>. The loop control
	must not be carried by RESTARTFILE[0], because the body legitimately rewrites it: on a good secondary
	the LL/PRP branch below sets it back to 'p'/'f' before renaming q ==> primary. If that rename fails,
	the q-file survives, ierr is still 1 from the failed primary, and RESTARTFILE[0] is no longer 'q' - so
	neither exit condition holds, the loop increment sets 'q' again, and we spin on that state forever.
	Track which pass we are on separately instead. ierr keeps its previous lifetime deliberately: it is
	ernstMain()'s return code, so resetting it per pass would change what callers see.
	If the primary was bad and the good secondary could not be renamed into its place, the secondary is the only
	good savefile left, so keep_secondary_savefile tells the cleanup after the loop not to delete it. */
	int on_secondary_savefile = 0, keep_secondary_savefile = 0;
	for(ierr = 0; ; ) {	// Start with the p-savefile, increment to q-savefile on looping
		if(restart_file_valid(RESTARTFILE, p, (uint8 *)arrtmp, (uint8 *)e_uint64_ptr)) {
			// If end of a regular (non-s2-continuation) p-1 run and primary good, rename it from [p|f][expo] ==> [p|f][expo].s1;
			// if primary missing/corrupt, rename secondary q[expo] ==> [p|f][expo].s1:
			if(TEST_TYPE == TEST_TYPE_PM1 && !s2_continuation) {
				if(mlucas_rename(RESTARTFILE, g_cstr)) {
					snprintf(cbuf,sizeof(cbuf),"ERROR: unable to rename the p-1 stage 1 savefile %s ==> %s ... any ensuing LL/PRP test will overwrite.\n",RESTARTFILE,g_cstr);
					mlucas_fprint(cbuf,1);
					keep_secondary_savefile = on_secondary_savefile;
				}
			} else if(TEST_TYPE == TEST_TYPE_PRIMALITY || TEST_TYPE == TEST_TYPE_PRP) {
				// If primary was missing/corrupt, i.e. we're on the secondary, rename secondary to primary-name
				if(RESTARTFILE[0] == 'q') {
					RESTARTFILE[0] = ((MODULUS_TYPE == MODULUS_TYPE_MERSENNE) ? 'p' : 'f');
					if(mlucas_rename(g_cstr, RESTARTFILE)) {
						snprintf(cbuf,sizeof(cbuf),"ERROR: Primary savefile missing/corrupt, but unable to rename the secondary %s ==> %s ... keeping it as %s.\n",g_cstr,RESTARTFILE,g_cstr);
						mlucas_fprint(cbuf,1);
						keep_secondary_savefile = 1;
					}
				} else if(mlucas_remove(g_cstr))	// ...otherwise delete the secondary
					fprintf(stderr, "Unable to delete secondary restart file %s.\n",g_cstr);
			}
		} else
			ierr = 1;
		// If no errors on primary, break; otherwise try the secondary, once.
		if(!ierr || on_secondary_savefile)
			break;
		on_secondary_savefile = 1;	RESTARTFILE[0] = 'q';
	}
	// If completion of LL/PRP run, or secondary was not used as a backup for p-1 stage 1 savefile rename, delete it now,
	// unless it is the only good savefile left:
	RESTARTFILE[0] = 'q';
	if(!keep_secondary_savefile && mlucas_remove(RESTARTFILE))
		fprintf(stderr, "Unable to delete secondary restart file %s\n",RESTARTFILE);

	RESTARTFILE[0] = ((MODULUS_TYPE == MODULUS_TYPE_MERSENNE) ? 'p' : 'f');
	/* v21: Likewise the LL Jacobi-check rollback checkpoints [p][expo].J and .J1: they exist only to recover the run
	that has just completed (the primary kept above covers re-running its last iterations), and left in place they
	would be two more full-size savefiles per exponent and a stale rollback target should the exponent be rerun.
	Not gated on do_jcheck, so they also go if the check was switched off partway through the run: */
	if(TEST_TYPE == TEST_TYPE_PRIMALITY && MODULUS_TYPE == MODULUS_TYPE_MERSENNE) {
		snprintf(jchk_fname,STR_MAX_LEN, "%s.J" ,RESTARTFILE);	mlucas_remove(jchk_fname);
		snprintf(jchk_fname,STR_MAX_LEN, "%s.J1",RESTARTFILE);	mlucas_remove(jchk_fname);
	}

	/*...If in non-interactive (production) mode, delete the just-completed assignment from the workfile.
	Do this by copying all the currently assigned exponents (except the first) from the workfile to a temporary file,
	then deleting the workfile and replacing it with the temp-file.
	v20: Added logic to take Primality or PRP-test assignment with p-1 still needing to to be done and split into:
		1. A Pminus1 assignment - Should this find a factor, both assignments are subsequently deleted;
		2. A Primality or PRP-test assignment with p-1 already done.
	*/
GET_NEXT_ASSIGNMENT:

	// If workfile is still open, close it:
	if(fp) { fclose(fp); fp = 0x0; }

	if(!INTERACT) {
		//*** IN THIS CASE MUST MAKE SURE CBUF,G_CSTR ONLY GET OVERWRITTEN ON ERROR ERROR, SINCE THEY CONTAIN THE SPLIT ASSIGNMENT! ***
		if(split_curr_assignment) {
			sprintf(ESTRING,"%" PRIu64,p);	// Set ESTRING here, as this bypasses the normal route for getting to GET_NEXT_ASSIGNMENT
			ASSERT(TEST_TYPE == TEST_TYPE_PM1,"GET_NEXT_ASSIGNMENT: split_curr_assignment = TRUE, but TEST_TYPE != PM1.");
		}

		fp = mlucas_fopen(WORKFILE,"r");
		if(!fp) {
			sprintf(cbuf,"ERROR: unable to open %s file for reading.\n",WORKFILE);
			ASSERT(0,cbuf);
		}
		/* Remove any WINI.TMP file that may be present: */
		mlucas_remove("WINI.TMP");
		fq = mlucas_fopen("WINI.TMP", "w");
		if(!fq) {
			sprintf(cbuf, "Unable to open WINI.TMP file for writing.\n");
			ASSERT(0,cbuf);
		}

		/* Delete or suitably modify the just-completed-assignment line of the worktodo file.
		v21: Do NOT assume the completed assignment is line 1 of the workfile - a user may have
		inserted other assignments above it while the (possibly months-long) run was in progress. Scan the
		workfile for the line matching the just-completed exponent, delete/modify only THAT line, and copy all
		other lines - comment/blank lines and unrelated (e.g. user-inserted) assignments alike - verbatim, in
		order. If no matching line is found (e.g. the user hand-edited it away mid-run), warn but do not abort:
		the result has already been written to the results file and must never be lost to a mangled workfile. */
		i = 0;	// This counter tells how many assignment lines remain in worktodo after the completed one is removed
		curr_assignment_found = FALSE;
		const int curr_line_present = curr_workline_in_workfile();	// Prefer the exact line the run was started from
		while(fgets(g_in_line, sizeof(g_in_line), fp)) {
			// v20.1.1: An eligible assignment line has an alphabetic 1st non-WS char:
			char_addr = g_in_line;	j = 0;
			while(isspace((unsigned char)g_in_line[j])) { ++j; }
			char_addr += j;
			// Preserve comment/blank lines verbatim; likewise, once the completed assignment has been found and
			// processed, preserve every subsequent line verbatim:
			if(curr_assignment_found || !isalpha((unsigned char)g_in_line[j])) {
				fputs(g_in_line, fq);	++i;
				continue;
			}
			// Match the exponent field of this assignment (for F[m], that is m or, in KBNC format, 2^m) - not a substring
			// of the line, which could just as well be part of an assignment ID or of a longer exponent. A line which does
			// not match is an unrelated (e.g. user-inserted) assignment - preserve it - and so is one of a different kind (PRP, LL,
			// p-1) for the same exponent. When the just-completed run is the p-1 half of a PRP or LL assignment being split in
			// two (split_curr_assignment), the line to find is still the PRP or LL one, whose edited copy is in g_cstr:
			if(!workline_is_completed_assignment(g_in_line, split_curr_assignment ? workline_test_type(g_cstr) : (int)TEST_TYPE, curr_line_present)) {
				fputs(g_in_line, fq);	++i;
				continue;
			}
			// This is the just-completed assignment:
			curr_assignment_found = TRUE;
			/* If we just finished the TF or p-1 preprocessing step of an LL or PRP test,
			update the current-assignment line to reflect that and write it out: */
			if(strstr(g_in_line, "PRP") || strstr(g_in_line, "Test") || strstr(g_in_line, "DoubleCheck")) {
			#if INCLUDE_TF
				if(TEST_TYPE == TEST_TYPE_TF) {
					/* Factor depth assumed to follow the first comma in g_in_line: */
					char_addr = strstr(char_addr, ",");
					ASSERT(char_addr != 0x0,"Null char_addr");
					sprintf(++char_addr, "%u", TF_BITS);
					fputs(g_in_line, fq);	++i;
				}
			#endif
				// This imples TEST_TYPE == TEST_TYPE_PM1; note that this flag gets cleared on cycling back to RANGE_BEG:
				if(split_curr_assignment) {
					/*0/1 flag indicating whether P-1 has been done assumed to follow second comma in g_in_line: */
					fputs(cbuf, fq);	++i;	// The Pminus1 assignment
					fputs(g_cstr, fq);	++i;	// The PRP or LL assignment, with trailing 0 indicating p-1 done (true by time we get to it)
				}
			} else if(stristr(g_in_line, "pminus1")) {
				// If current p-1 assignment found a factor and resulted from splitting of a PRP/LL assignment -
				// note that split_curr_assignment == TRUE only at time of the initial splitting - delete them both:
				ASSERT(TEST_TYPE == TEST_TYPE_PM1,"GET_NEXT_ASSIGNMENT: current assignment is Pminus1=, but TEST_TYPE != PM1.");
				if(strlen(gcd_str) != 0) {	// Found a factor?
					char_addr = strstr(g_in_line, "=");	ASSERT(char_addr != 0x0,"Malformed assignment!");
					char_addr++;
					if(is_hex_string(char_addr, 32)) {
						strncpy(aid,char_addr,32);
					} else if(STREQN_NOCASE(char_addr,"n/a",3)) {
						strncpy(aid,char_addr, 3);
					} else {
						snprintf(cbuf,sizeof(cbuf),"INFO: Assignment \"%s\" lacks a valid assignment ID ... proceeding anyway.\n",g_in_line);
						mlucas_fprint(cbuf,1);
						aid[0] = '\0';	// This guarantees that the strstr(g_in_line,aid) part of on the next-assignment search below succeeds.
					}
					// If next assignment exists, is an LL/PRP, and has same exponent and AID, delete it (by doing nothing), otherwise
					// copy it to the fq-file. We use both the AID and binary exponent here, since the former could be some made-up
					// value (e.g. all-0s) and the latter has a nonzero chance of appearing in the AID of an unrelated next-assignment:
					g_in_line[0] = '\0';	// Careful here - if next fgets(g_in_line) fails, are left with old g_in_line, must zero it first.
					if(fgets(g_in_line, sizeof(g_in_line), fp)) {
						if( (strstr(g_in_line, "PRP") || strstr(g_in_line, "Test") || strstr(g_in_line, "DoubleCheck"))
						 && strstr(g_in_line,ESTRING) && strstr(g_in_line,aid) )
						{
							/* Lose the assignment (by way of no-op) */
						} else {
							fputs(g_in_line, fq);	++i;	// Copy PRP/LL assignment
						}
					}
				}
			}
			/* Otherwise lose the current line (by way of no-op) */
		}
		if(!curr_assignment_found) {
			snprintf(cbuf,sizeof(cbuf), "WARNING: Just-completed exponent %s not found in %s file (edited away mid-run?) - result has been saved; leaving remaining workfile entries intact.\n", ESTRING, WORKFILE);
			mlucas_fprint(cbuf,1);
		}
		fclose(fp); fp = 0x0;
		fclose(fq); fq = 0x0;

		/* Now blow away the old worktodo file and rename WINI.TMP ==> worktodo.txt...	*/
		// v21: A single atomic rename replaces the former remove()-then-rename() pair, which on POSIX left a
		// window in which the worktodo file did not exist at all - a crash there lost the entire assignment
		// list. mlucas_rename() also supplies the MLUCAS_PATH prefix which the bare rename() omitted (both files
		// having been *created* through mlucas_fopen(), which prefixes) and the replace-existing semantics which
		// the Windows CRT rename() lacks - the very reason the remove() was there in the first place:
		if(mlucas_rename("WINI.TMP", WORKFILE))
		{
			sprintf(cbuf,"ERROR: unable to rename WINI.TMP file ==> %s ... attempting line-by-line copy instead.\n",WORKFILE);
			fprintf(stderr,"%s",cbuf);

			/* If attempting to simply rename the TMP file fails, do it the hard way: */
			fp = mlucas_fopen(WORKFILE,"w");
			if(!fp) {
				sprintf(cbuf,"ERROR: unable to open %s file for writing.\n", WORKFILE);
				ASSERT(0,cbuf);
			}

			fq = mlucas_fopen("WINI.TMP", "r");
			if(!fq) {
				sprintf(cbuf,"Unable to open WINI.TMP file for reading.\n");
				ASSERT(0,cbuf);
			}
			while(fgets(g_in_line, sizeof(g_in_line), fq)) {
				fputs(g_in_line, fp);
			}
			fclose(fp); fp = 0x0;
			fclose(fq); fq = 0x0;

			/*...Then remove the WINI.TMP file:	*/

			mlucas_remove("WINI.TMP");
		}
		/* if one or more exponents left in rangefile, go back for more; otherwise exit. */
		if (i > 0) {
			// Reset any globals which are optionally user-forced here; e.g. PM1_S2_NBUF can be user or auto-set,
			// no easy way to determine which it was, so only respect for first p-1 stage 2 done since program start:
			PM1_S2_NBUF = 0;
			goto RANGE_BEG;   /* CYCLE RANGE */
		} else
			exit(EXIT_SUCCESS);
	}

	/* If it was an interactive run, return: */
	return(ierr);
}

/***************/

/* Do some basic self-tests: */
void 	Mlucas_init(void)
{
	uint32 i,j,n;

	host_init();

	/* Set approved test types in ASSIGNMENT_TYPE_MATRIX matrix: */
	for(i = 0; i < MODULUS_TYPE_DIM; i++)
	{
		for(j = 0; j < TEST_TYPE_DIM; j++)
		{
			ASSIGNMENT_TYPE_MATRIX[i][j] = 0;
		}
	}
#if INCLUDE_TF
	/* TF currently only supported for Mersennes: */
	ASSIGNMENT_TYPE_MATRIX[MODULUS_TYPE_MERSENNE   ][TEST_TYPE_TF] = TRUE;
#endif
	ASSIGNMENT_TYPE_MATRIX[MODULUS_TYPE_MERSENNE   ][TEST_TYPE_PRIMALITY     ] = TRUE;
	ASSIGNMENT_TYPE_MATRIX[MODULUS_TYPE_FERMAT     ][TEST_TYPE_PRIMALITY     ] = TRUE;

	/* Simple self-tester for get_fft_radices(): */
	fprintf(stderr, "INFO: testing FFT radix tables...\n");
	test_fft_radixtables();

	/* Set min. exponent (in terms of power of 2) that can be tested: */
	/* Check that the purported min. FFT length is actually supported: */
	ASSERT(get_fft_radices(MIN_FFT_LENGTH_IN_K, 0, 0x0, 0x0, 0) == 0,"Require get_fft_radices(MIN_FFT_LENGTH_IN_K, 0) == 0");
	n = (MIN_FFT_LENGTH_IN_K << 10);
	/* Make sure N didn't overflow */
	ASSERT((n >> 10) == MIN_FFT_LENGTH_IN_K,"Require (n >> 10) == MIN_FFT_LENGTH_IN_K");
	PMIN = 2*n;	/* 2 bits per input is about the smallest we can test without getting nonzero-carry errors */

	/* Set max. exponent (in terms of power of 2) that can be tested: */
	/* Check that the purported max. FFT length is actually supported: */
	ASSERT(get_fft_radices(MAX_FFT_LENGTH_IN_K, 0, 0x0, 0x0, 0) == 0,"Require get_fft_radices(MAX_FFT_LENGTH_IN_K, 0) == 0");
	n = (MAX_FFT_LENGTH_IN_K << 10);
	/* Make sure N didn't overflow */
	ASSERT((n >> 10) == MAX_FFT_LENGTH_IN_K,"Require (n >> 10) == MAX_FFT_LENGTH_IN_K");
	PMAX = 1.05*given_N_get_maxP(n);	// Allow same wiggle room here as in ernstMain

	ASSERT(PMAX > PMIN,"Require PMAX > PMIN");

#if INCLUDE_TF
	/* Simple self-tester for sieve factoring routines: */
	fprintf(stderr, "INFO: testing trial-factoring routines...\n");
	if(test_fac() != 0)
	{
		sprintf(cbuf, "Mlucas_init : Trial-factoring self-test failed.\n");
		fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf);
	}
#endif
#if 0	// v20: Use GMP GCD, own-rolled O(n*(log n)^2) one simply not in the cards.
	/* Simple self-tester for GCD routines in gcd_lehmer.c: */
	fprintf(stderr, "INFO: testing GCD routines...\n");
	if(test_gcd() != 0)
	{
		sprintf(cbuf, "Mlucas_init : GCD test failed.\n");
		fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf);
	}
#endif
}

/********************/

/* Needed to support circularly-shifted residues - given a bitshift value, finds the padded-array
index of the word containing the given bit and computes the corresponding carry-in (which will be either
the initial seed at start of the run for LL and PRP tests, or the -2 added to the convolution-
based mod-squaring output on each ensuing LL iteration) needing to be injected into said word
at the appropriate within-word bit offset.

If first_entry == TRUE, inits the BIGWORD_BITMAP and BIGWORD_NBITS arrays and directly injects
the carry into the residue array a[], a valid pointer to which is assumed to be supplied in the arglist.
In this case we have cy_in != 0, and the shifted carry-in is stored as a plain integer, cy_in * 2^(bit offset),
NOT forward-weighted: [mers|fermat]_mod_square() forward-weights (and for Fermat-mod, acyclic-twists)
the whole residue array on entry, as it does for a fully-populated residue read from a savefile.
(Pre-weighting the seed word here and having the mod_square routines skip their weighting when
a[1] == 0 does not work: a[1] is the *padded, SIMD-permuted* array index 1, which for some shift
values is the very word holding the pre-weighted seed, which then got weighted twice.)

If first_entry == FALSE, uses the previously-inited BIGWORD_BITMAP and BIGWORD_NBITS arrays and
does a fast lookup based on those. In this case whether the carry is injected into the residue array
is up to the caller. Most commonly these subsequent calls will be made from one of the DFT/carry functions,
in which case we do not have time for a leisurely initial-residue-array-forward-weighting as on the initial
iteration, and thus the caller should set cy_in = 0.0. Rather, the carry routine is expected to take the
index+shift data and use them to inject the carry into the carry-macro call sequence in appropriate fashion,
e.g. by on-the-fly computing the corresponding forward DWT weight for the array element into which the carry
is injected, multiplying cy_in*(n/2)*wt_fwd to match the scaling of convolution outputs prior to the carry-
macro step, adding that scaled carry to the appropriated convolution output and then doing the carry-macro
step as usual.

OTOH during e.g. self-tests we will also be calling this function at run-start for each of the various
sets of FFT radices being tried at a given FFT length, in which case first_entry = false but we still
want to init a single main-array element based on the properly shifted initial LL residue. In this case
we have cy_in != 0, and we use the fast lookup scheme and store the (unweighted) shifted carry-in as above.

Return value:
o High 7 bytes store *unpadded* index of double-array word containing the bit of the specified shift;
o Low byte stores bit-within-that-double-array word of the specified shift.
*/
uint64 	shift_word(double a[], int n, const uint64 p, const uint64 shift, const double cy_in)
{
	static int first_entry=TRUE, nsave = 0;
	static uint64 psave = 0ull;
	static double bits_per_word = 0.0;
	int pow2_fft,bimodn,curr_bit64,curr_wd64,w64,curr_wd_bits,mod64,findex,i,j,j1,j2;
	static uint32 bw = 0,sw = 0,bits[2];
	uint32 ii;	// Aug 2021: ii needs to be unsigned for the (shift < ii) compare when shift >= 2^31
	double cy;
	uint64 nbits, itmp64;
	 int64 retval = -1;	// Make this signed to ease "not yet set?" check
#ifdef USE_FGT61
	ASSERT(0,"shift_word() needs to be modified to support FGT!");
#endif
	if(n != nsave || p != psave) {
		first_entry = TRUE;	for(j = 0; j < (n>>6); j++) { BIGWORD_BITMAP[j] = 0ull; }	// Need to clear bitmap in case of multi-FFT-length run
		bw = p%n; sw = n-bw;
		/* If Fermat number, make sure exponent a power of 2: */
		if(MODULUS_TYPE == MODULUS_TYPE_FERMAT) {
			ASSERT(TRANSFORM_TYPE == RIGHT_ANGLE,"Require TRANSFORM_TYPE == RIGHT_ANGLE");
			findex = trailz64(p);
			ASSERT((p >> findex) == 1,"Require (p >> findex) == 1");
		}
		else
			ASSERT(TRANSFORM_TYPE == REAL_WRAPPER,"Require TRANSFORM_TYPE == REAL_WRAPPER");

		/* Vector length a power of 2? */
		pow2_fft = (n >> trailz32(n)) == 1;

		bits[0] = p/n;
		if(MODULUS_TYPE == MODULUS_TYPE_FERMAT && pow2_fft == TRUE)
			bits[1] =     bits[0];
		else
			bits[1] = 1 + bits[0];
	}
	// May 2018: Check that BIGWORD_BITMAP and BIGWORD_NBITS arrays have been alloc'ed and use fast lookup based on those.
	// Timing loop on my Core2 macbook indicates this fast-lookup needs ~160 cycles @1Mdouble FFT, not horrible but slower
	// than I'd like, likely due to cache impacts of doing random-word lookups in the resulting 128kB and 64kB BIGWORD* arrays.
	if(!first_entry) {
	//	ASSERT(BIGWORD_BITMAP != 0x0 && BIGWORD_NBITS != 0x0, "BIGWORD_BITMAP and BIGWORD_NBITS arrays not alloc'ed!");
		// Compute the index of the word containing bit [shift] exactly. Word j holds bits [ceil(j*p/n), ceil((j+1)*p/n)),
		// so the word holding bit [shift] is the largest j with j*p <= shift*n, i.e. j = floor(shift*n/p). Both factors are
		// < 2^32 (shift < p, and shifts are disabled for p+63 > 2^32; n is an int), so the product cannot overflow.
		// This used to be a double-precision estimate j = shift*words_per_bit followed by +-1-word correction loops.
		// Once p*n is large enough for double rounding to matter (p ~ 1e9 at 57344K and 114688K) the estimate comes out
		// one word low for a few shifts per exponent, and the correction loops then mis-stepped both j and the bit offset,
		// giving a wrong LL residue. The exact quotient makes the correction unnecessary:
		itmp64 = shift*(uint64)n;	j = (int)(itmp64/p);	w64 = j>>6; mod64 = j&63;
		// Then exactly compute the bitcount at the resulting word, by adding the BIGWORD_NBITS-array-stored exact
		// total bitcount at the next-lower index-multiple-of-64 to the number of bits in the next (mod64) words,
		// not including the current word, hence (64-mod64) rather than (63-mod64) as the BIGWORD_BITMAP[w64] shift count.
		itmp64 = BIGWORD_BITMAP[w64];	i = (int)bits_per_word;
		ii = BIGWORD_NBITS[w64] + i*mod64 + (mod64 ? popcount64( itmp64<<(64-mod64) ) : 0);
		curr_wd_bits = i + ( (int64)(itmp64<<(63-mod64)) < 0 );
		// The tables were built word by word in the first_entry pass from the same bigword/littleword pattern the carry
		// routines use, so bit [shift] must lie inside word j as they describe it; treat a disagreement as fatal:
		ASSERT(ii <= shift && shift < ii + (uint32)curr_wd_bits, "shift_word(): BIGWORD tables disagree with the computed word index!");
		// Must account for the right-angle-transform data layout here:
		if(TRANSFORM_TYPE == RIGHT_ANGLE) {
			j <<= 1;
			if(j >= n) {
				j -= n; i = 1;
			} else {
				i = 0;
			}
		}
	#ifdef USE_AVX512
		j1 = (j & mask03) + br16[j&15];
	#elif defined(USE_AVX)
		j1 = (j & mask02) + br8[j&7];
	#elif defined(USE_SSE2)
		j1 = (j & mask01) + br4[j&3];
	#else
		j1 = j;
	#endif
		j1 = j1 + ( (j1>> DAT_BITS) << PAD_BITS );	/* padded-array fetch index is here */
		// Carry-in needs to be properly left-shifted w.r.to the residue word into which it goes;
		// don't attempt to propagate any carry which would result from a proper base-normalization of the shifted carryin.
		// Store it unweighted - the forward DWT weighting (and the Fermat-mod acyclic twist) is done in the mod_square routines:
		if(cy_in) {
			if(TRANSFORM_TYPE == REAL_WRAPPER) {
				a[j1] = cy_in * (double)(1ull << (shift - ii));
			} else {	// Real part (i = 0) of complex datum j/2 is at a[j1], imaginary part (i = 1) at a[j1 + RE_IM_STRIDE]:
				a[j1 + i*RE_IM_STRIDE] = cy_in * (double)(1ull << (shift - ii));
			}
		}
		retval = ((uint64)j<<8) + (shift - ii);
		goto DONE;
	}

	first_entry = FALSE;
	psave = p; nsave = n; bits_per_word = (double)p/n;
	ASSERT(MODULUS_TYPE,"MODULUS_TYPE not set!");
	ASSERT(MODULUS_TYPE <= MODULUS_TYPE_MAX,"MODULUS_TYPE out of range!");
	ASSERT(TRANSFORM_TYPE,"TRANSFORM_TYPE not set!");
	ASSERT(TRANSFORM_TYPE <= TRANSFORM_TYPE_MAX,"TRANSFORM_TYPE out of range!");
	ASSERT(p > shift,"Specified shift count out of range!");

	nbits = 0;	/* Total bits accumulated so far in the residue words processed	*/

	if(TRANSFORM_TYPE == REAL_WRAPPER)
	{
		bimodn = 0;
		ii = 0;		/* Index storing whether current word is a bigword (ii = 1) or a littleword (ii = 0). */
		/* If bw > 0 (i.e. n does not divide p), lowest-order digit always a bigword:	*/
		if(bw > 0)
			ii = 1;
		curr_wd64 = -1; curr_bit64 = 0;
		for(j = 0; j < n; j++)
		{
			// Every 64th word create an entry in how-many-residue-bits-in-all-elts-below-this-one array, incr curr_wd64 and reset curr_bit64:
			if(!(curr_bit64 & 63)) {
				BIGWORD_NBITS[++curr_wd64] = nbits;
				curr_bit64 = 0;
			}
			nbits += bits[ii];
			BIGWORD_BITMAP[curr_wd64] |= ((uint64)ii) << curr_bit64++;
			// Inject the carry-in and set the return value:
			if(nbits > shift) {
				if(retval < 0) {	// retval has not yet been set
					curr_wd_bits = shift - (nbits - bits[ii]);	retval = ((uint64)j<<8) + curr_wd_bits;
					cy = cy_in;
				//	printf("Hit target bit %" PRIu64 " in a[%u] (=> BIGWORD_BITMAP[%u]), bit %u of <0:%u>, bitmap-word bit = %u\n",shift,j,curr_wd64,curr_wd_bits,bits[ii]-1,curr_bit64-1);	ASSERT(curr_wd_bits <= bits[ii]-1,"GAH!");
				}
			#ifdef USE_AVX512
				j1 = (j & mask03) + br16[j&15];
			#elif defined(USE_AVX)
				j1 = (j & mask02) + br8[j&7];
			#elif defined(USE_SSE2)
				j1 = (j & mask01) + br4[j&3];
			#else
				j1 = j;
			#endif
				j1 = j1 + ( (j1>> DAT_BITS) << PAD_BITS );	/* padded-array fetch index is here */
				// Carry-in needs to be properly left-shifted w.r.to the residue word into which it goes;
				// don't attempt to propagate any carry which would result from a proper base-normalization of the shifted carryin.
				// Store it unweighted - mers_mod_square() does the forward DWT weighting:
				if(cy) {
					a[j1] = cy * (double)(1ull << (shift - (nbits - bits[ii])));
					cy = 0.0;
				}
			}
			bimodn += bw;
			if(bimodn >= n) bimodn -= n;
			ii = (uint32)(sw - bimodn) >> 31;
		}
	}
	else
	{
		ASSERT(TRANSFORM_TYPE == RIGHT_ANGLE, "Invalid or uninited TRANSFORM_TYPE!");
		curr_wd64 = -1; curr_bit64 = 0;
	  for(i = 0; i < 2; i++)	// Two stride-2 loops to cover even and odd-indexed array elements, respectively:
	  {
		bimodn = n;
		for(j = 0; j < n; j += 2)
		{
			ii = (bimodn > sw);					/*       i = 1 if a bigword,   0 if a smallword */
			bimodn -= sw;						/* result >= 0 if a bigword, < 0 if a smallword */
			bimodn += ( ((int)ii-1) & n);		/*       add 0 if a bigword,   N if a smallword */
			// Every 64th word create an entry in how-many-residue-bits-in-all-elts-below-this-one array, incr curr_wd64 and reset curr_bit64:
			if(!(curr_bit64 & 63)) {
				BIGWORD_NBITS[++curr_wd64] = nbits;
				curr_bit64 = 0;
			}
			nbits += bits[ii];
			BIGWORD_BITMAP[curr_wd64] |= ((uint64)ii) << curr_bit64++;
			// Inject the carry-in and set the return value:
			if(nbits > shift) {
				if(retval < 0) {	// retval has not yet been set
					curr_wd_bits = shift - (nbits - bits[ii]);	retval = ((uint64)j<<8) + curr_wd_bits;
					cy = cy_in;
				//	printf("Hit target bit %" PRIu64 " in a[%u] (=> BIGWORD_BITMAP[%u]), bit %u of <0:%u>, bitmap-word bit = %u\n",shift,j,curr_wd64,curr_wd_bits,bits[ii]-1,curr_bit64-1);	ASSERT(curr_wd_bits <= bits[ii]-1,"GAH!");
				}
			#ifdef USE_AVX512
				j1 = (j & mask03) + br16[j&15];
			#elif defined(USE_AVX)
				j1 = (j & mask02) + br8[j&7];
			#elif defined(USE_SSE2)
				j1 = (j & mask01) + br4[j&3];
			#else
				j1 = j;
			#endif
				j1 = j1 + ( (j1>> DAT_BITS) << PAD_BITS );	/* padded-array fetch index is here */
				j2 = j1 + RE_IM_STRIDE;
				// Carry-in needs to be properly left-shifted w.r.to the residue word into which it goes;
				// don't attempt to propagate any carry which would result from a proper base-normalization of the shifted carryin.
				// Store it unweighted and untwisted - fermat_mod_square() does the forward DWT weighting and acyclic twist:
				if(cy) {	// Real part (i = 0) of complex datum j/2 is at a[j1], imaginary part (i = 1) at a[j2]:
					cy *= (double)(1ull << (shift - (nbits - bits[ii])));
					if(!i)
						a[j1] = cy;
					else
						a[j2] = cy;
				//	printf("shift_word(): set a[%u] = %20.12f, a[%u] = %20.12f\n",j1,a[j1],j2,a[j2]);
					cy = 0.0;
				}
			}
		}
	  }
	}
DONE:
	return retval;
}

/*
Suyama cofactor-PRP test for Fermat/Mersenne modulus N, using base-3 PRP-test to illustrate:
	Let P = 3^[(N-1)/2] (mod N) be the base-3 Euler (Pepin-test) residue for N;
	Let F = product of known small-prime factors of N, C the corresponding cofactor, i.e. N = F*C;
	Let A = 3^(N-1) = P^2 (mod N) be the base-3 Fermat-PRP residue for N;
	Let B = 3^(F-1) (mod N).
Then C is composite if R := (A - B) (mod C) = 0; otherwise if R = 0, C is a Fermat probable prime to base 3^F.
Proof: We compute A - B = 3^(F*C-1) - 3^(F-1) = 3^(F-1) * [ 3^(F*(C-1)-1) - 1 ] (mod N) and then reduce (mod C).
Then we note that R == (A - B) == 0 (mod C)
	iff 3^(F*(C-1)-1) == 1 (mod C), which is just a base-3 Fermat-PRP test to base 3^F. QED
Alternatively, we can get rid of some of the (-1)s by multiplying by the base:
	C is a PRP iff A' - B' := 3^(F*C) - 3^F == 0 (mod C), i.e. if R' := 3^(F*C) - 3^F == 0 (mod N) is divisible bY C.
Example: N = M(109) = 2^109-1 = 745988807.870035986098720987332873; let F = 745988807. Then
	A = 3^(N-1) ==  91603550890398533251179409971537 (mod N)
	B = 3^(F-1) == 610082383855388688949555345767473 (mod N), and we verify that (A - B) == 0 (mod C), thus C is a PRP.
Similarly, if we let A' = 3^N == 3.A (mod N) and B' = 3^F == 3.B (mod N), that also satisfies (A' - B') == 0 (mod C).
*/
uint32 Suyama_CF_PRP(uint64 p, uint64 *Res64, uint32 nfac, double a[], double b[], uint64 ci[], uint32 nsq,
	int	(*func_mod_square)(double [], int [], int, int, int, uint64, uint64, int, double *, int, double *),
	int n, int scrnFlag, double *tdiff, char *const gcd_str)
{
	uint64 *ai = (uint64 *)a, *bi = (uint64 *)b;	// Handy 'precast' pointers
	uint32 i,j,k, isprime, ierr = 0, ilo, ihi, fbits,lenf;
	uint32 kblocks = n>>10, npad = n + ( (n >> DAT_BITS) << PAD_BITS );	// npad = length of padded data array
	uint64 itmp64, Res35m1, Res36m1;	// Res64 from original PRP passed in via pointer; these are locally-def'd
	cbuf[0] = '\0';
	snprintf(cbuf,sizeof(cbuf),"Suyama-PRP on cofactors of %s: using FFT length %uK = %u 8-byte floats.\n",PSTRING,kblocks,n);//	strcat(cbuf,g_cstr);
	// sprintf(g_cstr, " this gives an average %20.15f bits per digit\n",1.0*p/n);	strcat(cbuf,g_cstr);
	mlucas_fprint(cbuf,1);
	// Pepin-test output = P, vs Mersenne-PRP (type 1) residue = A; thus only need an initial mod-squaring for:
	// the former. Compute Fermat-PRP residue [A] from Euler-PRP (= Pepin-test) residue via a single mod-squaring:
	if(MODULUS_TYPE == MODULUS_TYPE_FERMAT) {
		/* Two entry paths reach here holding different residues, and they differ by exactly one squaring:
		   o A Pepin test (worktodo "Fermat,Test=m") runs p-1 mod-squarings and leaves the Euler-PRP
		     residue 3^((N-1)/2); Suyama wants (A) = 3^(N-1), so square once more.
		   o A Fermat-mod PRP-CF assignment ("PRP=N/A,1,2,2^m,+1,...", the syntax docs/Fermat-testing.md
		     documents for this test) runs p of them and already holds (A). Squaring again would give
		     3^(2*(N-1)) and a meaningless cofactor verdict.
		Prior to v21 this branch asserted the Pepin count and squared unconditionally. The assertion was
		also testing the wrong quantity - it was handed ilo, the start of the final checkpoint interval,
		rather than the completed-squaring count - so it fired on every run of either kind. */
		if(nsq == (uint32)p-1) {
			snprintf(cbuf,sizeof(cbuf),"Doing one mod-%s squaring of iteration-%u residue [Res64 = %016" PRIX64 "] to get Fermat-PRP residue\n",PSTRING,nsq,*Res64);
			mlucas_fprint(cbuf,1);
			ilo = 0;	ihi = ilo+1;	// Residue is for a complete Pepin test, so reset iteration counter
			BASE_MULTIPLIER_BITS[0] = 0ull;
/*A*/		ierr = func_mod_square(a, (int*)ci, n, ilo,ihi, 0ull, p, scrnFlag, tdiff, TRUE, 0x0);
			convert_res_FP_bytewise(a, (uint8 *)ci, n, p, Res64, &Res35m1, &Res36m1);	// Overwrite passed-in Pepin-Res64 with Fermat-PRP one
			snprintf(cbuf,sizeof(cbuf),"MaxErr = %10.9f\n",MME); mlucas_fprint(cbuf,1);
		} else if(nsq == (uint32)p) {
			// Already the Fermat-PRP residue, so *Res64 needs no update; only the Selfridge-Hurwitz
			// companions are unset here, and the report below prints them. res_SH() wants the mi64
			// limb-count of the packed-bit residue in ci[], ceiling(p/64) - not the FFT length n:
			res_SH(ci,(p+63)>>6,&itmp64,&Res35m1,&Res36m1);
		} else {
			snprintf(cbuf,sizeof(cbuf),"Fermat-mod cofactor-PRP test needs a residue from a complete Pepin (%" PRIu64 " squarings) or PRP (%" PRIu64 ") run; got %u.\n",p-1,p,nsq);
			mlucas_fprint(cbuf,0); ASSERT(0,cbuf);
		}
	} else if (MODULUS_TYPE == MODULUS_TYPE_MERSENNE) {	// Mersenne PRP-CF doesn't have the Res35m1 or Res36m1 values passed in,
		// so we refresh these; see https://github.com/primesearch/Mlucas/issues/27 . res_SH() wants the
		// mi64 limb-count of the packed-bit residue in ci[], i.e. ceiling(p/64) - NOT the FFT length n,
		// which counts doubles and is ~3.5x larger. Passing n here ran mi64_div_by_scalar64() off the end
		// of the ci[] (= arrtmp[]) allocation, giving nondeterministic Res35m1/Res36m1 for residue (A):
		res_SH(ci,(p+63)>>6,&itmp64,&Res35m1,&Res36m1);
	} else {
		// Initialize to invalid value to prevent warnings.
		Res35m1 = UINT64_MAX;
		Res36m1 = UINT64_MAX;
	}
	if(ierr) {
		snprintf(cbuf,sizeof(cbuf),"Error of type[%u] = %s in mod-squaring ... aborting\n",ierr,returnMlucasErrCode(ierr));
		mlucas_fprint(cbuf,0); ASSERT(0,cbuf);
	}
	sprintf(cbuf, "Fermat-PRP residue (A)     = %#016" PRIX64 ",%11" PRIu64 ",%11" PRIu64 "\n",*Res64,Res35m1,Res36m1);
	mlucas_fprint(cbuf,1);
	j = (p+63)>>6;	// j = uint64 vector length; Omit leading '1' bit in Fermat case since PRP-residue only has that set if a Fermat prime
	mi64_set_eq(ai,ci,j);	// Copy packed-bit result back into low ceiling(p/64) bytes of A-vec (treated as a uint64 array)
	// Compute "prime-factor product residue" [B] from Euler-PRP (= Pepin-test) residue ... first init bitwise mul-by-base array = F, i.e. storing product of known small-prime factors:
	if(!nfac) {
		sprintf(cbuf, "Cofactor-PRP test requires one or more known factors!");
		mlucas_fprint(cbuf,0); ASSERT(0, cbuf);
	}
	BASE_MULTIPLIER_BITS[0] = 1ull;	lenf = 1;
	// Multiply each known-factor with current partial product of factors.
	// Use BASE_MULTIPLIER_BITS to store factor product here, but need curr_fac[] for intermediate partial products:
	// curr_fac[] must hold the full product of the known factors: KNOWN_FACTORS[] is dimensioned for at most
	// 10 factors of at most 4 limbs each, so that product needs up to 40 limbs, not 20. (curr_fac[] is also
	// reused further down to hold the (A - B)/C quotient, which is < F and thus also fits in 40 limbs.)
	const uint32 nlimb_kf = sizeof(KNOWN_FACTORS)/sizeof(KNOWN_FACTORS[0]);	// = 40
	uint64 curr_fac[sizeof(KNOWN_FACTORS)/sizeof(KNOWN_FACTORS[0])];
	// The i < nlimb_kf clause is needed because KNOWN_FACTORS[] has exactly nlimb_kf elts and thus no
	// 0-sentinel past the last one: with all 10 factor-slots filled, the old loop read KNOWN_FACTORS[40]:
	for(i = 0; i < nlimb_kf && KNOWN_FACTORS[i] != 0ull; i += 4) {
		k = mi64_getlen(KNOWN_FACTORS+i,4);	// k = number of nonzero limbs in curr_fac (alloc 4 limbs per in KNOWN_FACTORS[])
		// mi64_mul_vector writes (lenf + k) limbs of curr_fac[], so bounds-check the write *before* it happens:
		ASSERT(lenf+k <= nlimb_kf, "Product of known-factors too large to fit into curr_fac[]!");
		// Multiply factor into current partial product of factors; use curr_fac[] array to store product to work around none-of-3-input-pointers-may-coincide restriction in mi64_mul_vector:
		mi64_mul_vector(BASE_MULTIPLIER_BITS,lenf, KNOWN_FACTORS+i,k, curr_fac,&lenf);
		mi64_set_eq(BASE_MULTIPLIER_BITS,curr_fac,lenf);
	}
	ASSERT((i>>2) == nfac, "Number of known-factors mismatch!");
	ASSERT(lenf <= nlimb_kf, "Product of known-factors too large to fit into curr_fac[]!");
	for(i = 0; i < lenf; i++) { curr_fac[i] = 0ull; }	// Re-zero the elts of curr_fac[] used as tmps in above loop
	fbits = (lenf<<6) - mi64_leadz(BASE_MULTIPLIER_BITS, lenf);
	// Now that have F stored in BASE_MULTIPLIER_BITS array, do powmod to get B = base^(F-1) (mod N):
	BASE_MULTIPLIER_BITS[0] -= 1ull;	// F-1; no chance of a borrow here
	for(i = 0; i < npad; i++) { b[i] = 0; }	// Zero the elements of the floating-point array b[]
	/****** Note: For Fermat *cofactor* PRP check the base is 3, but PRP_BASE may still hold the special value 2 it has for
	residue-shift purposes in Pepin test mode: a PRP-CF run restarted from an interim Pepin savefile adopts that file's base,
	and must keep it through the squaring phase, since the carry step multiplies by PRP_BASE wherever the random-shift bits
	are set. The modpow below uses PRP_BASE as both the seed and that carry multiplier, so set it here. (With 2 we would
	compute 2^(F-1), which is identically 1: 2 has order 2^(m+1) mod Fm, and every factor of Fm is 1 mod 2^(m+2).) ******/
	if(MODULUS_TYPE == MODULUS_TYPE_FERMAT) PRP_BASE = 3;
	b[0] = PRP_BASE;	ASSERT(PRP_BASE < (1 << (uint32)ceil(1.0*p/n)), "PRP_BASE out of range!");
	ilo = 0;	ihi = fbits-1;	// LR modpow; init b[0] = PRP_BASE takes cares of leftmots bit
	RES_SHIFT = 0ull;	// Zero the residue-shift so as to not have to play games with where-to-inject-the-initial-seed
	mi64_brev(BASE_MULTIPLIER_BITS,ihi);	// bit-reverse low [ihi] bits of BASE_MULTIPLIER_BITS:
	// v21: update_shift = FALSE here, not TRUE. This is a fresh modpow chain on a deliberately-unshifted
	// residue (see the line above); for a Fermat modulus the shift update is "shift = 2*shift + randbit",
	// so asking for it drives RES_SHIFT off zero on the very first iteration - which contradicts the zeroing
	// and, for any leading radix < 16, is rejected outright by the carry routines (ERR_ASSERT):
/*B*/	ierr = func_mod_square(b, (int*)ci, n, ilo,ihi, 0ull, p, scrnFlag, tdiff, FALSE, 0x0);
	if(ierr) {
		snprintf(cbuf,sizeof(cbuf),"Error of type[%u] = %s on iteration %u of mod-squaring chain ... aborting\n",ierr,returnMlucasErrCode(ierr),ROE_ITER);
		mlucas_fprint(cbuf,0); ASSERT(0,cbuf);
	}
	sprintf(cbuf,"Processed %u bits in binary modpow; MaxErr = %10.9f\n",ihi,MME);
	convert_res_FP_bytewise(b, (uint8 *)ci, n, p, &itmp64, &Res35m1, &Res36m1);	// Res64 reserved for Fermat-PRP result; use itmp64 here
	sprintf(g_cstr, "%u^(F-1) residue (B)        = %#016" PRIX64 ",%11" PRIu64 ",%11" PRIu64 "\n",PRP_BASE,itmp64,Res35m1,Res36m1);
	strcat(cbuf,g_cstr);	mlucas_fprint(cbuf,1);
	ASSERT(j == (p+63)>>6,"uint64 vector length got clobbered!");
	mi64_set_eq(bi,ci,j);	// Copy packed-bit result into low j limbs of B-vec (treated as a uint64 array)
	itmp64 = mi64_sub(ai,bi, ai,j);
	// If result < 0, need to add Modulus - for N = Fm,Mp this means +-1 in LSW, respectively.
	// For Fermat case, the borrow out of the high limb in the preceding vector-sub is canceled by the
	// leading binary '1' in F[m]; in the Mersenne case, need to explicitly add 2^(p%64) to high limb:
	if(itmp64) {
		ASSERT(itmp64 == 1ull,"Carryout = 1 expected!");
		if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE) {
			itmp64 = mi64_sub_scalar(ai,1ull, ai,j);
			ai[j-1] += 1ull << (p&63);
		} else {
			itmp64 = mi64_add_scalar(ai,1ull, ai,j);
		}	ASSERT(itmp64 == 0ull,"Carryout = 0 expected!");
	}
	// B-array again free, re-use in uint64-cast form to compute C = Fm/F and (A-B) mod C:
	// Compute Modulus ... note mi64-vecs have no cache-oriented element padding:
	if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE) {
		itmp64 = -1ull;
		// Loop rather than call to mi64_set_eq_scalar here, since need to set all elts = -1:
		for(i = 0; i < j; i++) { bi[i] = itmp64; }
		bi[j-1] >>= 64-(p&63);	// Leading word needs >> to leave just low p%64 bits set
	} else {
		// j = uint64 vector length; init sans the leading '1' word, then increment prior to mi64_div
		mi64_clear(bi,j);
		bi[j++] = bi[0] = 1ull;	// Post-increment here
	}
// (A - B) in ai[], F in BASE_MULTIPLIER_BITS[], C = N/F returned in ci[]:
	mi64_brev(BASE_MULTIPLIER_BITS,ihi);// 2nd BR of low [ihi] bits of BASE_MULTIPLIER_BITS to recover the factored part F-1, sans leftmost bit...
	BASE_MULTIPLIER_BITS[lenf-1] += 1ull << (fbits-1);	// Restore leftmost bit ...
	BASE_MULTIPLIER_BITS[     0] += 1ull;	// ... and add 1 to recover F; no chance of a carryout here
	// Since F << N, use Mont-mul-div for C - quotient overwrites N, no rem-vec needed, just verify that F is in fact a divisor:
	ASSERT(1 == mi64_div(bi,BASE_MULTIPLIER_BITS, j,lenf, ci,0x0), "C = N/F should have 0 remainder!");	// C in ci[]
	j -= (MODULUS_TYPE == MODULUS_TYPE_FERMAT);	// In Fermat case, undo the above j++ used to insert the leading bit in F[m]
	i = j;	j = mi64_getlen(ci, j);	// *** Apr 2022 bug: don't add extra limb for Fermat-case to i here since (A-B) < N ***
// R = (A - B) mod C in B-array (bi[]); store Q = (A - B)/C in curr_fac[] in case want to remultiply and verify Q*C + R = (A - B):
	sprintf(cbuf,"(A - B) Res64 = %#016" PRIX64 ", C Res64 = %#016" PRIX64 "\n",ai[0],ci[0]);
	mlucas_fprint(cbuf,1);
	// mi64_div_binary writes at most (i - j + 1) limbs of quotient into curr_fac[]; bound that write before it happens.
	// [(A - B) < N and C = N/F, so the quotient is < F and hence fits in nlimb_kf limbs, but check rather than assume:]
	ASSERT(i < j || (i-j+1) <= nlimb_kf, "Quotient (A - B)/C too large to fit into curr_fac[]!");
	mi64_div_binary(ai,ci, i,j, curr_fac,(uint32 *)&k, bi);	// On return, k has quotient length; curr_fac[] = quo, bi[] = rem
	snprintf(cbuf,sizeof(cbuf),"(A - B)/C: Quotient = %s, Remainder Res64 = %#016" PRIX64 "\n",&g_cstr[convert_mi64_base10_char(g_cstr,curr_fac,k,0)],bi[0]);
	mlucas_fprint(cbuf,1);
	// For 1-word quotient q, double-check binary-div result by computing (q*denominator + r) and comparing vs numerator:
  #if 0	/*** May 2022: This overwrites ci[], which hoses the is-cofactor-a-prime-power GCD() below ***/
	if(k == 1) {
		ASSERT(0 == mi64_mul_scalar_add_vec2(ci, curr_fac[0], bi, ci, i), "Unexpected carryout!");
		ASSERT(1 == mi64_cmp_eq(ai,ci,i), "Q*C + R = (A - B) check fails!");
	}
  #endif
	snprintf(cbuf,sizeof(cbuf),"Suyama Cofactor-PRP test of %s",PSTRING);
	// Base-2 log of cofactor = lg(Fm/F) = lg(Fm) - lg(F) ~= 2^m - lg(F). 2^m stored in p, sub lg(F) in loop below:
	double lg_cof = p,lg_fac,log10_2 = 0.30102999566398119521;	// Use lg_fac to store log2 of each factor as we recompute it
	for(i = 0; i < nlimb_kf && KNOWN_FACTORS[i] != 0ull; i += 4) {	// i-bound: cf. the factor-product loop above
		k = mi64_getlen(KNOWN_FACTORS+i,4);	// k = number of nonzero limbs in curr_fac (alloc 4 limbs per in KNOWN_FACTORS[])
		strcat( cbuf, " / " );
		strcat( cbuf, &g_cstr[convert_mi64_base10_char(g_cstr, KNOWN_FACTORS+i, k, 0)] );
		lg_fac  = (double)mi64_extract_lead64(KNOWN_FACTORS+i, k, &itmp64) - 64;
		lg_fac += log((double)itmp64)*ILG2;
		lg_cof -= lg_fac;
	}
	i = ceil(lg_cof*log10_2);	// #decimal digits of cofactor
	j = mi64_getlen(bi,j);	// Returns 0 iff all limbs of remainder == 0
	isprime = !j;
	if(!j) {
		sprintf(cbuf,"This cofactor is PROBABLE PRIME [PRP%u].\n",i);	mlucas_fprint(cbuf,1);
	} else {
		res_SH(bi,j,&itmp64,&Res35m1,&Res36m1);	// Res64 reserved for Fermat-PRP result; use itmp64 here
		sprintf(g_cstr," with FFT length %u = %u K:\n\t(A - B) mod C has Res64,35m1,36m1: %#016" PRIX64 ",%11" PRIu64 ",%11" PRIu64 ".\n",n,kblocks,itmp64,Res35m1,Res36m1);
		strcat(cbuf,g_cstr);	mlucas_fprint(cbuf,1);
		/* Compute gcd(A - B,C) [cf. Phil Moore post: https://mersenneforum.org/showpost.php?p=210599&postcount=67]
			"Take the GCD of the difference of these two residues (A - B) with C. If the GCD is equal to 1,
			C cannot be a prime power. (If it is not equal to 1, we have discovered a new factor of C.)"
		*/
		sprintf(cbuf,"This cofactor is COMPOSITE [C%u]. Checking prime-power-ness via GCD(A - B,C) ... \n",i); mlucas_fprint(cbuf,1);
		// gcd()'s nlimb arg is the common mi64 length of the 2 vectors it is handed, here ai[] = (A - B)
		// and ci[] = C. j was overwritten just above with mi64_getlen(bi,j), the nonzero-limb count of the
		// remainder (A - B) mod C: that is <= the limb count of C, hence generally shorter than (A - B),
		// which spans all ceiling(p/64) limbs the mi64_sub() above wrote. Passing it lopped the high limbs
		// off (A - B) - and off C as well, in the rarer case of the remainder being shorter than C - so the
		// GCD got taken of a different pair of integers. mi64_div() zeroed ci[] across all ceiling(p/64)
		// limbs before depositing C = N/F in it, so that is the correct common length here:
		i = gcd(0,0ull,ai,ci,(p+63)>>6,gcd_str);	// 1st arg = stage of (p-1 or ecm) just completed, does not apply here
		if(i)
			snprintf(cbuf, sizeof(cbuf), "Cofactor is a prime power! GCD(A - B,C) = %s.\n",gcd_str);
		else
			sprintf(cbuf,"Cofactor is not a prime power.\n");
		mlucas_fprint(cbuf,1);
	}
	return isprime;
}

/***********************************************************************************************/
/****** Thanks to Tom Cage (RIP) for the initial version of the tuning-self-test harness: ******/
/***********************************************************************************************/
#ifdef macintosh
	#include <console.h>	/* Macintosh */
#endif

/* Number of distinct FFT lengths supported for self-tests: */
#define numTest				146	// = sum of all the subranges below
/* Number of FFT lengths in the various subranges of the full self-test suite: */
#define numTeensy			15	// v21: added 'Teensy', moved 8 smallest 'Tiny' into it,
#define numTiny 			32	// changed counts from [-,32,32,16,24,16,9,0,0] to [15,32,24,20,20,16,9,0,0]
#define numSmall			26	// +2: 1008K, 2016K
#define numMedium			27	// +3: 4032K, 8064K, 16128K
#define numLarge			18	// +2: 32256K, 64512K
#define numHuge				18	// +2: 129024K, 258048K
/* Adding larger FFT lengths to test vectors requires supporting changes to Mdata.h:MAX_FFT_LENGTH_IN_K and get_fft_radices.c */
#define numEgregious		10	// +1: 516096K
#define numBrobdingnagian	 0
#define numGodzillian		 0
#if(numTeensy + numTiny + numSmall + numMedium + numLarge + numHuge + numEgregious + numBrobdingnagian + numGodzillian != numTest)
	#error Sum(numTeensy + ...) != numTest in main!
#endif

struct res_triplet{
	uint64 sh0;	/* Res64 (assuming initial LL test seed = 4) for this exponent. */
	uint64 sh1;	/* Residue mod 2^35-1 */
	uint64 sh2;	/* Residue mod 2^36-1 */
};

/* Array of distinct test cases for Mersenne self-tests. Add one extra slot to vector for user-specified self-test exponents;
We use p's given by given_N_get_maxP(), so maximum RO errors should be consistent and around the target 0.25 value, a little
bit higher in SSE2 mode.

The first letter of the descriptor for each size range serves as a menmonic for the -[*] option which runs the self-tests
for that range, e.g. -s runs the [Small] range, -e the [Egregious], etc.

HERE IS THE PROCEDURE FOR ADDING A BEW ENTRY TO THE EXPONENT/RESIDUE TABLE BELOW:

1. Increment the num**** entry above corr. to the self-test subset which is being augmented; also ++numTest;

2. Go to get_fft_radices.c and use the PARI code in the commentary immediately below given_N_get_maxP()
	to determine maxP for the new runlength;

3. Use PARI isprime() to find the largest prime <= maxP;

4. Run 100, 1000 and 10,000-iteration self-tests at the next-higher runlength already appearing in the self-test table;

5. Use the results - specifically the hexadecimal Res64 and the mod 2^35-1 and mod 2^36-1 SH residues - for the
	3 runs to create a table entry for the new runlength;

6. Rebuild this file, re-link and repeat the 3 self-tests on the exponent in the new table row, at the new runlength.
*/
struct testMers{
	int fftLength;		/* FFT length in K (i.e. 4 means an array of 4K doubles) */
	uint64 exponent;	/* Test exponent for this FFT length. */
	struct res_triplet	res_t[3];	/* 100, 1000 and 10000-iteration SH-residue triplets */
};

// Reference LL-test residues:
struct testMers MersVec[numTest+1] =
{
/*                                         100-iteration residues:	                               1000-iteration residues:                                 1000-iteration residues:                     */
/*	  FFTlen(K)     p              Res64           mod 2^35-1      mod 2^36-1               Res64           mod 2^35-1      mod 2^36-1                   Res64           mod 2^35-1      mod 2^36-1      */
/*	    -----    --------     ----------------     -----------     -----------         ----------------     -----------     -----------             ----------------     -----------     -----------     */
	/* Teensy:                                     [%34359738367  ][%68719476735  ]                         [%34359738367  ][%68719476735  ] */
	{     1,     22679ull, { {0x27F79B322B31FDA9ull, 23663495240ull,  2817376218ull}, {0xF602AA618A821226ull,  1646512433ull, 39303046116ull}, {0x31E33974FE4AB5F8ull, 26644986014ull, 46355958559ull} } },
	{     2,     44657ull, { {0xC15789922E67B055ull,  1083638452ull, 32161054300ull}, {0xAFA7CCAFEEE4A0AFull, 20332793592ull, 55476105191ull}, {0xE1061D8AAAA1E4E4ull, 17639694995ull, 28777282852ull} } },
	{     3,     66431ull, { {0xC17597154ED43DF7ull, 18774471399ull, 20870587619ull}, {0x1EC9A4159C4067BCull, 16780639455ull,  8129191272ull}, {0x6075773CD190248Dull, 20838041038ull, 20210614176ull} } },
	{     4,     88019ull, { {0x7AFD2F95BF1D2361ull, 11148380131ull, 43485107986ull}, {0x87FE95F54CC56993ull,   802983452ull, 49338968618ull}, {0x14F089BA4C45AFECull, 10078158375ull, 43611889204ull} } },
	{     5,    109481ull, { {0x43530D2B6398F339ull, 34170186731ull, 26358746864ull}, {0x9327D1EB998E1F9Full, 33838644122ull, 34880982988ull}, {0x5A2E80997F65C230ull,  9603989727ull, 12982729662ull} } },
	{     6,    130873ull, { {0x1ECD6D4A5257DF87ull, 30276540713ull, 35782617858ull}, {0x21DDB2C246D2712Cull, 31677605153ull, 20356415217ull}, {0x506CB5100C615C81ull,  3178546981ull, 32034984726ull} } },
	{     7,    152197ull, { {0xCD9D42BD1FC8898Aull,  6862900694ull, 32580164643ull}, {0x61AF4697185D79CFull,  9022613594ull, 37933406056ull}, {0xA4D18D8B27B0CC74ull, 15251090953ull, 41762157108ull} } },
	{     8,    173431ull, { {0x85301536E4CA9B11ull,  3707224323ull, 36851834664ull}, {0x2FD5120BEC41F449ull, 28734955954ull, 23103392631ull}, {0x139D1D396F173696ull, 12716541843ull, 58117202214ull} } },
	{     9,    194609ull, { {0xC711AF1008612BC6ull,  1574019740ull, 37260026270ull}, {0x5153F6E040CD1BE6ull, 15446410924ull,  3291404673ull}, {0x33E19077F35070A3ull, 34231248547ull, 24411805292ull} } },
	{    10,    215767ull, { {0x4428783BC62760F0ull,  7466284975ull, 53916123655ull}, {0xED46A8C001908815ull,   739143119ull, 36950829937ull}, {0xCBE0AD544E96FDB9ull,  7625169722ull, 52027104104ull} } },
	{    11,    236813ull, { {0x592D849AF4D1336Full, 29025996994ull, 48905971124ull}, {0xB4EEB63BB656F424ull,  5361680901ull, 31850818767ull}, {0x5AEBAE493B085903ull, 20240457506ull, 42866015746ull} } },
	{    12,    257903ull, { {0x1D8121DE28B60996ull, 22402402961ull, 65583959369ull}, {0x54F2BE961A674CB1ull, 25601315553ull, 54298899520ull}, {0x50DFBA28D0D1A8C3ull, 17306049864ull, 68068537809ull} } },
	{    13,    278917ull, { {0xE3BC90B0E652C7C0ull, 21244206101ull, 51449948145ull}, {0x93AF8994F95F2E50ull, 16427368469ull, 10707190710ull}, {0x1674AAA04F7BD61Aull, 12079507298ull, 56593045102ull} } },
	{    14,    299903ull, { {0xDB8E39C67F8CCA0Aull, 20506717562ull, 44874927985ull}, {0x4E7CCB446371C470ull, 34135369163ull, 61575700812ull}, {0x04ACC83FFE9CEAD4ull, 26179715264ull, 65445483729ull} } },
	{    15,    320851ull, { {0xB3C5A1C03E26BB17ull, 22101045153ull,  4420560161ull}, {0x923A9870D65BC73Dull, 29411268414ull, 30739991617ull}, {0xB3F1ACF3A26C4D72ull, 32179253815ull, 68615042306ull} } },
	/* Tiny: */
	// 16K: exponent lowered from 341749, which is above the achievable maximum for this length.
	// Measured at radix set 2 {16,16,32} - the worst of the three - single-threaded, shift 0:
	//   M341749 @  100 iters: nosimd 0 warnings, avx2 1, avx512 3 and halts on maxerr 0.5
	//   M341749 @ 1000 iters: nosimd 2 warnings, avx2 4, avx512 3 and halts
	// So the old entry passed only because -s runs 100 iterations at <= 4 threads, and only on the
	// build with the least roundoff.
	//
	// The self-test's own iteration counts are too short to certify an exponent: they measure the
	// running maximum of a fluctuating error, so it keeps creeping up with run length. M339257 is
	// clean at 100, 1000 and 10000 iterations on every build and radix set, and still halts at
	// iteration 38312 of a full-length run. An exponent is only safe if it survives p iterations,
	// which is what a real test of M(p) does.
	//
	// M334993 does. Verified over a full 334993-iteration run on nosimd, avx2 and avx512 at all
	// three radix sets - nine runs, zero roundoff warnings, all returning 5AABEF51F52E9B86. The edge
	// above it is noisy rather than sharp (M337607 is clean while M337511, M337543 and M337583 each
	// warn once, and M336899 warns on scalar radix set 0 but not on AVX-512), so this leaves margin
	// rather than sitting on the knife edge.
	{    16,    334993ull, { {0x6EF437FDC148E90Dull, 17312756124ull, 55801513745ull}, {0x0BCC176281B4B3E2ull, 24170933134ull, 36016041792ull}, {0x5A68F20D8BA26BD3ull, 18346861394ull,  4819651446ull} } },
	{    18,    383521ull, { {0xBF30D4AF5ADF87C8ull, 15059093425ull, 52618040649ull}, {0x9F453732B3FE3C04ull,  4385160151ull, 47987324636ull}, {0x0DBF50D7F2142148ull,  1608653720ull, 52016825449ull} } },
	{    20,    425149ull, { {0x6951388C3B99EEC0ull,  4401287495ull, 19242775142ull}, {0x501CEC2CB2080627ull, 21816565170ull, 41043945930ull}, {0x5A9A9BF4608090A2ull, 27025233803ull, 68581005187ull} } },
	{    22,    466733ull, { {0xD95F8EC0F32B4756ull, 19305723506ull, 26588871256ull}, {0xB1F58184918D94B6ull,  8443388060ull, 11738516313ull}, {0xAC4B1F499BF2C2DAull,  7322105347ull, 15747709958ull} } },
	{    24,    508223ull, { {0xDA46E41316F8BCCAull, 25471180026ull,  1635203275ull}, {0x27A5B285281466B9ull, 11438869313ull,  7226774009ull}, {0x4ABED2868B800F7Dull,  7783533092ull, 66921500486ull} } },
	{    26,    549623ull, { {0x6649D9D6CD4E0CE1ull, 25445908581ull, 26118212198ull}, {0x1A4F280627A15B3Cull, 13286323782ull, 31550278005ull}, {0x86404E236E99B3C4ull, 17401894517ull, 40934891751ull} } },
	{    28,    590963ull, { {0x4ADDB6C4A76465AFull,  6532108269ull, 54921134131ull}, {0x3063D08A7BABD7B8ull,  4777711548ull, 39733274344ull}, {0xBE2ABBB09336F32Eull, 30656127523ull, 50296089656ull} } },
	{    30,    620671ull, { {0xF0317246CCDD58A9ull, 21884803930ull, 24368121897ull}, {0x926CE418F0D1D0A8ull, 29987273036ull,  6999516098ull}, {0x94D08272718F2AF8ull, 21217828819ull, 34902493842ull} } },
	{    32,    673469ull, { {0x1A4EF8A0D172FBAAull, 32667536946ull, 11393278588ull}, {0xA4DFD62B928F68A4ull, 11900420802ull, 66610946021ull}, {0xFA3993AC9CE7BEEDull,   117685830ull, 39361570554ull} } },
	{    36,    755737ull, { {0x13B13C61298088DCull, 34092803628ull,  7584858890ull}, {0x33A2A43DE8782CCCull,  2953124985ull, 62434716987ull}, {0xD0DF76911349551Bull, 28919846011ull, 30432969648ull} } },
	{    40,    837817ull, { {0x88555D9AAD3FF2DDull,  8573348747ull, 67896670216ull}, {0xEAC1676D914878C0ull, 34312095136ull, 45077378164ull}, {0x89E1C4D06BB0F9F3ull,  6272358557ull, 24712951618ull} } },
	{    44,    919729ull, { {0x6ACC03213A37BA5Bull,  3870201113ull, 48145739792ull}, {0xDA98B49CC83C60CBull, 15886769401ull, 62221100895ull}, {0xF1DA20E7D5A89638ull,  4633752262ull, 20941274692ull} } },
	{    48,   1001467ull, { {0x6B1C76AB5431FDA4ull,  6795121241ull, 65308927583ull}, {0xBD99FD21F4136BFCull, 26386988063ull, 61607603549ull}, {0x9136554E4718BFA9ull, 18451197932ull, 37688798842ull} } },
	{    52,   1083077ull, { {0xA591637EC8CF3FE4ull,  4769775755ull, 65114872367ull}, {0xE59C08B13B00E6FFull,  1383963096ull, 26100699764ull}, {0x48CCA2242A1F9352ull, 30318043361ull, 12067176371ull} } },
	{    56,   1164533ull, { {0xEC4F2579E4533584ull,  5456769127ull, 59922459736ull}, {0xF7D2BF94C2767D36ull, 30727892629ull, 48141128220ull}, {0xE332E3891AE98AD7ull,  7024598607ull, 65691841143ull} } },
	{    60,   1245877ull, { {0xC91002E1A4EE7E07ull,  6217476228ull, 40164514288ull}, {0xEABE9E1A31DF5877ull,   831216169ull, 29591771932ull}, {0xCB85101F6857519Dull, 30425930108ull,  2198194326ull} } },
	{    64,   1327099ull, { {0xAC070112281229E0ull, 14226353454ull,  1640524016ull}, {0xF25AA54053C5BB64ull, 32455038659ull, 53547160776ull}, {0x3854D019CE12CC9Aull, 29589836279ull,  2174826233ull} } },
	{    72,   1489223ull, { {0x6674518EA19B3D6Aull, 32383400562ull, 53234746310ull}, {0xEB312091097F6C3Bull,  3980687908ull,  8568698675ull}, {0xC225FAF24A093590ull, 22407813999ull, 30924932017ull} } },
	{    80,   1650959ull, { {0xE5326E754F3202A8ull,  5593233426ull, 33337128557ull}, {0xFC3E8CDA60AF5CF8ull, 11466296968ull, 12651602524ull}, {0x4D68554B73674A60ull,  2253999911ull, 55045374456ull} } },
	{    88,   1812347ull, { {0x81BDD3AC63DF3F73ull, 19957199947ull, 61002681293ull}, {0x3D3E429D7427C4EAull, 25342898119ull, 34322985438ull}, {0x5769D7B47C49436Full,  5234049262ull, 26872574292ull} } },
	{    96,   1973431ull, { {0x901C8305DA9FF95Aull, 32611811878ull, 55986702160ull}, {0x0790CA11ADAA47E3ull, 17075140845ull, 12883521448ull}, {0xF18EADC267DE6FC1ull, 24308841307ull, 31678116890ull} } },
	{   104,   2134201ull, { {0x59BDA0D80F3279EDull, 17901153436ull,  3927067335ull}, {0x2F81B21BC680C861ull, 18443771511ull, 45465079919ull}, {0x439245FA16A38116ull, 20996570088ull,   489289103ull} } },
	{   112,   2294731ull, { {0xC44ACC96D268625Full, 10331638988ull,  2292055445ull}, {0xED20577E16E128DEull, 32248607028ull, 14903460370ull}, {0xCB862A1B42B230A2ull, 23316229090ull, 23891565685ull} } },
	{   120,   2455003ull, { {0xC5F7DB23F174A67Dull, 32991574397ull, 31642856976ull}, {0x401670254012E5ABull, 33626385418ull, 66465546971ull}, {0x20AB396E327C09C1ull, 13309965383ull, 60492105240ull} } },
	{   128,   2614999ull, { {0x040918890E98F8DAull, 14867710211ull, 47602627318ull}, {0x1A184504D2DE2D3Cull,  5934292942ull,  4090378120ull}, {0xE7126F512D3FD742ull, 17101849610ull, 66501661438ull} } },
	{   144,   2934479ull, { {0x1B90A27301980A3Aull,  7043479338ull, 38327130996ull}, {0x8C3045C6534867C6ull, 12456621644ull, 52801948293ull}, {0xF17F4A594A281B94ull,  5970782987ull, 68371435254ull} } },
	{   160,   3253153ull, { {0x9AFD3618C164D1B4ull, 16551334620ull, 55616214582ull}, {0x1493A70897A8D058ull, 34082962858ull, 60773088284ull}, {0x57D3F1A090E78729ull, 26902546905ull, 49396480035ull} } },
	{   176,   3571153ull, { {0xA016F25779902477ull, 21500047857ull,  9150810891ull}, {0x8E6F248EC96445FFull, 22443629034ull, 16625023722ull}, {0xFFD8B840C06A5EACull, 32183737848ull, 42577197579ull} } },
	{   192,   3888509ull, { {0x71E61322CCFB396Cull, 29259839105ull, 50741070790ull}, {0x3CEDB241702D2907ull,  6177258458ull, 21951191321ull}, {0xAF407D11B2D74C3Cull, 31653650180ull, 27299459944ull} } },
	{   208,   4205303ull, { {0xC08562DA75132764ull,  7099101614ull, 36784779697ull}, {0xAD381B4FE91D46FDull,  7173420823ull, 51721175527ull}, {0xC70061EF9537C4E1ull,  9945894076ull,  2301956793ull} } },
	{   224,   4521557ull, { {0xE68210464F96D6A6ull, 20442129364ull, 11338970081ull}, {0x3B06B74F5D4C0E35ull,  7526060994ull, 28782225212ull}, {0xB720ACD1D69A7ECFull, 28103212586ull, 10983125296ull} } },
	{   240,   4837331ull, { {0xB0D0E72B7C87C174ull, 15439682274ull, 46315054895ull}, {0x3AA14E0E90D16317ull,  5730133308ull, 50944347816ull}, {0x12CFBF6001E59FF7ull, 26877054587ull, 60322521357ull} } },
	/* Small: */
	{   256,   5152643ull, { {0x074879D86679CB5Bull,  1208548964ull, 48525653083ull}, {0x98AF5E14C824A252ull,   783196824ull,  6594302302ull}, {0x7DA0D3B9EFEA4931ull, 32608975347ull, 43428286760ull} } },
	{   288,   5782013ull, { {0x9869BE81D9AB1564ull, 15509103769ull, 49640026911ull}, {0x7C998719C6001318ull, 23749848147ull, 19853218689ull}, {0xE2E246D9094EBFD7ull, 26657044660ull,  7091330955ull} } },
	{   320,   6409849ull, { {0x20739E43A693A937ull, 27970131351ull, 15334307151ull}, {0xE20A76DCEB6774A6ull, 14260757089ull, 68560882840ull}, {0xCEC786F8883D8D1Full,  5597853948ull, 57984323163ull} } },
	{   352,   7036339ull, { {0xD6A226BAB5E14D62ull,  9444972171ull, 28639488018ull}, {0x0579D28296F29D92ull, 18964853245ull, 30111685201ull}, {0xB9CF9FE489BD34CFull, 11297283566ull, 16782498229ull} } },
	{   384,   7661567ull, { {0x3A929F577AC9725Full, 23890492835ull, 64821764767ull}, {0x2ECBA785576E6D58ull, 26446200615ull, 60269798452ull}, {0x22AA4A0A7A3676A7ull, 23262227373ull, 26736591016ull} } },
	{   416,   8285659ull, { {0xDCA138D55C36E40Cull, 10452583294ull,  4308453248ull}, {0x1FEE7F79E32229A6ull, 11936075329ull, 16061515794ull}, {0x9B5324C99CCE498Dull, 14697684311ull, 16439873760ull} } },
	{   448,   8908723ull, { {0x436494C7EA194FA1ull,  2976149044ull, 21645125251ull}, {0xD2FCEDE29E818A26ull, 15260150529ull, 11678366985ull}, {0x952F59F4972F830Aull, 17286796157ull, 11216464341ull} } },
	{   480,   9530803ull, { {0x6D52BCCB796A46E9ull, 28296985362ull, 66294636306ull}, {0x786CB610A809B762ull, 24654197494ull, 57943258783ull}, {0x40564770A8540610ull, 27197548273ull, 32971949076ull} } },
	{   512,  10151971ull, { {0x7BA3DD9C38878B83ull, 24395728676ull, 12632037498ull}, {0x8E9FA3093ACD81C1ull,  6345070464ull, 65203567231ull}, {0xBBD3BD10BA9983B5ull,  7822185024ull, 14668688365ull} } },
	{   576,  11391823ull, { {0x78D8769B9F75FB2Bull,  7286184017ull, 17306427758ull}, {0x5834BDA7558DD43Cull, 11189092321ull, 23026923116ull}, {0x793D548FCB76B28Cull, 11310068490ull, 24716315416ull} } },
	{   640,  12628613ull, { {0xF951B697F5C5032Aull,  9262385660ull, 57463106915ull}, {0x93B526040205BA27ull, 30538079080ull, 32317022014ull}, {0x25544FC69ADB28F9ull, 28253742327ull,  1823182110ull} } },
	{   704,  13862759ull, { {0xBB2F69275D79A9EEull, 12230183669ull, 68684647134ull}, {0x7343ECC160AA00D5ull, 24655585170ull, 51102704879ull}, {0x1402EEF49394CDC7ull,  5500341204ull, 59999916295ull} } },
	{   768,  15094403ull, { {0xF6895EB66EADE9C5ull,  8490184692ull, 23393343807ull}, {0xF673A8D6413923A9ull, 20026779905ull, 67516766223ull}, {0xD63752CA13598971ull, 24773095342ull, 29303310893ull} } },
	{   832,  16323773ull, { {0xEB8890F379392B2Full, 27289972116ull, 63975275393ull}, {0xD681EDD3A1EC3780ull, 12515962698ull, 40155157152ull}, {0xEB9C9477368BF584ull, 13378242091ull,  9365072054ull} } },
	{   896,  17551099ull, { {0xAB1180428ED65EE0ull,  3105108668ull, 66518734167ull}, {0x31813367849BBF49ull,  9516734777ull, 18271834608ull}, {0x95C2E1F201FCE598ull,  6264820675ull, 49312303312ull} } },
	{   960,  18776473ull, { {0xCA7D81B22AE24935ull, 24317941565ull, 67706175547ull}, {0x02EB980A49E7B60Full,  5730644436ull, 48386545950ull}, {0xBC6503AA5C062308ull, 29760131532ull, 31603724687ull} } },
	{  1008,  19694291ull, { {0x7898B67995506090ull,   687816100ull, 59971343771ull}, {0x6AC234D1A64C5BAFull, 19083177059ull, 64639200906ull}, {0x39307139D2443B87ull, 24456081046ull, 34148138703ull} } },
	{  1024,  19800083ull, { {0x95AFD7A5269F14F6ull, 26677613826ull, 37493068952ull}, {0x18A53602BAA0E197ull,   624371978ull, 15180896714ull}, {0xF79CD0274644183Dull, 21538070258ull, 26190157173ull} } },
	{  1152,  22217791ull, { {0x9EFE3D8C08D89E48ull,  8307313500ull, 40673806995ull}, {0xE1F94CD14457EDADull, 23322294478ull, 42677160325ull}, {0xF60CFBDEA4ADF55Full,  5469936596ull, 35790203222ull} } },
	{  1280,  24629621ull, { {0x85D92483D90E5029ull,  6310387878ull, 18231127032ull}, {0xBEE63CF182681345ull,  7247112769ull, 24502530130ull}, {0x89977592EE68F853ull, 31511858957ull, 44154237710ull} } },
	{  1408,  27036157ull, { {0x3BAC320B542307B0ull, 28733834194ull, 35177623244ull}, {0xBAE66098A85CD960ull, 25462246119ull, 52444387524ull}, {0x0569BF7834267F10ull, 27834108530ull, 44136002879ull} } },
	{  1536,  29437799ull, { {0x9E279D6E3752A61Cull,  6467723895ull, 50774708769ull}, {0x5A2D06C05D222BF2ull, 22780146874ull, 60521558933ull}, {0xC6D352199D949DCDull, 30008450771ull, 37092077102ull} } },
	{  1664,  31835017ull, { {0xE10EFEAEDCF46110ull, 21648491345ull, 41207849648ull}, {0x8717F387BB55E1ECull, 17021700047ull, 59165499154ull}, {0x5CDA924B80871209ull, 22299652758ull, 41171353038ull} } },
	{  1792,  34228133ull, { {0x9FC8394655E0334Eull,  1603847275ull, 51947401644ull}, {0x1128E4676929F8C8ull, 33342766910ull, 55912489998ull}, {0xE697B18729853BEEull, 25335158858ull, 63783469524ull} } },
	{  1920,  36617407ull, { {0xB7FA68741ABA807Aull,  2831791183ull, 44591522415ull}, {0x0F635E0B2DC95F81ull, 24912661453ull, 45929081959ull}, {0x2B5BCFC6BA94177Aull,  7824653065ull, 62951001255ull} } },
	/* 1984K is deliberately absent, and cannot be added as things stand.
	The stored rows in this band are 99% of the non-FMA pmax_rec (see the "Cut to 99% of pmax_rec"
	clamp in the -fft handling below, which applies the same fraction to whichever estimate
	given_N_get_maxP() is using); 1984K cannot run anywhere near that. The percentages below are
	of the active AVX-2/FMA pmax_rec, which is about 0.5% higher than the non-FMA one, so the
	existing 1920K and 2048K rows are 98.5% of it. Measured with gcc-13 AVX-2, 10000 iterations,
	the sole radix set 1984K offers (992,32,32):

	    p = 38011873  (0.9900 x pmax_rec)  ERR_ROUNDOFF
	    p = 37627913  (0.9800)             passes 100 iters, ERR_ROUNDOFF by 10000
	    p = 37435949  (0.9750)             maxerr 0.402, clean
	    p = 36860011  (0.9600)             maxerr 0.297, clean

	Its neighbour 1920K holds its own row (98.5% of pmax_rec) at maxerr 0.297, so 1984K needs its
	limit about 2.5 percentage points lower, as a fraction of its own active pmax_rec (0.96 against
	0.985), to reach the same roundoff. The exponents themselves are not comparable across lengths;
	it is p / pmax_rec which is lower. That is a property of the length, not of the
	test: it reproduces at 1, 4 and 8 threads, and with the radix992 fixes applied.

	A row here would therefore have to sit near 0.96-0.975 of the active pmax_rec, i.e. 1-2.5
	percentage points below its neighbours, and quietly encode the shortfall as if it were normal.
	Against the non-FMA pmax_rec every one of the 136 rows the table has today is at 0.99 or 1.00
	(the 99% clamp rounds down, so 21 of the 0.99 rows, 1920K among them, come out a few millionths
	short of it: 1920K is 0.98999879, the lowest is 0.98999829), so such a row would be the only
	one meaningfully below 0.99. Against the AVX-2/FMA pmax_rec it would join 40 rows which really are
	below 0.99 (0.9842-0.9848, 1920K and 2048K among them) but still sit lowest. The honest
	reading is that given_N_get_maxP() is over-optimistic for this length, or that radix992
	loses more accuracy than its peers; either way the fix belongs there, after which this row
	can be generated at the same fraction as its neighbours.

	1984K also has exactly one radix set, so there is no second set to fall back to when the
	first is rejected - a marginal row here fails the whole length rather than degrading. */
	/* Medium: */
	{  2016,  38795051ull, { {0xF4EE6CC4FBAC890Eull, 26490289252ull, 13398924932ull}, {0x04B7E48FF59618C1ull,  4640810117ull, 34739115788ull}, {0xA5E399840A3C7169ull,  1434802318ull, 15202084840ull} } },
	{  2048,  39003229ull, { {0xEC810981F56D5EC7ull, 29671814311ull, 35851198865ull}, {0xC7979AEE894F6DDEull,  6017514065ull, 41670805527ull}, {0x4669B1DD352C46BCull,  4806501770ull, 33957162576ull} } },
	{  2304,  43765019ull, { {0x672821643AEE9552ull, 19240824825ull,  8017358641ull}, {0x90CF100A46BE5B64ull, 24299840772ull, 29209909852ull}, {0xA280EC055C5ADAE2ull, 28830689436ull, 48353443940ull} } },
	{  2560,  48515021ull, { {0x015D3A5DC74024D1ull,  4691430475ull, 36435156228ull}, {0xFCFC9219B830DA28ull, 11946340838ull, 45970544027ull}, {0x88EBED279C6A1DE3ull,  9620966362ull,  3964242016ull} } },
	{  2816,  53254447ull, { {0x75F9FC3C84FF5B40ull,   745331612ull, 37955073618ull}, {0xBECD92EA2134D5FEull, 18833421072ull, 15730516149ull}, {0x57B3BAD33AFBC633ull, 26171947880ull, 67540452305ull} } },
	{  3072,  57984131ull, { {0xC7632FA366FCA848ull, 19810840296ull,  5919463661ull}, {0x678F955DDBA52AA4ull, 11995136918ull, 51932258375ull}, {0xE24A37C7B3884058ull, 17264313237ull,  9074782273ull} } },
	{  3328,  62705077ull, { {0xE2CC67B70119ECA9ull,  7229868717ull, 32316011766ull}, {0xD2F94003F0B47BBCull, 19281845997ull, 52908700180ull}, {0xAF81565673A4D22Bull, 11464285328ull, 30793044388ull} } },
	{  3584,  67417873ull, { {0x536142387279C6B7ull, 16480189705ull, 28663441842ull}, {0x4398ADDF46CE1F19ull, 20678941264ull, 64584283338ull}, {0xB88E95C5FA3D4C5Bull,  3311195148ull,  4541514528ull} } },
	{  3840,  72123137ull, { {0x99D05C8A80D2C4ABull, 23223478983ull,  7287108796ull}, {0x48F0329C29D5464Bull,  7693484624ull, 34460970218ull}, {0xA1EA526351C5A64Eull, 10198942223ull, 29783198404ull} } },
	{  4032,  76411513ull, { {0xD06F91337E2C4502ull,   193051801ull, 41101269867ull}, {0x304BB73FA1510F61ull, 29448986664ull, 45310856261ull}, {0x2CDDEF43283702D7ull, 24036542497ull, 46098909914ull} } },
	{  4096,  76821337ull, { {0x18F108A0AEC92DA2ull, 25631216955ull, 19217786538ull}, {0x91B09D853C38FC2Bull,  1172724107ull, 62760945815ull}, {0xFB663A86824AAFC5ull,  9621633845ull, 68132687365ull} } },
	{  4608,  86198291ull, { {0x238B15CD7C7C8936ull, 34119649670ull, 50469517589ull}, {0xF1A033E0DEC1330Eull, 16165796253ull, 41865067374ull}, {0x2F1992A097857555ull,  7327358291ull, 32105027991ull} } },
	{  5120,  95551873ull, { {0x4AA89191484E7B56ull, 23537039943ull, 42089192670ull}, {0x811090D60FA9522Cull,  9010676320ull, 44606915786ull}, {0x7BE331521D4C32C2ull, 29429879592ull, 10276666456ull} } },
	{  5632, 104884309ull, { {0x1B2A391D6B7404CDull,  7884768330ull, 55887740575ull}, {0x77CA1E7005AFA4E0ull, 26306026902ull, 21589856845ull}, {0x0F08D303912B27B4ull,   630913159ull, 40892070508ull} } },
	{  6144, 114197579ull, { {0x6903363805E74E29ull,  6950779993ull, 63247095474ull}, {0xEB9D9802854B00A5ull, 24150112753ull, 67039249183ull}, {0xB64714689FA05366ull, 28265310306ull, 41895437602ull} } },
	{  6656, 123493333ull, { {0x651AA3D64C84FA54ull,  9429656635ull, 48354702979ull}, {0x967C90E697CCE6D9ull,  6779392734ull, 18484099736ull}, {0x6C9511DD6EA12528ull, 27647756232ull, 21104526614ull} } },
	{  7168, 132772789ull, { {0xDD02AEFE839F92D5ull,  7411321303ull, 16339659737ull}, {0xED6E26868AC2833Eull, 14154101692ull, 46327957293ull}, {0x80610E8FC3EB92E2ull, 19290762572ull, 46994666267ull} } },
	{  7680, 142037359ull, { {0x9CD0C494D16CB432ull, 23235865558ull, 14066262122ull}, {0xFD6240B21A370394ull, 16216979592ull, 44514519060ull}, {0x097C240EA1436743ull,  5457504643ull, 58797441684ull} } },
	{  8064, 150481337ull, { {0x4B467EC0CB792A10ull, 22289523539ull, 26720109632ull}, {0x9553B303336DD9F3ull, 13776649127ull,  1148905910ull}, {0x3615E7CEC95ABF29ull, 26398881341ull,  1763294640ull} } },
	{  8192, 152816047ull, { {0xB58E6FA510DC5049ull, 27285140530ull, 16378703918ull}, {0x75F2841AEBE29216ull, 13527336804ull,   503424366ull}, {0x99F8960CD890E06Aull,  8967321988ull, 43646415661ull} } },
	{  9216, 171465013ull, { {0x60FE24EF89D6140Eull, 25324379967ull,  3841674711ull}, {0x6753411471AD8945ull, 17806860702ull,  3977771754ull}, {0xED3635BF88F37FEFull,  7478721112ull, 47452797377ull} } },
	{ 10240, 190066777ull, { {0x65CF47927C02AC8Eull, 33635344843ull, 67530958158ull}, {0xBADA7FD24D959D21ull, 12777066809ull, 67273129313ull}, {0x82F65495D24A985Full, 22254800275ull, 49183722280ull} } },
	{ 11264, 208626181ull, { {0x6FC0151B81E5173Full, 29164620640ull, 19126254587ull}, {0xD74AA66757A5345Eull, 17524190590ull, 14029371481ull}, {0xDCF9ED39C7EB15B8ull, 34266921309ull, 65896285387ull} } },
	{ 12288, 227147083ull, { {0xE01AE9C859ADB03Aull,  7273133358ull,   681418986ull}, {0x303F142E1E88D5B4ull, 28479237457ull, 42044197589ull}, {0x3102781BC131D263ull, 24437355640ull, 48518577431ull} } },
	{ 13312, 245632679ull, { {0x0A6ACB405ADC0354ull,    39452330ull, 38999048555ull}, {0xB38B02A4F195762Full,  3280152282ull, 30314100936ull}, {0xF020F5041AE2CABEull, 24388185991ull, 16285954298ull} } },
	{ 14336, 264085733ull, { {0x5ACE4CCE3B925A81ull,  4584210608ull, 36618317213ull}, {0x02F5EC0CBB1C2032ull, 27165893636ull,   687123146ull}, {0xC6D65BD8A6087F08ull, 15586314376ull, 54717373852ull} } },
	{ 15360, 282508657ull, { {0xE7B08ED3A92EC6ECull,   875689313ull, 41754616020ull}, {0xD08FBAFF5CA5096Full, 30398073011ull, 62088094181ull}, {0xD6B7357DF761AA51ull, 28631146088ull, 26883666300ull} } },
	/* Large: */
	{ 16128, 296307203ull, { {0xA161EF05A1717889ull,  8929828316ull,  8124792966ull}, {0x33F43C206153A72Cull, 31222797841ull,  1361988522ull}, {0xE73B7EA956CE1041ull, 14872432165ull, 61986100199ull} } },
	{ 16384, 300903377ull, { {0xA23E8D2F532F05E6ull, 17871262795ull, 53388776441ull}, {0x14F20059083BF452ull, 16549596802ull, 56184170215ull}, {0x76B8A857EC9B3042ull, 14094306048ull, 61845793513ull} } },
	{ 18432, 337615277ull, { {0xAEB976D153A4176Bull, 15040345558ull, 14542578090ull}, {0x503B443CB1E0CD2Dull, 29149628739ull,  5785599363ull}, {0x2D3047CEFF2F5A6Dull,  6100949709ull, 36303747216ull} } },
	{ 20480, 374233309ull, { {0x6D95C0E62C8F9606ull,  3426866174ull, 39787406588ull}, {0xD08FB9031D460B7Eull, 30083048700ull, 30636357797ull}, {0x3A58018C387FBB68ull, 26771468430ull,  7763681227ull} } },
	{ 22528, 410766953ull, { {0x254572CAB2014E6Cull, 17794160487ull, 13396317974ull}, {0x6202B11AA8602531ull,  9896689730ull, 13179771096ull}, {0x57919ED698DB2058ull, 12202175362ull, 54676834262ull} } },
	{ 24576, 447223969ull, { {0x547DF462C7DAD1F6ull, 21523243373ull, 60663902864ull}, {0x06AB4D8E6FD9D69Bull, 23751736171ull, 10720018557ull}, {0x2B0DE10480A159B7ull,  8420637297ull, 56684836957ull} } },
	{ 26624, 483610763ull, { {0xED3E248A29A1C6A8ull,  3863520901ull, 56560420765ull}, {0xC29358F8206746D6ull, 28829535828ull,  8160695393ull}, {0x56442E62439686ABull, 16425477242ull, 62275447263ull} } },
	{ 28672, 519932827ull, { {0xCA7B3A76819D67F7ull,  7078504016ull, 32836389262ull}, {0x5799C8BE8E02B56Full, 22269194969ull, 11617462155ull}, {0xBA8FC230F7B5EA7Dull, 27830917747ull, 28996845727ull} } },
	{ 30720, 556194803ull, { {0x56CDF80EFF67C1C1ull, 15611746359ull, 45837150207ull}, {0xCBC88456B4B47AC0ull,  3535843471ull, 18652930008ull}, {0xB0B6B164FC22EA57ull, 23758922431ull, 63785512003ull} } },
	{ 32256, 583354309ull, { {0xD009FA6258EBAB02ull, 23434699798ull, 42312095824ull}, {0x7468C8003DF5B1BBull, 27160594334ull, 52322332792ull}, {0x0A1F23675DF9816Aull,  6936854246ull, 10038348046ull} } },
	{ 32768, 592400713ull, { {0xD8C829884B234EB4ull, 13278383896ull, 54835531046ull}, {0x994DD6B24F452451ull, 28289805997ull, 11462134131ull}, {0x8EEAD14850955F52ull,  3931092242ull,  2483613485ull} } },
	{ 36864, 664658101ull, { {0x2A809B0C735BAC4Bull, 10513414423ull, 54347266174ull}, {0xAB2147D9BAA22BB4ull, 12259954326ull, 67125404781ull}, {0xB4CFF625B3E3FD79ull, 11392807713ull, 32757679957ull} } },
	{ 40960, 736728527ull, { {0xB9AC3EC848FF60A5ull,  7352037613ull,  7261166574ull}, {0x3D623A79D0F14EFFull, 31246254654ull, 49195074754ull}, {0x08F1C4771CDDC601ull, 26432814693ull, 42011833744ull} } },
	{ 45056, 808631029ull, { {0x9D543D67F48AF766ull,  4288733345ull, 27338399854ull}, {0x62A4DF80612E897Bull, 32232536296ull, 47296762118ull}, {0xC42E0660237238BFull,  2574282651ull, 59023604757ull} } },
	{ 49152, 880380937ull, { {0x82ED59E22D585BF6ull, 34028441473ull, 54282489944ull}, {0x7F110FD687DB7CB5ull, 14440703450ull, 57885720403ull}, {0xFB7D2A3EA41594FEull,  2563979873ull, 33101322377ull} } },
	{ 53248, 951990961ull, { {0xE98B9D69E5F350D1ull, 14692034938ull,  2987127112ull}, {0x634157BCC596287Dull, 31799414844ull, 64590776355ull}, {0x2D82590AC2DCB435ull, 25060823443ull, 13978506048ull} } },
	{ 57344,1023472049ull, { {0x960CE3D7029BDB70ull,  2075307892ull, 59259408155ull}, {0x9D98FF9A3FD21D1Bull, 10507186734ull,  3891581073ull}, {0x1CAE6ACE4720BCE8ull, 34199730716ull, 12202402908ull} } },
	{ 61440,1094833457ull, { {0x9A2592E96BC1C827ull, 18678252759ull,   949397216ull}, {0x79BF2E2F5AE7985Bull,  8407199527ull, 64114889744ull}, {0x911DB4B5D8EFD861ull,  1735549534ull, 50988019040ull} } },
	/* Huge: */
	{ 64512,1148280899ull, { {0xC9088257DC88E830ull,  4600557264ull, 11068736371ull}, {0x6524DFF966A667D5ull,  2989693229ull, 18370987921ull}, {0x35B69B05E21CA5C4ull, 19025198246ull, 40587222241ull} } },
	{ 65536,1154422469ull, { {0x192E6EAFFD43E9FAull, 30072967508ull, 30146559703ull}, {0xF2F00B7E84C2E1BFull, 19943239289ull, 24420286066ull}, {0xAB8AC7C62F338C6Bull, 12524447086ull, 59476256925ull} } },
	{ 73728,1295192531ull, { {0xB27DA804065CE0F0ull, 32028474870ull,  4673589134ull}, {0xC27FFBC8C26ADECAull, 14821731491ull, 12633158186ull}, {0xB59F4E88ED5BD206ull,  8793702325ull, 23847832170ull} } },
	{ 81920,1435594063ull, { {0xEAA4B1860B83B83Aull,  5360760716ull, 30032711420ull}, {0x8ED1F6797052808Bull, 12465651506ull, 15167335169ull}, {0x11D81C6F0C26E1DDull, 29918698499ull, 14822236568ull} } },
	{ 90112,1575664327ull, { {0xB1208BF90F8A5F2Bull, 14482434352ull, 53904130189ull}, {0x91DCC94B91975220ull, 11918171509ull, 24914196890ull}, {0x14634D2F1AE28E71ull, 27426869580ull, 55674782001ull} } },
	{ 98304,1715433593ull, { {0x888C5077BF7B35C6ull, 11014256284ull,  7058435784ull}, {0xE2900883E7942E82ull,  3249945856ull, 52796723415ull}, {0xF508DA785F13900Aull, 12331159768ull,  8263352568ull} } },
	{106496,1854927187ull, { {0xE214E9D9B5DF88C6ull, 31246037001ull, 41196573397ull}, {0x97B90915FCC84F3Dull,  4066557343ull,  8643832976ull}, {0xC925A7C98B071EA3ull,  4584603566ull,  5494202371ull} } },
	{114688,1994166553ull, { {0x97CB9BB7B10ACDB6ull, 29731218900ull, 41079146164ull}, {0x731E1DEA0C44C6F0ull, 17898260503ull, 50239810521ull}, {0xE3B5A66B1E7BD939ull, 18336439338ull,  8747708778ull} } },
	{122880,2133169847ull, { {0xE47D8B5358EF54C3ull, 23695933555ull,  9095062555ull}, {0x67AB11594B0259E2ull, 28996300980ull, 42317029883ull}, {0xF1BE5C86FC344316ull, 15007099960ull, 48305102359ull} } },
	{129024,2259875809ull, { {0xE4E501CCC69709C8ull, 10994333650ull, 20572757254ull}, {0xDE639160F6D6B82Eull, 13403479861ull, 40647558132ull}, {0x62FBCD4E820638EDull, 16319523239ull, 33719955089ull} } },
	{131072,2271952979ull, { {0xF8137FB0E00BCC55ull, 26051697479ull, 27441427672ull}, {0x62A2E1A9A055358Bull,  4627749088ull, 28710079083ull}, {0x2BB6AEE1DFEBF496ull, 11336475257ull, 53046770112ull} } },
	{147456,2548912547ull, { {0x5E213FBAFF82685Aull, 22451221320ull, 39039734900ull}, {0xC389436CC479E2E1ull,  7838917905ull, 66548008864ull}, {0xC369D662BD63FA72ull, 12454841296ull, 17732757232ull} } },
	{163840,2825137853ull, { {0xAD3B129CD55821CFull,  2579580241ull, 65442845493ull}, {0x925F66B7986320BEull,  5355291557ull, 43930449714ull}, {0x6D16A322FD9C19E5ull, 23135569436ull, 24245516385ull} } },
	{180224,3100703087ull, { {0x0B9AADC5599AA013ull, 17824815619ull, 32339793121ull}, {0x15A52A9E4B638559ull, 18530057795ull, 63757289449ull}, {0x2E416CF909FD97BEull, 20314735035ull, 20497541050ull} } },
	{196608,3375668707ull, { {0x487B04D336385B62ull, 22477489910ull, 66079895176ull}, {0xC01F6617CD154EE8ull,  2883760509ull,  3966976333ull}, {0xF3E968E66D782A45ull,  1455932396ull, 20952244462ull} } },
	{212992,3650084989ull, { {0x4F061E9732F6D86Eull, 25292467156ull, 29551251146ull}, {0x4BA7E5B4BF1051BEull, 15573066947ull, 25395261391ull}, {0xE8EAA0322663206Cull, 27451209059ull,  5257432217ull} } },
	{229376,3923994593ull, { {0x1BCAD347E137ABECull, 19940191823ull, 48110255963ull}, {0x32677A46B243C568ull,   602580754ull, 43290561406ull}, {0x022414756FE9B299ull, 25419172649ull, 13280518170ull} } },
	{245760,4197433843ull, { {0xC198853698CCAC7Full,  4937317521ull, 39532729153ull}, {0x74BA0019FC712DA6ull,  4461023520ull,  2965110143ull}, {0xAC93ACFD3D4FEB5Eull, 18620245163ull, 20681861172ull} } },
/* Larger require -shift 0: */
	/* Egregious: */
	{258048,4446690749ull, { {0x9A0C6905DEE46300ull, 28060260704ull, 35027471113ull}, {0x4E18BA0615BAE0FEull,  5902603738ull, 41383041001ull}, {0x075E894CC50E0BB8ull, 27448749407ull, 52763122879ull} } },
	{262144,4515590323ull, { {0x3B720039AA646317ull, 27060729660ull,  9603836312ull}, {0x9F8DD1E56E1063D9ull, 18665901522ull, 17899962874ull}, {0x3F8DE21447B8F185ull,  6764815471ull, 48464398121ull} } },
	{294912,5065885219ull, { {0x48B9C434ADA5C932ull, 16019066807ull, 17346586962ull}, {0x7F65539D123420A8ull,  2842988794ull, 23960120686ull}, {0x46A0DEC68BBF6200ull, 31729561791ull, 50147538919ull} } },
	{327680,5614702259ull, { {0xE900D20947E96181ull, 12677175309ull, 46263325668ull}, {0xC0D077CD8E03FE07ull, 33414013825ull, 32326844283ull}, {0x7D30544CA1A5EE79ull,  1716040056ull, 46267327452ull} } },
	{360448,6162190477ull, { {0x9E271959008B80D3ull, 31437330830ull, 36751682930ull}, {0xAE9E9BE256655FE1ull, 30096752173ull, 10472606829ull}, {0x617464509B85A2A7ull,  9678623737ull, 11139728088ull} } },
	{393216,6708471481ull, { {0x9DC838BAC4CCF77Cull, 26649031745ull,   200515496ull}, {0x59077693710A8DF3ull, 32893924229ull, 51130131345ull}, {0x67C6B36832365A2Eull, 24767954692ull,  9192290328ull} } },
	{425984,7253646773ull, { {0xF04B3315B0250C1Aull, 25225037379ull, 54925972151ull}, {0x2227BF75276EDDE1ull,  6501658866ull, 45908319782ull}, {0x1932CB83D6325C06ull, 14366185005ull, 35987114037ull} } },
	{458752,7797801821ull, { {0xDFB6E25E4DAE64D5ull,  2368273704ull, 20371186304ull}, {0x1D0AC271BAFB7B3Full, 19243408286ull, 36957506781ull}, {0x5CE416D51B78DC14ull,  7301044805ull, 41508750073ull} } },
	{491520,8341009997ull, { {0x15ED525006050B39ull, 32048847842ull, 54898451004ull}, {0x15EAF415588F56D8ull, 14874774582ull, 22782105046ull}, {0xFBB94BD0195AD781ull, 33952487380ull, 66697361995ull} } },
	{516096,8747833277ull, { {0x6D3AFF0D961367C5ull, 24977658094ull, 29320590660ull}, {0x1BE40843609D7A88ull,  9843836554ull, 32202836758ull}, {0x90C662DA56FDE93Full, 34265024969ull, 23130845054ull} } },
	{524288,8883334793ull, { {0x61776F2413CD7E79ull, 32946827752ull, 24059669414ull}, {0xE496C31B2534F520ull, 11663456039ull, 21852180932ull}, {0x5CF3A189E35A4831ull, 29034259240ull, 63725767522ull} } },
	/* Brobdingnagian: */
	/* Godzillian: */
	{     0,         0ull, { {0x0ull, 0ull, 0ull}, {0x0ull, 0ull, 0ull}, {0x0ull, 0ull, 0ull} } }
};

// Reference Mersenne base-3 PRP residues - as with above MersVec[], use a 0-padding slot to store any user-set-exponent data:
struct testMers MvecPRP[numTest+1] =
{
/*                                         100-iteration residues:	                               1000-iteration residues:                                     10000-iteration residues:                */
/*	  FFTlen(K)     p              Res64           mod 2^35-1      mod 2^36-1               Res64           mod 2^35-1      mod 2^36-1                    Res64           mod 2^35-1      mod 2^36-1     */
/*	    -----    --------     ----------------     -----------     -----------         ----------------     -----------     -----------             ----------------     -----------     -----------     */
	/* Teensy:                                     [%34359738367  ][%68719476735  ]                         [%34359738367  ][%68719476735  ] */
	{     1,     22679ull, { {0xFC0A19D8053E2C63ull,  7216573864ull, 15550058355ull}, {0x9434BF04E9DD6590ull, 12291859893ull, 22157814609ull}, {0x888DBE72E82F345Full, 19547029420ull, 28667112373ull} } },
	{     2,     44657ull, { {0x2FF1DC59E364DC0Full, 25715977053ull, 20339083780ull}, {0x3906D50DAC9B5DE5ull, 19334653960ull, 53407377632ull}, {0x6FAFE66D304AF7B8ull,  4444792959ull, 38933186194ull} } },
	{     3,     66431ull, { {0xDAF61E5D6CA68FC3ull, 26597355294ull,  8883812681ull}, {0x3523527987FEBE8Aull, 16798773482ull, 40029233454ull}, {0xBB8543FDA6338C94ull, 34066606209ull, 57333971045ull} } },
	{     4,     88019ull, { {0xAC4E1D2FED4A0818ull, 11740794723ull, 24523876486ull}, {0x9748F39A4141A6A7ull,  3559327783ull, 38172811819ull}, {0xB7DF391740B12CC2ull, 14753831416ull,  2944828886ull} } },
	{     5,    109481ull, { {0x0887E190E52ECAFBull, 16321078830ull, 53404323981ull}, {0xB0C4599DE533BC56ull, 20293003711ull, 60605408802ull}, {0xE82C62FECDAC2FFFull, 19960563930ull, 27847581824ull} } },
	{     6,    130873ull, { {0x62D3349CB98B8AA4ull, 26551110132ull,   847007833ull}, {0xFAA3ECCDE153AC01ull,  4027039855ull,  2529621352ull}, {0x3BD638831DDFA52Full, 29323278765ull, 13545332526ull} } },
	{     7,    152197ull, { {0x32B040E603350F3Dull, 7241281161ull,  31015309722ull}, {0x08D8F0A189ECA405ull,  4701434863ull, 36046424475ull}, {0x9424A4EAB177802Aull,  7995532968ull, 38268718113ull} } },
	{     8,    173431ull, { {0x5626DEB6B07622F3ull, 32131772281ull, 45561861712ull}, {0x2CFA9D066FA0AC59ull, 19159609871ull,  3629111748ull}, {0x91968AE0B907BC06ull, 18780821129ull, 60175052951ull} } },
	{     9,    194609ull, { {0x64E75171C0A1D137ull, 20079327403ull, 15564557713ull}, {0x2B2457BD069DCDB4ull, 20684059561ull,  9153144175ull}, {0x1C07FD17EFAA4BD9ull, 14677419798ull, 23734975629ull} } },
	{    10,    215767ull, { {0xCFB0E89BF692EA1Dull,  1348102569ull, 50382361953ull}, {0x50D7F1E582AA8D30ull, 25173523197ull, 16616747013ull}, {0x5953571C3B5C4CB2ull, 12267147387ull, 32423496458ull} } },
	{    11,    236813ull, { {0x4C96FF3D3BC7FBD1ull, 17937855065ull, 26483446924ull}, {0x1B7BFECFEF48B91Aull, 28115637670ull,  9388358783ull}, {0x33DE56522637AB52ull, 28861067137ull,  7475100893ull} } },
	{    12,    257903ull, { {0x582A66DD4D8799EEull, 29535927244ull, 68660141246ull}, {0xEA5F22C54501846Full, 28855133772ull, 33619980259ull}, {0x5869D6DAA84D8F95ull, 13664256258ull,  9507781795ull} } },
	{    13,    278917ull, { {0x26F2374BA9A6A000ull, 11649249298ull, 59159268163ull}, {0xB1AA3B006701BD3Dull,  6103046004ull, 17334308413ull}, {0xBB0E30C4FAD1B96Cull, 16092992347ull, 11478925340ull} } },
	{    14,    299903ull, { {0xC6D31B054D8060FAull,  6708173031ull, 49206093465ull}, {0x63823D9B911D5642ull,  9227134084ull, 41584198279ull}, {0xCFDA692C0F29F4B0ull, 25412870007ull, 64726732001ull} } },
	{    15,    320851ull, { {0x2E13A705FBF21CCBull, 12724013307ull,  5466324004ull}, {0xCF1A064084F03CDDull, 21279551510ull, 66514817340ull}, {0xBFDED892AC53DF17ull, 26753890726ull, 19331799135ull} } },
	/* Tiny: */
	// 16K: exponent lowered from 341749 to match the LL table above - see the note there.
	{    16,    334993ull, { {0x7BB940C6BA69A557ull, 33820231407ull,   554259665ull}, {0x06560315086BD3F7ull, 26053104486ull, 10919820362ull}, {0x548A3C6DD76818B4ull,  7989134075ull, 55990658645ull} } },
	{    18,    383521ull, { {0x55780FD8DC7467DAull, 23218470166ull, 68152686603ull}, {0x0D22D137224B1722ull, 32823276622ull,  6728794148ull}, {0x65452252B89A3D1Cull,   584268496ull, 27300607776ull} } },
	{    20,    425149ull, { {0xD3C192FF131CFC3Bull, 24519426320ull, 28595715402ull}, {0xCF0C17092AA78E04ull,  2271546708ull, 64056281496ull}, {0xE1F87989962DF48Eull, 26999099038ull, 52441645398ull} } },
	{    22,    466733ull, { {0x60DA090C844F8C53ull, 16872727324ull, 65402197126ull}, {0xA193F5A3E8ECB2DBull,   191717166ull, 21080627885ull}, {0xDCA9274F2B60D6AEull,  8835300280ull,  1994309235ull} } },
	{    24,    508223ull, { {0x104F46B5B27DA109ull, 30634543418ull, 10636054863ull}, {0xFF40B3BCD8A23424ull, 30297179510ull, 62834095876ull}, {0x760A533DA9DE9552ull, 21594588451ull, 56782339492ull} } },
	{    26,    549623ull, { {0xDC70DD5440FA2944ull, 28077075456ull, 53854953049ull}, {0x4CEAC7A3EC365345ull,  7870901997ull, 31305957738ull}, {0x2B967C9672B0E4DFull, 15934595368ull, 63873011872ull} } },
	{    28,    590963ull, { {0xECC45D40806A111Cull,  5787783130ull, 59666588997ull}, {0x4B8E8B5D4FA21D2Dull, 18930182921ull, 43534886672ull}, {0x876053199A486A8Full,  6807528947ull, 12093315482ull} } },
	{    30,    620671ull, { {0xC24B1456769E4274ull, 17690432198ull, 35081966237ull}, {0xCE472350A435347Full, 11821011500ull, 56757494275ull}, {0x90446D8AD83C003Dull, 21102066080ull, 14352801524ull} } },
	{    32,    673469ull, { {0xBD9646EE9AB18A7Aull, 26182028770ull, 59419684231ull}, {0x739B932AC594AA0Aull, 27600316683ull, 23680060816ull}, {0x0090EA7A76098D32ull, 10354482855ull, 28199252596ull} } },
	{    36,    755737ull, { {0xD3D7FCAAEC0D1CFAull, 16915465692ull, 12970156038ull}, {0x2ACB2B184E935C33ull,  2577059552ull, 25431200361ull}, {0xAD4F3FEAD246F78Dull, 11105939650ull, 27677803777ull} } },
	{    40,    837817ull, { {0x4BB1FE516DA56352ull, 14130534986ull, 57171707410ull}, {0xEDE384F60E7930DEull,  6782691233ull, 37080068160ull}, {0x985E59A168A2C374ull, 19638026482ull, 42674666120ull} } },
	{    44,    919729ull, { {0xBB36618A59F029BEull, 34052740788ull, 15139731592ull}, {0xAD419B6CE6F8A9B3ull, 25643929440ull,  3277180760ull}, {0xF1CCE9D2493ED0E7ull, 22901033162ull, 64906607173ull} } },
	{    48,   1001467ull, { {0xA750B4E8AEB33412ull, 14158218491ull, 67000020730ull}, {0x037EAC5E83798D97ull, 18831036867ull, 45448571503ull}, {0x8500430AFA74A003ull, 32712078146ull, 26108052951ull} } },
	{    52,   1083077ull, { {0x114B2898842D031Dull, 29992192737ull, 56153605976ull}, {0xC94D7EB86E333093ull, 25051877532ull, 36547212533ull}, {0x7B3B4B2B1E4AB4F1ull, 15083485543ull, 45190699824ull} } },
	{    56,   1164533ull, { {0xF3845BFD27BE17C0ull,  6122435706ull, 16830581570ull}, {0xEEA2A73E1B5B9F5Eull, 14009513529ull, 10409904152ull}, {0x8A1B59E0A1013082ull, 17983199887ull, 45703273488ull} } },
	{    60,   1245877ull, { {0xD3563072BBF5635Full, 26075147849ull, 59833238241ull}, {0x8228F9186BCCB825ull, 23336209236ull, 33753236087ull}, {0x8F50A4E950A208ECull, 10931878951ull, 43004788142ull} } },
	{    64,   1327099ull, { {0xA27D809BEA4B39EAull,  9126841940ull, 61797063350ull}, {0x5A458E090D0A11FBull, 12180510644ull, 38241257645ull}, {0xBAC955A84544EA74ull, 19644122492ull, 31588337102ull} } },
	{    72,   1489223ull, { {0x8115A8E974FE98BEull, 11713639178ull, 10466124455ull}, {0x853E9866ADE224FEull, 33773857851ull, 32975791386ull}, {0x30582D7F92A6D1FCull, 33748010249ull, 27388102096ull} } },
	{    80,   1650959ull, { {0x1D2DD2DF1933C0FCull,  6345481587ull, 37786169874ull}, {0x2D535BBF29F7CCD2ull,  4940281875ull, 42673535389ull}, {0xAF0A3BA384876D7Aull, 11399245247ull, 30073539441ull} } },
	{    88,   1812347ull, { {0x7FC9EA6769384320ull,  7891088336ull, 25044784554ull}, {0x0D1A4A0CD22AEB9Aull,  9596030110ull, 59365967842ull}, {0xA68AE2A59E471BE5ull, 15180142327ull, 52575114331ull} } },
	{    96,   1973431ull, { {0xB4CCA30966A4CE5Dull, 10270866356ull,   231429614ull}, {0xFCFC64781863674Eull, 23326776387ull, 52335987311ull}, {0x24EA8DEDBC00B415ull,  7671704365ull, 48042022252ull} } },
	{   104,   2134201ull, { {0x95DC857850180714ull, 11171528275ull, 64711382522ull}, {0x9FDC4093379BDB26ull, 18930952224ull,  1611454415ull}, {0xA141EA8967903F5Bull, 29876787665ull, 33823887927ull} } },
	{   112,   2294731ull, { {0x061CBC59DFB9CA06ull, 30425834940ull, 58336162616ull}, {0x580DF81D69FF6AD5ull,  8559569627ull, 10292910153ull}, {0x11BBBAD23995BB7Eull, 24990081881ull, 54500653284ull} } },
	{   120,   2455003ull, { {0x6580BD648772EDCEull, 13614650659ull, 27233253889ull}, {0x123237E17FF20692ull,  2520412521ull, 58497023977ull}, {0xF534CA2A0954221Bull, 16035573032ull, 55020965205ull} } },
	{   128,   2614999ull, { {0x61B3FF2749C421B2ull,  2127565925ull, 16135835978ull}, {0x5BF36C6CEA901199ull, 10377428760ull, 51455129205ull}, {0x44AE5B04991410FAull, 21353616283ull, 33587198015ull} } },
	{   144,   2934479ull, { {0xA322CF3BF0E43C86ull, 11064021322ull, 40809116502ull}, {0x556A5ADD65F0FB19ull, 11232143236ull, 16154650197ull}, {0x371C7434AB5079E1ull,  8183503318ull, 20346531393ull} } },
	{   160,   3253153ull, { {0xBE895574A3B5D29Dull,  4066068489ull, 27925792309ull}, {0x01972AEA521B5CDBull,  3673290729ull, 52399520094ull}, {0x37626B30822C90C2ull, 13476423895ull, 31936880647ull} } },
	{   176,   3571153ull, { {0xEB2F80B8B07B0C2Eull, 25525358118ull, 23794747344ull}, {0x669E15DC5325F9F3ull, 19996304981ull, 57830333278ull}, {0x20084A9830401673ull,  2415150132ull, 51845829949ull} } },
	{   192,   3888509ull, { {0x79FA4A9B6D077D31ull, 11817088595ull, 25793400384ull}, {0x986ED026065B3A3Dull, 28358614794ull, 61747377645ull}, {0xCD9CF17AA323A403ull, 25995389972ull, 16101059938ull} } },
	{   208,   4205303ull, { {0x20026FC75F1DACF2ull,   552886193ull, 35476382470ull}, {0x242488772DD4950Bull, 30174013897ull,  1712275816ull}, {0x370F8FD2CCB44245ull,  1046366655ull, 34353654023ull} } },
	{   224,   4521557ull, { {0xA5A3CA4D85A4DC25ull,  9322238657ull, 22846601560ull}, {0xD3046AC342DF5023ull,  1943060627ull, 46395479024ull}, {0xDCD16AAA39454FE8ull,  3893524834ull,  2191423213ull} } },
	{   240,   4837331ull, { {0x5E3C81457025A604ull, 12304143407ull, 29892018271ull}, {0x5E3C01108CBDE306ull, 28432606765ull, 35060019602ull}, {0xB82D80D8A8E662E0ull,  5053875088ull,  3674489982ull} } },
	/* Small: */
	{   256,   5152643ull, { {0x0A0ECD28374A3886ull, 10006324455ull, 31836113189ull}, {0xFAB1B0725803FC5Bull, 23503205738ull, 22955043669ull}, {0x25EB5A52ED298638ull, 21533519724ull, 56771934948ull} } },
	{   288,   5782013ull, { {0x8337D5DC89B9D7D8ull,  2750208646ull, 43710371927ull}, {0x81E025B2C36AF97Aull, 24587374922ull, 13476375540ull}, {0x7136299FEAE393A1ull,   873504035ull, 29264996801ull} } },
	{   320,   6409849ull, { {0xC1F07CFE2F8A2C90ull, 10288499049ull, 20419861489ull}, {0x962E7949F9A7E628ull, 15432666362ull, 30085592572ull}, {0x61E84019BC81B682ull, 17697124115ull, 46942817024ull} } },
	{   352,   7036339ull, { {0x336D9F3394B6F164ull, 17579907539ull, 13739842033ull}, {0x73AB57CC1CE38E7Cull, 30295988192ull, 23080433211ull}, {0x484554266231F919ull, 12854439638ull, 51687722348ull} } },
	{   384,   7661567ull, { {0x8CD5DBE23CC7D207ull, 27522372639ull,  4855853542ull}, {0x46453E1E483825B3ull, 26570117855ull,  8838577209ull}, {0x90838723D9A646F0ull, 19365339919ull, 54968311494ull} } },
	{   416,   8285659ull, { {0x2937D7BB53DB3A2Eull, 11180491559ull, 25143810934ull}, {0x453BB746F323DEAEull, 33021626783ull, 27443129753ull}, {0x4BAF1BA1324437A9ull,  7860885520ull, 59647517322ull} } },
	{   448,   8908723ull, { {0x547ADE1396F9C514ull, 18521157282ull, 59551009514ull}, {0x50092676FDE714A2ull, 16701877626ull, 43153619853ull}, {0x9E1092E438D8BCC8ull, 22087345475ull,  5454828580ull} } },
	{   480,   9530803ull, { {0x78D7C3BE6CEDAC01ull,  9241094902ull, 30808621041ull}, {0xC779524E4064A4B0ull, 18207111510ull, 33501852597ull}, {0x3EA6480E92D43A4Eull, 30247093504ull, 48234064574ull} } },
	{   512,  10151971ull, { {0x7145494EBE359D55ull, 23248741638ull, 48651777267ull}, {0x8BDB481C8392BFD5ull, 26285780620ull,  7866437445ull}, {0x08F52C235D33F535ull, 10426106456ull, 60796101403ull} } },
	{   576,  11391823ull, { {0xF9B279685D09CFCBull, 33118971289ull,  8380201274ull}, {0x631163D4E003D666ull, 15205345326ull, 56430348449ull}, {0xF001086F1B17E323ull, 14146155388ull, 43443184054ull} } },
	{   640,  12628613ull, { {0x19F38A1A24F47141ull, 28053480100ull, 63839732215ull}, {0x46CC84D00A6C3798ull,  7876783548ull, 52638210432ull}, {0x52ACFB11F83FB959ull, 28102345675ull, 48183960941ull} } },
	{   704,  13862759ull, { {0x7841B14AA240BC68ull,  9071998639ull,  8214384913ull}, {0x0518A8C7C3FB7B6Full,  9386753257ull,  4271506407ull}, {0xAB7F59730EAF000Cull, 25492803550ull, 39530850106ull} } },
	{   768,  15094403ull, { {0xD2BAF6916DE41B4Aull, 33907731243ull, 60082525243ull}, {0xE4780B94895718A8ull,  9102718496ull, 57395342555ull}, {0xA8AFFF234B1E3C32ull, 16763634198ull, 28601819201ull} } },
	{   832,  16323773ull, { {0xA87D786264D0EC8Aull, 12495933155ull, 37472327802ull}, {0xAE66B1040E98A5E8ull, 16343234311ull, 38946126334ull}, {0xCB0B755797CF128Bull, 10365202833ull, 20742591729ull} } },
	{   896,  17551099ull, { {0x59DAAE490AE3000Bull, 28683449829ull, 28452420814ull}, {0x766B2B663B520EF7ull,  2975453465ull, 42346868910ull}, {0x1CF5E66D07CD953Dull, 25387533318ull, 26555619006ull} } },
	{   960,  18776473ull, { {0xCDE871BF25E32E3Bull, 31673267310ull, 52228110774ull}, {0x5366B5BE07F98107ull, 23248985466ull, 26763145241ull}, {0x58DB393E9B69FE09ull,  1673827116ull, 65412337112ull} } },
	{  1008,  19694291ull, { {0x3269F541EF7CC8A6ull, 29615671988ull, 31266118728ull}, {0x14101BB972826897ull, 29572082564ull, 17483857015ull}, {0x6C5BD688EF1E435Aull, 28627823787ull, 31395841471ull} } },
	{  1024,  20000047ull, { {0xF804962A99E06D0Cull,  1860502464ull, 53057883331ull}, {0x89356E1C8F6F1E48ull, 22320943580ull, 35169637716ull}, {0x94C9EE9C64F737E4ull, 31567228626ull, 56393904459ull} } },
	{  1152,  22442237ull, { {0x0D9595BF361781F9ull, 20413575841ull, 37106981458ull}, {0xE5BFCB9E43A3E9F3ull, 20960264993ull, 64719249630ull}, {0x44515095B41E5606ull, 24782945059ull, 39032256339ull} } },
	{  1280,  24878401ull, { {0x2CBF037107A1847Dull, 22690755724ull, 56236025943ull}, {0x59F656025983667Bull,  5142037023ull, 11990415177ull}, {0x3A343F6424076489ull, 18282185034ull, 25811451519ull} } },
	{  1408,  27309229ull, { {0xBF16EFC49A336692ull, 31238875220ull, 58423375260ull}, {0xB3B79B9B95B76297ull, 26402154389ull, 62028968784ull}, {0x2E0C3A1000F7B0F9ull, 32941800112ull,   747986439ull} } },
	{  1536,  29735137ull, { {0x1C67BD358F25FE5Aull, 18399031066ull, 37515566273ull}, {0xF246C8AB58A1C74Eull, 21054258805ull, 47020117222ull}, {0x207FE2BADA1C43C5ull,  3284146171ull,  2281976028ull} } },
	{  1664,  32156581ull, { {0x98A7C4D249C14A4Full, 20144152830ull, 56678356879ull}, {0xE5AEA4A688D5928Cull, 27069838966ull, 37265104256ull}, {0xE63FD6C1CF930EB2ull, 23334182391ull, 19780994645ull} } },
	{  1792,  34573867ull, { {0xD42C4E48467FFFB7ull, 31980303049ull, 62848444803ull}, {0xE5C6F0D767DCBCB0ull, 26394307125ull, 19768489106ull}, {0xC8F429962FC0C412ull, 31086854861ull, 48294508690ull} } },
	{  1920,  36987271ull, { {0xFF48564F7201B487ull, 25019473293ull, 10999816574ull}, {0x432CACFAC7536F31ull, 23972386709ull, 39242248517ull}, {0xA5FDDBF4742D26EDull,  7858251857ull, 16067544118ull} } },
	/* 1984K is absent here for the same reason as in MersVec above: at 99% of pmax_rec it
	exceeds the roundoff limit. PRP mode does not rescue it - the Gerbicz carve-out in
	mers_mod_square.c only tolerates fracmax == 0.4375 exactly, and 1984K reaches 0.469 by
	iteration 27. */
	/* Medium: */
	{  2016,  38795051ull, { {0xF315A65EF536944Dull,  6457107705ull, 29772158836ull}, {0x04937E76B6A0743Eull,   657061276ull, 46718917963ull}, {0x9645E98048172C73ull, 21194191266ull,  6622938195ull} } },
	{  2048,  39397201ull, { {0x926CA6804251B3EEull, 28060637476ull, 49790249351ull}, {0x6489E97CBC5580AAull,  9625584894ull, 62826847344ull}, {0x053BC856B8BE4270ull,  4691188379ull, 60624374837ull} } },
	{  2304,  44207087ull, { {0x02BB72063670F51Bull, 12694994014ull, 31300999610ull}, {0xDB77D5DBFD8297EDull, 20254637099ull, 52711100645ull}, {0x391A0B2307926600ull, 33289407481ull, 33078655462ull} } },
	{  2560,  49005071ull, { {0xA58C6E638188B85Full, 30546989250ull, 52706842241ull}, {0xE2126248B4846CD6ull,   685992662ull, 35816889167ull}, {0xCA778F9AB26281B8ull, 11413212083ull,  1212979690ull} } },
	{  2816,  53792327ull, { {0xE5B6FD041C5C5B08ull, 16802279919ull, 45744609376ull}, {0x905C64E6B30CBBABull, 10202620340ull, 13224782271ull}, {0x056DDDAFC35968E5ull,  6286892553ull, 37514012293ull} } },
	{  3072,  58569809ull, { {0x7F39D5ED6103EBABull, 16756172503ull, 66487365574ull}, {0x8830F2A0B6737836ull,  2942497587ull, 46149388407ull}, {0x0CFE2DB14EEFBF07ull, 26575645314ull, 46479029624ull} } },
	{  3328,  63338459ull, { {0x984077364B7DC067ull, 31200355828ull, 53223232350ull}, {0xC460BCC10E7C4633ull, 28854750816ull, 17126512478ull}, {0x4E012FD2746144CAull, 28091592352ull,  9463381637ull} } },
	{  3584,  68098843ull, { {0x2629F428E8AAF210ull, 31208335732ull, 28724687211ull}, {0x27C14BD10BBCC373ull, 25428252468ull, 24335967243ull}, {0xFA54F0C508E93DFDull, 10745895462ull,  6297999612ull} } },
	{  3840,  72851621ull, { {0xC9790A9AE318D8A0ull,  7965585773ull, 38904230464ull}, {0xD40DA752D00A58B8ull,  3810739518ull,  7705774890ull}, {0x0ED03C062FF2A606ull,  2639280055ull, 37383026335ull} } },
	{  4032,  76411513ull, { {0x8B216FC51A83E9D4ull,  3785780084ull, 13910673773ull}, {0xEEE9A97321B02A55ull, 27833509665ull, 17286907743ull}, {0x59EE5B001E172D53ull, 11992392410ull, 41768930063ull} } },
	{  4096,  77597293ull, { {0x8A37C0FF09636A7Full,   830455861ull, 40725642853ull}, {0x525B3401B12A2878ull,  6322052778ull, 50560800498ull}, {0x7E130AB5C1CF9FC3ull,   821663107ull, 49875216353ull} } },
	{  4608,  87068977ull, { {0xAFD146065C8A2F8Aull,  3265972347ull, 27188046914ull}, {0xC3E83DF5C838746Dull,  9185368986ull, 65232442937ull}, {0x4273C31CB66A685Bull, 22667296906ull, 46963850727ull} } },
	{  5120,  96517019ull, { {0x3BBBD10EC4BD191Eull, 13411649980ull, 56736468345ull}, {0xB06AF4101E3CC028ull, 14290899010ull, 58971130200ull}, {0xDD87E6A5A509FFC2ull,  2239081373ull, 53398491455ull} } },
	{  5632, 105943723ull, { {0xA0204A10ADA1D777ull,   325219564ull, 48693854932ull}, {0x61D45F7DAFD716FCull,  2255330486ull, 33206674222ull}, {0x0818EBD02C01A08Eull, 31797592248ull, 31752563546ull} } },
	{  6144, 115351063ull, { {0x35C7DE3E3F3F8D94ull, 31618972943ull, 55520653728ull}, {0x956FB2D53BEC843Cull, 11148946878ull, 33245408201ull}, {0x4CAA4EBEB4EB4951ull, 11777136074ull, 25148258060ull} } },
	{  6656, 124740697ull, { {0x4681EC451768F31Aull, 12959366213ull, 18617894816ull}, {0x05DFD257F3AE1F02ull, 12757038996ull,  2260817322ull}, {0x1CC290E749E46688ull,  6693583950ull, 43197953245ull} } },
	{  7168, 134113933ull, { {0xE6A04B7C79535282ull, 31728172652ull, 58237681894ull}, {0x3D1CF94DCA031EA6ull,  6612981966ull, 36523212505ull}, {0x5AAB8CCA656621B2ull,  7673677458ull, 48483227415ull} } },
	{  7680, 143472073ull, { {0x6EAAFFBBB2B27868ull, 12622370397ull,  9274290901ull}, {0x513410FA3142A1ECull, 27159455539ull, 38629970432ull}, {0x1D3D8F16FA48CC4Cull, 27219308286ull, 15713263754ull} } },
	{  8064, 150481337ull, { {0x988E207BEFEA3767ull,  5594270556ull, 48103329966ull}, {0x6DEE1AB6AE908BE0ull, 20296669932ull,  3549037511ull}, {0xC529E8390C3A98FFull, 17111793530ull, 57799372334ull} } },
	{  8192, 152816047ull, { {0x55D755491E9A5BE7ull, 17408991436ull, 55204850562ull}, {0xA160152F199821D0ull, 23171738795ull, 32522593027ull}, {0x10447B5958C7153Dull, 25649892134ull, 63692031319ull} } },
	{  9216, 171465013ull, { {0x7FC9A3D6580A67DBull,  2493822844ull, 32653389776ull}, {0xEDBDBED649AC1C07ull, 31826896222ull, 51396833159ull}, {0x1259EFF4D4B88CE2ull, 20123348812ull, 61034401374ull} } },
	{ 10240, 190066777ull, { {0xC875BAE2D9D23F8Eull, 10787379418ull, 62215501884ull}, {0xD0534B8C3FD4FEBDull, 22561335508ull, 19377764663ull}, {0xD7B93BF968F0F50Full, 24193017740ull,  1698596575ull} } },
	{ 11264, 208626181ull, { {0x121330EF1C9C65D4ull, 15421852243ull, 16454197259ull}, {0x9342E60165C9515Bull, 21714755947ull,  9528514349ull}, {0xB73DA3A3DCFC2715ull, 18785773681ull,  5941932830ull} } },
	{ 12288, 227147083ull, { {0x939900344B3A9CF5ull, 10791587738ull, 51376518661ull}, {0x9B6A405153110744ull, 33911048215ull, 10244698095ull}, {0x372C128DE18F44A8ull, 22661022105ull, 28319883481ull} } },
	{ 13312, 245632679ull, { {0x77BAD267187DB572ull,  6978161239ull, 31566453664ull}, {0x843B2C80EFD985D4ull, 31638655555ull, 34886706969ull}, {0xFEA3E15FF92C0B9Eull, 25087739150ull, 65596702716ull} } },
	{ 14336, 264085733ull, { {0x3B6C5DD137A06F3Cull,  2041442582ull, 41068697072ull}, {0x1D4E6F465FB90F6Eull, 30561782032ull,  1263429588ull}, {0xAA93E30434811C8Dull,  2228362920ull,  8335956471ull} } },
	{ 15360, 282508657ull, { {0x006B5DC0A65002D1ull, 31937249556ull, 54892782386ull}, {0xCC239E0E7FCBC7E2ull, 22387326720ull, 24840066078ull}, {0x804B979EB89922BAull, 26535016499ull, 63049971720ull} } },
	/* Large: */
	{ 16128, 296307203ull, { {0x73782AF82FC82733ull, 13729942744ull,   888261611ull}, {0x71F4BB05A858A37Full, 20664320556ull, 48670317029ull}, {0x47D98FABF17D65A6ull, 28628803001ull, 44075037560ull} } },
	{ 16384, 300903377ull, { {0xE1FFB7FA51A666BDull, 16509353676ull, 33290659747ull}, {0x729F90E2F3D1C751ull, 11110715400ull, 57675528900ull}, {0xE584214AFA269421ull, 33543551870ull, 17530147104ull} } },
	{ 18432, 337615277ull, { {0x4EA0D844C4D4A158ull, 15144962431ull, 63334776550ull}, {0xB23CA173BE980CD5ull, 34244619245ull, 21356443084ull}, {0xBCE24CE8A48EF4C8ull, 18408960714ull, 40047346011ull} } },
	{ 20480, 374233309ull, { {0xAC8A22C76BFE8A7Dull, 30655495979ull, 20979915815ull}, {0xB31E512AD3D23426ull, 19514358995ull, 11856185197ull}, {0x38B9508197A2F880ull, 17914520610ull, 40675602543ull} } },
	{ 22528, 410766953ull, { {0xA5A013AD452E9CA1ull,  6158071328ull, 30004265076ull}, {0x5863D58C9141BAADull,  5535389685ull,  4594364305ull}, {0x6D0DA537655ADB8Full, 28534262546ull, 56406949849ull} } },
	{ 24576, 447223969ull, { {0xEC329D5F8EA6B575ull,  8127808506ull, 48282079888ull}, {0xBAD0E2BA110A8248ull,   551404710ull, 48950059099ull}, {0x294D8DA9F0957D69ull, 18477018631ull,  4404820879ull} } },
	{ 26624, 483610763ull, { {0x51652EAE126ACC75ull, 20340182567ull, 55729433233ull}, {0x184D46BA91B4286Dull, 31213394420ull, 54386141290ull}, {0x7AD715347087A95Dull, 29627983156ull, 55271838273ull} } },
	{ 28672, 519932827ull, { {0xE2C5CA7A92E9D9AFull, 10027203195ull, 55451827923ull}, {0x6154C17BA65CDE41ull,  1952185223ull,  7287620568ull}, {0x87268C55E4BCB257ull, 23433413895ull, 47801213689ull} } },
	{ 30720, 556194803ull, { {0xEA0DD84F89EC9475ull,  2640397683ull, 10711381600ull}, {0x9366059D474B5372ull, 26599065025ull, 33329252442ull}, {0x3D17BC75E5E3DDEFull, 32874051574ull, 57034690579ull} } },
	{ 32256, 583354309ull, { {0xA4FDA64D18534956ull,  4237149688ull, 18468049536ull}, {0x9EBDE5EE82EEF98Cull, 31112659920ull, 67001297502ull}, {0x5207B243FDCF23E0ull, 10383241874ull,  5510104834ull} } },
	{ 32768, 592400713ull, { {0xA4869F5FE9F96DBDull, 19624228853ull, 26960586543ull}, {0x092EC7F7DA96A330ull, 20551131024ull, 16345984908ull}, {0x38C8047BB23D3146ull, 18285343891ull, 62090151768ull} } },
	{ 36864, 664658101ull, { {0x6DB632AA8386525Bull,  9946879119ull, 35779904199ull}, {0xCFA85C70B49A5B3Full, 14532066374ull, 10923711144ull}, {0x680471EBEF0500BCull, 29423921028ull, 21769143331ull} } },
	{ 40960, 736728527ull, { {0x999B28F81B1B37C0ull, 15281289408ull, 12055047400ull}, {0x851D858E64D2D7DEull, 15017284283ull,  6105199500ull}, {0x2022E24AC582ABDFull, 26611160419ull, 12727750935ull} } },
	{ 45056, 808631029ull, { {0xC6E167CAB66F6C66ull, 24733824729ull, 55248890737ull}, {0x7FE8B4A8C80520CDull, 26074748676ull, 17574876945ull}, {0x1BD35D3BB502A327ull,  7929585559ull, 13807068803ull} } },
	{ 49152, 880380937ull, { {0xBE4EDE9750058245ull,  1628233733ull, 63365088770ull}, {0xF855B49E2A5653E2ull,  7420489469ull, 44867201251ull}, {0xB98AA627050B671Aull, 10196185952ull,  1461018327ull} } },
	{ 53248, 951990961ull, { {0xCDCEB6E9A3CF5747ull, 13166317856ull, 46957323254ull}, {0x1EC13F17D33FC1F0ull, 30008301556ull, 19194697819ull}, {0x91827F71C70B72E2ull,  6915899554ull, 51031186257ull} } },
	{ 57344,1023472049ull, { {0x428763AC63EEBB06ull,  4046036533ull, 65887115399ull}, {0x9819D4EECD27A260ull,  2725007656ull, 27008383182ull}, {0x0B9FF561BB7E6A8Eull, 27229975800ull, 68594865215ull} } },
	{ 61440,1094833457ull, { {0xD8419FF6C0F1BBE0ull,  1663876259ull, 34786957257ull}, {0x2A79788D7D8D853Bull, 20881114859ull, 33590133948ull}, {0x2D3034F9BEFD96D5ull,  2175887418ull, 16970800813ull} } },
	/* Huge: */
	{ 64512,1148280899ull, { {0xBD84BC3E7B1B5168ull, 26153528747ull, 59333271514ull}, {0xC5BFDF8A2CB3F693ull, 16523424038ull, 63717443661ull}, {0xA35FDC2709E632B6ull, 24513036701ull, 63768892633ull} } },
	{ 65536,1154422469ull, { {0xAAB3EFACD88A662Bull, 26039506574ull, 45258467308ull}, {0x87F03641E5099466ull, 25332961414ull,  7351785838ull}, {0x86DB0F2F4BAD3C49ull, 16274048549ull,  6230328190ull} } },
	{ 73728,1295192531ull, { {0x3BAF3BC0752028D9ull,  4211191061ull, 51953675126ull}, {0x68FFB65A8C503E09ull,   853646730ull, 46847505695ull}, {0x9A3A32D518235558ull, 28640651783ull, 60021760688ull} } },
	{ 81920,1435594063ull, { {0xD82818EBA048F96Bull, 21792288552ull,  4377678832ull}, {0x6D1C00BFBDBF149Dull,  9445100631ull, 33666710731ull}, {0xAA0955DB9FDCF46Bull, 13596604580ull, 25301057637ull} } },
	{ 90112,1575664327ull, { {0x58D1239FD059A4F8ull, 12304115580ull, 30716590173ull}, {0x2814038A97AE97CCull,  9524737017ull, 15912568827ull}, {0x26411AAEE59BEEE1ull, 15430865120ull, 23447457690ull} } },
	{ 98304,1715433593ull, { {0x57A172DCCD2EE1D7ull, 25480868995ull, 49711514149ull}, {0x7C8F53896E698F56ull, 25601216241ull, 42142784040ull}, {0xFADB6FB65137C7D5ull, 19601576971ull, 39412145439ull} } },
	{106496,1854927187ull, { {0x486D5D472C8709ABull, 14633517060ull, 40932458729ull}, {0x0E943A8B1F79FD20ull, 12688214829ull, 45722472141ull}, {0xB151664BFADD763Dull, 21328624280ull, 45916160772ull} } },
	{114688,1994166553ull, { {0x9BB7700EE5CDE109ull, 10767069752ull,  8690473675ull}, {0x0F71DFE0EFD32425ull, 32071871976ull, 46471885412ull}, {0xD20983BBCF9629D1ull,  8673194724ull, 41079194227ull} } },
	{122880,2133169847ull, { {0x7263704CA252CDE9ull,  7710505240ull, 18410885168ull}, {0xE1BAF8C71ABA2CC8ull,  3136921144ull, 32646191646ull}, {0x7D41A3301D47FF18ull, 27032574263ull, 35262914411ull} } },
	{129024,2259875809ull, { {0xD16A21D0CCD1BA08ull, 16056490547ull, 31298947161ull}, {0x6B7C80CE7EBE6E6Full, 19826134227ull, 67476290679ull}, {0x956ECDDC97547364ull, 22986260359ull,  2782566817ull} } },
	{131072,2271952979ull, { {0xFFE0E4DF7FD7FAECull,  1530112110ull, 53817108279ull}, {0x93C5B0CE313870C0ull, 31219892341ull, 31299332267ull}, {0x849BD4A5675F663Eull,   726382843ull, 10088066537ull} } },
	{147456,2548912547ull, { {0x7D2D8AA2142CD95Bull, 24212415531ull, 26910488088ull}, {0xE627D737C6E89160ull, 27272479613ull,  5250198923ull}, {0x1D961CFC5709F821ull,  4028956298ull, 58061154091ull} } },
	{163840,2825137853ull, { {0x6255A8E02B1F9D48ull,  4165259275ull, 35679096787ull}, {0xC6E0AE336EEF12EAull, 10019116751ull, 57959979587ull}, {0x4C4C78C01550BE00ull,  1906071539ull, 10935925236ull} } },
	{180224,3100703087ull, { {0x6EEE9192972E88A2ull, 18106701259ull,  1635197396ull}, {0x2AF37FDE0E97CFCDull, 13425594844ull, 54301911364ull}, {0x2C5D03CC382B929Eull, 31248909857ull,   943615707ull} } },
	{196608,3375668707ull, { {0x00124C86AC2947C9ull,  1350920834ull,   820732868ull}, {0x51482853235C5D4Aull, 11632657006ull, 37145958981ull}, {0x48664A9734EF98FFull, 14354675120ull, 37155046436ull} } },
	{212992,3650084989ull, { {0x655587C5D1E4513Dull, 29674015839ull, 27034193333ull}, {0xBE240FF0620CC4F5ull, 26113504070ull, 33366619317ull}, {0xC1218855BAB2B236ull,  3102722305ull, 24916772871ull} } },
	{229376,3923994593ull, { {0xD51F8A5CC2DD556Eull, 24029109428ull, 36330668849ull}, {0x03062CC2B846B01Full, 20889303231ull, 47316885863ull}, {0xE6ABB8FCF353E1CAull, 24032927196ull, 56067326232ull} } },
	{245760,4197433843ull, { {0x2CB934C8DA3E9E23ull,    24837159ull, 67972435271ull}, {0xADAC13C86CAC1CF0ull,  9851335015ull, 65922109237ull}, {0x7E21E74771408F57ull,  7612020878ull, 33976469217ull} } },
/* Larger require -shift 0: */
	/* Egregious: */
	{258048,4446690749ull, { {0x7D83BC7314C916A1ull, 27910998376ull, 10327818692ull}, {0x48437CF76FF738A1ull,  2251155826ull, 46664793544ull}, {0xB9EB8244AA71CA34ull,  6396416325ull, 44070207212ull} } },
	{262144,4515590323ull, { {0xDE7862897CD105BFull, 21557688136ull, 29278800678ull}, {0x30D73086B6105D1Full, 20232133740ull, 59224902277ull}, {0xE316D09F2E979A50ull, 10883916443ull, 64276537399ull} } },
	{294912,5065885219ull, { {0xA15CDEAE4FC92E54ull, 20335930910ull, 52111577615ull}, {0x133664A631632D45ull, 20591955046ull, 42769026159ull}, {0xC82EEC66302E5000ull,  3317222100ull, 36827261876ull} } },
	{327680,5614702259ull, { {0xDABCCE581960C77Full,  4689167975ull, 50989438199ull}, {0x87C97E6EED2B589Aull, 27322442898ull, 15652409285ull}, {0x9CC804F606377555ull, 23666383555ull, 42308573038ull} } },
	{360448,6162190477ull, { {0x88D57AD02E7FF9D1ull,  7797896964ull, 12206810510ull}, {0xADB0099298870D26ull, 20666677448ull, 40607129181ull}, {0x060E32E4F99DB03Aull,  4426388067ull, 19496433760ull} } },
	{393216,6708471481ull, { {0xCD3F2653386B4DBEull, 22145685109ull, 13282277364ull}, {0xC07AE9C793CC9972ull,  7820473289ull, 36542560545ull}, {0x4F87F5437569B811ull, 25933083524ull, 58613510266ull} } },
	{425984,7253646773ull, { {0xD5D121BDF5018829ull, 30237874639ull, 67733314617ull}, {0x2BEEEE0D5232A019ull, 18665265380ull, 49335857603ull}, {0x335A601EC75C92EDull, 23260402625ull, 40445799615ull} } },
	{458752,7797801821ull, { {0x333B7307DDA3110Aull, 23952486516ull, 67975815006ull}, {0xAAA5EFCF1B0E0EF9ull, 14138180408ull, 58965694844ull}, {0xD62DC8E3798E370Cull, 31379881170ull, 16859019734ull} } },
	{491520,8341009997ull, { {0x7A1E78170754616Cull, 22444555974ull, 65923732615ull}, {0x36CC092B06465361ull, 17144097022ull, 56268753289ull}, {0xE3CA58A33408A688ull, 31069437328ull, 59768470156ull} } },
	{516096,8747833277ull, { {0xE80C399BC5CEE653ull, 33232953733ull, 36454273905ull}, {0x7013C6C871B45511ull, 34192271378ull, 46415098318ull}, {0x69EAAFDC0A4A8899ull,  3984759976ull, 63074449813ull} } },
	{524288,8883334793ull, { {0x5C0B0B38853ED94Aull, 13054644171ull, 59702653729ull}, {0x644A9A3BEF70E59Eull, 34063554627ull, 9998692731ull}, {0xC88B06710BCE2AEDull, 13697640865ull, 36006572918ull} } },
	/* Brobdingnagian: */
	/* Godzillian: */
	{     0,         0ull, { {0x0ull, 0ull, 0ull}, {0x0ull, 0ull, 0ull}, {0x0ull, 0ull, 0ull} } }
};

/* PARI/GP script for generating more FFT-length/maxP entries in the above table uses condensed code from given_N_get_maxP():

Bmant = 53;
AsympConst = 0.6;
ln2inv = 1.0/log(2.0);
N = [some starting power of 2, e.g. 128M --> m = 2^27]
currMult = 8; // <-- cycle through the supported FFT lengths starting with m
N *= currMult/(currMult-1); N/1024	// <-- Get Kdoubles form of N
ln_N=log(1.0*N);lnln_N=log(ln_N);l2_N=ln2inv*ln_N;lnl2_N=log(l2_N);l2l2_N=ln2inv*lnl2_N;lnlnln_N=log(lnln_N);l2lnln_N=ln2inv*lnlnln_N;Wbits=0.5*(Bmant-AsympConst-0.5*(l2_N+l2l2_N)-1.5*(l2lnln_N));maxExp2=Wbits*N;i=round(maxExp2-0.5)
[Now increment i if even, then iterate until TRUE:]
i-=2;isprime(i)
*/

struct testFerm{
	int fftLength;		/* FFT length in K (i.e. 4 means an array of 4K doubles) */
	uint32 Fidx;			/* Fermat number index */
	struct res_triplet	res_t[3];	/* 100,1000 and 10000-iteration SH-residue triplets */
};

/* Array of 100-iteration reference values for Fermat self-tests. Only allow Fidx >= 14: */
#define FermArrayIdxOffset		14	/* Amount to subtract from m to get the prestored residues for F_m */
#define numFerm		20
struct testFerm FermVec[numFerm+1] =
{
/*                                       100-iteration residues:                                  1000-iteration residues:                                    10000-iteration residues:              */
/* FFTlen(K) Fidx               Res64           mod 2^35-1      mod 2^36-1               Res64           mod 2^35-1      mod 2^36-1                   Res64           mod 2^35-1      mod 2^36-1     */
/*   ------- ----          ----------------     -----------     -----------         ----------------     -----------     -----------              ----------------     -----------     -----------   */
	/*                                    [%34359738367  ][%68719476735  ]                         [%34359738367  ][%68719476735  ] */
//	{     2,  13u, { {0xC8FC67EA3A1AC788ull, 29592689237ull, 35156594447ull}, {0xBE489C2CF00D582Aull,  3108135315ull, 47125592449ull}, {0x0ull, 0ull, 0ull} } },
	{     2,  14u, { {0xDB9AC520C403CB21ull,   342168579ull, 59244817440ull}, {0xF111F12732CCCB0Full, 24848612524ull, 66609820796ull}, {0x78738D068D641C2Cull, 12664273769ull, 29297626750ull} } },
	{     2,  15u, { {0x3B21A6E55ED13454ull, 28379302213ull, 15546218647ull}, {0x4784657F2A36BE74ull,   617376037ull, 44891093359ull}, {0x589BFE53458FFC14ull, 12200390606ull, 46971422957ull} } },
	{     4,  16u, { {0xAAE76C15C2B37465ull, 20013824731ull,  2261076122ull}, {0x42CC2CBE97C728E6ull, 30814966349ull, 44505312792ull}, {0xEED00D8AE6886440ull, 19057922301ull, 53800020279ull} } },
	{     8,  17u, { {0xFFA16CDC8C87483Cull, 20917337408ull, 26110327818ull}, {0x43CAB295FFB2661Full, 18197605796ull,  9842643677ull}, {0x5C7B0049549D4174ull,  8923959253ull, 40303785249ull} } },
	{    16,  18u, { {0x7C6B681485EB86DBull,  5745147782ull, 50521157289ull}, {0x8193BD41931E9DE8ull, 19662968587ull, 51102742548ull}, {0x9D6A242467D28700ull, 12912307491ull, 23293425575ull} } },
	{    32,  19u, { {0x529E54642A813995ull, 17797950508ull, 32039741221ull}, {0xE24EAE4B153EE86Bull, 11155350666ull, 49866866361ull}, {0x787FABD98DD5FEC0ull, 10784283812ull, 50254721650ull} } },
	{    64,  20u, { {0x64629CED6E218018ull,  8485981669ull, 53977437340ull}, {0xA380121F6FD26B2Aull, 15876203498ull, 36314727556ull}, {0x352CB92DABA82A8Bull,  6625203514ull, 20044302250ull} } },
	{   128,  21u, { {0x1DE0171591038250ull, 33758422990ull,  8269940507ull}, {0x1B331FBB41AF33D7ull, 17971032338ull,  2929392342ull}, {0x2E7F9D30EAFC7D47ull, 28599205675ull, 44913594527ull} } },
	{   256,  22u, { {0x9201143390F3828Dull,  1749100092ull, 46602233256ull}, {0x831B378050449ABAull, 28624520321ull, 13422949203ull}, {0x4380A384A80C079Eull, 30799637462ull, 32805936529ull} } },
	{   512,  23u, { {0x9C3F8E29B397B32Bull,  1094055486ull, 13316822657ull}, {0xBD642EA0479D8FF0ull, 31625967305ull, 57187857233ull}, {0xC0F18B226C20AE50ull, 31325111828ull, 10029614864ull} } },
	{  1024,  24u, { {0xDB9F01963ED9DC8Bull, 27887793041ull, 13169874547ull}, {0x40F2DECE9C351236ull,  9074286032ull, 38590877049ull}, {0x84FEE61771F20003ull, 19739002855ull, 42109658313ull} } },
	{  2048,  25u, { {0x376C33921E5F675Full, 13022327996ull, 46818697393ull}, {0xA51F8577A407CB75ull,  9865976783ull, 35171498411ull}, {0x2B1D829E05C85CA3ull, 27914095914ull, 58025822027ull} } },
	{  4096,  26u, { {0xA42BECD80DAEC4CBull, 10087739060ull, 25252768685ull}, {0xECC9408A7295401Dull,  5904751941ull, 58967745948ull}, {0x0C054D0376BD8E9Eull, 24761357761ull, 23215069147ull} } },
	{  8192,  27u, { {0xFB69E377519D8CE6ull, 15449775614ull, 51221672039ull}, {0x24898E3BEB59DCE6ull, 24957168001ull,  2072452827ull}, {0x443DE289690070EDull, 30674247970ull, 29955017069ull} } },
	{ 16384,  28u, { {0xA4FF6F8C3CB38B85ull, 18933356966ull, 30899345457ull}, {0x8B451AF25E8CC50Eull,   674652743ull, 39963850167ull}, {0x0F38D26B35C6794Cull,  7003106751ull, 60469235270ull} } },
	{ 32768,  29u, { {0xAFBF110B593E26F6ull, 32666279868ull, 18995112582ull}, {0xA6B643FF24C6ADC1ull, 15753158767ull, 13965270144ull}, {0xB194096866F68C59ull, 19667273394ull,  3552165634ull} } },
	{ 65536,  30u, { {0x68B1BDA5D6BAE04Bull,  3347054148ull, 47892955488ull}, {0x361F30024AF9FE26ull, 26693502373ull, 67933083515ull}, {0x3A70D98DA3ED809Aull, 10877397803ull, 41746600776ull} } },
	{131072,  31u, { {0x00C36B4AB38FC326ull, 12487821860ull, 64847210796ull}, {0x243D46185B4FAAC8ull, 14946978930ull, 42870390813ull}, {0xDD3651B25892F424ull,  6237393494ull, 22880395670ull} } },
	{262144,  32u, { {0xFB5A3146BE2CA886ull, 33629944997ull, 19559359478ull}, {0x0479E68514EAD529ull,    59701496ull, 58397447084ull}, {0x78CD466FDDA4F156ull,  5752278548ull, 18141301956ull} } },
	{524288,  33u, { {0x25D9822BD1555EB9ull, 10052071893ull, 20645266428ull}, {0xACF521F811129C9Eull, 25612341094ull, 61523429244ull}, {0x269405A9B18B3310ull,  4910011908ull,  2895484666ull} } },
	{     0,   0u, { {0x0ull, 0ull, 0ull}, {0x0ull, 0ull, 0ull}, {0x0ull, 0ull, 0ull} } }
};

/* v21: Cross-case bookkeeping for the self-test analogue of the stalled-iteration check in ernstMain().
A self-test case runs a single checkpoint, so it has no earlier interval of its own to compare against;
instead compare across cases, where a case is (exponent, iteration count). The radix sets of one case, and
reruns of the same case at other FFT lengths, compute the same quantity and must agree - they are
deliberately not flagged. Two genuinely different cases colliding in 64 bits is a ~2^-64 event, so a hit
means a run that returned another case's residue rather than computing its own.
Most valuable in new-data mode, where there is no reference row to catch it: that is exactly how the
reference tables are generated, so a stall there would be baked in as ground truth forever.
The FFT length is kept only to name the earlier case in the report, it is not part of the key: a
production roundoff retry re-runs the same exponent at a larger length, which must not be called a
duplicate of the first. */
#define SELFTEST_RES64_MAX	4096
static struct { uint64 res, expo; uint32 fftlen, iters; } selftest_res64_seen[SELFTEST_RES64_MAX];
static uint32 selftest_n_res64_seen = 0;

/* Returns TRUE (after reporting both cases) if Res64 was already returned by a different case: */
static int selftest_res64_is_repeat(uint64 Res64, uint64 expo, uint32 fftlen, uint32 iters)
{
	uint32 ii;
	for(ii = 0; ii < selftest_n_res64_seen; ii++) {
		if(selftest_res64_seen[ii].res != Res64) continue;
		// Same exponent and iteration count: a sibling radix set (or another FFT length) agreeing. Expected.
		if(selftest_res64_seen[ii].expo == expo && selftest_res64_seen[ii].iters == iters) continue;
		fprintf(stderr, "  ***   Duplicate-Res64 Error   ***\n");
		fprintf(stderr, " Res64 %016" PRIX64 " was already returned by a different case:\n", Res64);
		fprintf(stderr, "   this   : FFT %u K, exponent %" PRIu64 ", %u iterations\n", fftlen, expo, iters);
		fprintf(stderr, "   earlier: FFT %u K, exponent %" PRIu64 ", %u iterations\n", selftest_res64_seen[ii].fftlen, selftest_res64_seen[ii].expo, selftest_res64_seen[ii].iters);
		fprintf(stderr, " Distinct cases cannot share a residue by chance - suspect a stalled computation.\n");
		return TRUE;
	}
	return FALSE;
}

static void selftest_res64_record(uint64 Res64, uint64 expo, uint32 fftlen, uint32 iters)
{
	if(selftest_n_res64_seen < SELFTEST_RES64_MAX) {
		selftest_res64_seen[selftest_n_res64_seen].res    = Res64;
		selftest_res64_seen[selftest_n_res64_seen].expo   = expo;
		selftest_res64_seen[selftest_n_res64_seen].fftlen = fftlen;
		selftest_res64_seen[selftest_n_res64_seen].iters  = iters;
		selftest_n_res64_seen++;
	}	// Table full: stop recording, but keep checking against what we have.
}

/* Return the argument following the command-line flag whose index in argv[] is nargs-1, advancing nargs past it.
If the flag is the last argument, argv[nargs] is the NULL terminator: passing that to snprintf("%s") or atoll()
is undefined behavior, and stepping nargs past it makes the parsing loop read beyond the end of argv[]. */
static const char *next_arg_value(char *argv[], int *nargs, const char *flag)
{
	const char *arg = argv[*nargs];
	if(arg == NULL) {
		fprintf(stderr, "*** ERROR: Command-line flag '%s' requires a value, but none was given.\n", flag);
		fprintf(stderr, "Please refer to the help.txt file for the full list of command line options.\n");
		exit(EXIT_FAILURE);
	}
	(*nargs)++;
	return arg;
}

/***************************************************************************************
Main program: User-argument parsing, self-testing and production-run dispatch.
By way of reference, here is the complete list of currently supported assignment types
and related params as per the PrimeNet v5 API - Mlucas supports only a subset of these:

	struct work_unit {        // One line from the worktodo file
		int    work_type;    // Type of work to do
		char    assignment_uid[33]; // Primenet assignment ID
		char    extension[9];    // Optional save file extension
		double    k;        // K in k*b^n+c
		unsigned long b;    // B in k*b^n+c
		unsigned long n;    // N in k*b^n+c
		signed long c;        // C in k*b^n+c
		unsigned long minimum_fftlen;// Minimum FFT length to use.  Zero means default fftlen.
		double    sieve_depth;    // How far it has been trial factored
		double    factor_to;    // How far we should trial factor to
		int    pminus1ed;    // TRUE if has been P-1 factored
		double    B1;        // ECM, P-1, P+1 - Stage 1 bound
		double    B2;        // ECM, P-1, P+1 - Stage 2 bound
		double    B2_start;    // P-1 - Stage 2 start
		int    nth_run;    // P+1 - 1 for start 2/7, 2 for start 6/5, 3+ for random start
		unsigned int curves_to_do; // ECM - curves to try
		double    curve;        // ECM - Specific curve to test (debug tool)
		double    tests_saved;    // Pfactor - primality tests saved if a factor is found
		unsigned int prp_base;    // PRP base to use
		int    prp_residue_type; // PRP residue to output -- see primenet.h
		int    prp_dblchk;    // True if this is a doublecheck of a previous PRP
		int    cert_squarings; // Number of squarings required for PRP proof certification
		char    *known_factors;    // ECM, P-1, P+1, PRP - list of known factors
		char    *comment;    // Comment line in worktodo.txt
	}
***************************************************************************************/
int 	main(int argc, char *argv[])
{
	int		retVal=0;
	uint64	Res64, Res35m1, Res36m1;
	char	stFlag[STR_MAX_LEN];
	uint64	i64arg, expo = 0, lo,hi;
	uint32	iarg = 0, iters = 0, k = 0, maxFFT, findex = 0;
	double	darg;
	int		new_cfg = FALSE;
	int		i,j, idum, nargs, scrnFlag, maxAllocSet = FALSE, nbufSet = FALSE;
	int		start = -1, finish = -1, modType = 0, testType = 0, selfTest = 0, userSetExponent = 0, xNum = 0, xRow = 0;
	/* v21: '-s c' coverage sweep - see the block which fills sweepVec[] below for the rationale. */
	int		sweepMode = 0, nsweep = 0, nSelfTestFlag = 0;
	uint32	sweepVec[64];
#ifdef MULTITHREAD
	// Vars for mgmt of mutually exclusive arg sets; 'core' is specifically for hwloc-including builds:
	int		nthread = 0, cpu = 0, core = 0;
#endif
	char *cptr = 0x0;
	int		quick_self_test = 0, quick_fallback = 0, fftlen = 0, radset = -1;
	char	quick_estr[STR_MAX_LEN] = "";	// The production exponent a quick self-test is run for (the test itself changes ESTRING)
	// v21: State used to guarantee the remedial-timing-self-test retry loop below makes progress:
	uint32	selftest_fftlen_prev = 0, selftest_count = 0;
	uint32 numrad = 0, rad_prod = 0, rvec[10], rvec2[10];	/* Temporary storage for FFT radices */
	double	runtime,/* wruntime, */ runtime_best,wruntime_best, tdiff;	// v20: w-prefixed are weighted by associated ROEs
	double	roerr_avg = 0, roerr_max = 0;
	int		radix_set, radix_best, nradix_set_succeed, nradix_set_skipped, nradix_set_tried;

	uint32 mvec_res_t_idx = 0;	/* Lookup index into the res_triplet table */
	int have_ref = FALSE;		/* Is there a reference residue for this iteration count? */
	uint32 new_data;
	/* v21: Self-test failure accounting. Prior to v21 the -s/-iters paths always returned 0, so no
	caller - the CI self-test steps in particular - could tell a clean sweep from one in which every
	radix set at an FFT length errored out. See the summary block at DONE: for the exit-code contract. */
	uint32 nfail_wrong = 0;		/* #cases which returned a demonstrably wrong answer: a residue */
								/* mismatch vs. the reference tables, an inter-radix-set consensus */
								/* break, or an identically-zero residue */
	uint32 nfail_unusable = 0;	/* #FFT lengths for which too few radix sets were usable to write */
								/* a .cfg entry, i.e. lengths the sweep claimed but did not test */
	uint32 ncase_pass = 0;		/* #(FFT length, radix set) cases which ran and gave the right answer */
	uint32 ncase_skip = 0;		/* #cases which did not run, or ran and gave the wrong answer */
	uint32 nfft_done = 0;		/* #FFT lengths for which a .cfg entry was written */
	uint64 cur_expo = 0;	// Exponent (Mersenne) or index (Fermat) of the current self-test case
	struct res_triplet new_res = {0ull,0ull,0ull};
	struct testMers*MvecPtr = MersVec;	// Set this to point at either MersVec (the default) or MvecPRP, depending on test type

/* Enable this and set upper loop bound appropriately to regenerate a quick list of primes
just below the upper limit for each FFT lengh in some subrange of the self-tests:
*/
#if 0
	// Note this is 32-bit only!
	for(i = 68; i < numTest; i++) {
		j = given_N_get_maxP(MersVec[i].fftLength << 10);
		if((j&1) == 0) --j; 	// make sure it's odd
		for(;;) {
			if(is_prime(j)) {
				fprintf(stderr, "%10u\n",j);
				break;
			}
			j -= 2;
		}
	}
	exit(0);
#endif

	// In 32-bit Linux, may need to up the stacklimit from the defaults
	// to avoid SIGSEGV faults during the alloc-heavy self-test suites.
	set_stacklimit_restart(argv);
	fprintf(stderr, "\n    Mlucas %s\n", VERSION);
	fprintf(stderr, "\n    %s\n\n", HOMEPAGE);

#ifdef macintosh
	argc = ccommand(&argv);			/* Macintosh CW */
#endif
	// v18: Enable access to argc/argv outside main():
	global_argv = argv;

	ASSERT((MersVec[numTest-1].fftLength != 0) &&  (MersVec[numTest].fftLength == 0), "numTest != MersVec allocated size!");
	ASSERT((MvecPRP[numTest-1].fftLength != 0) &&  (MvecPRP[numTest].fftLength == 0), "numTest != MvecPRP allocated size!");
	ASSERT((FermVec[numFerm-1].fftLength != 0) &&  (FermVec[numFerm].fftLength == 0), "numFerm != FermVec allocated size!");

	/*...check that various data types are of the assumed length
	and do some other basic sanity checks:
	*/
	Mlucas_init();

	/* Uncomment this and the print statement inside the given_N_get_maxP
	function to see the full list of maxP's for all supported FFT lengths: */
  #if 0
	get_default_fft_length(PMAX);
  #endif

	scrnFlag = 0;	/* Do Not echo output to stddev */
	// Currently only primality-test and PRP modes supported - init to former by default, switch to PRP if -prp flag set:
	testType = TEST_TYPE_PRIMALITY;

	/******** command-line-argument processing while() loop: ********/
	nargs = 1;
	while(argv[nargs])
	{
		snprintf(stFlag, sizeof(stFlag), "%s", next_arg_value(argv, &nargs, stFlag));
		if(nargs > argc) {	// == no longer applies since e.g. -prp requires no numeric arg and can come last:
			fprintf(stderr, "*** ERROR: Unterminated command-line option or malformed argument.\n");
			print_help();
		}

		if(stFlag[0] != '-') {
			fprintf(stderr, "*** ERROR: Illegal command-line option '%s'\n", stFlag);
			print_help();
		}

		if(STREQ(stFlag, "-h")) { print_help(); }

		/* Mersenne self-test: requires a user-set exponent, FFT length or one of the supported -s arguments below: */
		if(STREQ(stFlag, "-s"))
		{
			// Each -s argument overwrites start/finish, so a second one would silently discard the first:
			if(nSelfTestFlag) {	// Bad user input: report it and exit cleanly, as for a bad -fft or -radset
				fprintf(stderr,"ERROR: only one -s option may be given per run.\n");	exit(EXIT_FAILURE);
			}
			nSelfTestFlag = TRUE;
			selfTest = TRUE;
			snprintf(stFlag, sizeof(stFlag), "%s", next_arg_value(argv, &nargs, stFlag));
			for(;;) {
				if(STREQ(stFlag, "a") || STREQ(stFlag, "all")) {	/* all, which really means all the non-Huge-and-larger sets */
					start = 0; finish = numTeensy + numTiny + numSmall + numMedium + numLarge;
					break;
				}
				/* v21: coverage sweep over the legal FFT lengths which have no row in the reference-
				residue table above and which therefore no other -s tier can ever reach - see the
				sweepVec[]-filling block further down for why this needs no new reference data. */
				if(STREQ(stFlag, "c") || STREQ(stFlag, "cover") || STREQ(stFlag, "coverage")) {
					sweepMode = TRUE; start = 0; finish = 0;	/* finish set once sweepVec[] is built */
					break;
				}

				finish = 0;

				start = finish; finish += numTeensy;
				if(STREQ(stFlag, "tt") || STREQ(stFlag, "teensy"))	/* teensy   */
					break;
				start = finish; finish += numTiny;
				if(STREQ(stFlag, "t") || STREQ(stFlag, "tiny"))		/* tiny   */
					break;
				start = finish; finish += numSmall;
				if(STREQ(stFlag, "s") || STREQ(stFlag, "small"))	/* small  */
					break;
				start = finish; finish += numMedium;
				if(STREQ(stFlag, "m") || STREQ(stFlag, "medium"))	/* medium */
					break;
				start = finish; finish += numLarge;
				if(STREQ(stFlag, "l") || STREQ(stFlag, "large"))	/* large  */
					break;
				start = finish; finish += numHuge;
				if(STREQ(stFlag, "h") || STREQ(stFlag, "huge") || STREQ(stFlag, "xl"))		/* huge   */
					break;
				start = finish; finish += numEgregious;
				if(STREQ(stFlag, "e") || STREQ(stFlag, "egregious") || STREQ(stFlag, "xxl"))
					break;
				start = finish; finish += numBrobdingnagian;
				if(STREQ(stFlag, "b") || STREQ(stFlag, "brobdingnagian") || STREQ(stFlag, "xxxl"))
					break;
				start = finish; finish += numGodzillian;
				if(STREQ(stFlag, "g") || STREQ(stFlag, "godzillian") || STREQ(stFlag, "gojira"))
					break;

				fprintf(stderr, "*** ERROR: Illegal argument '%s' to -s flag\n", stFlag);
				print_help();
			}
			modType  = MODULUS_TYPE_MERSENNE;
		}

		else if(STREQ(stFlag, "-maxalloc"))	// maxalloc arg is max %-of-available-mem to use
		{
			ASSERT(nbufSet == FALSE, "Only one of -maxalloc and -pm1_s2_buf flags may be used!");
			snprintf(stFlag, sizeof(stFlag), "%s", next_arg_value(argv, &nargs, stFlag));
			darg = strtod(stFlag,&cptr);
			// Must be > 0:
			ASSERT((darg > 0), "maxalloc (%%-of-available-mem to use) argument must be > 0 ... halting.");
			// Max-%-of-RAM-to-use currently stored in MAX_RAM_USE ... later will multiply by (available system RAM in MB):
			MAX_RAM_USE = darg;
			maxAllocSet = TRUE;
			printf("INFO: User specified -maxalloc: will use up to %u%% of available system RAM.\n",MAX_RAM_USE);
		}

		else if(STREQ(stFlag, "-pm1_s2_nbuf"))	// pm1_s2_nbuf arg is max %-of-available-mem to use
		{
			ASSERT(maxAllocSet == FALSE, "Only one of -maxalloc and -pm1_s2_buf flags may be used!");
			snprintf(stFlag, sizeof(stFlag), "%s", next_arg_value(argv, &nargs, stFlag));
			darg = strtod(stFlag,&cptr);
			// Must be > 0:
			ASSERT((darg > 0), "pm1_s2_nbuf argument must be integer ... halting.");
			// Max-%-of-RAM-to-use currently stored in MAX_RAM_USE ... later will convert to floating-fraction and multiply by (available system RAM in MB):
			PM1_S2_NBUF = darg;
			nbufSet = TRUE;
			printf("INFO: User specified -pm1_s2_nbuf = %u.\n",PM1_S2_NBUF);
		}

		else if(STREQ(stFlag, "-iters"))
		{
			snprintf(stFlag, sizeof(stFlag), "%s", next_arg_value(argv, &nargs, stFlag));
			i64arg = atoll(stFlag);
			// Must be < 2^32:
			ASSERT(!(i64arg>>32), "#iters argument must be < 2^32 ... halting.");
			iters = (uint32)i64arg;
		}

		else if(STREQ(stFlag, "-fft") || STREQ(stFlag, "-fftlen"))
		{
			snprintf(stFlag, sizeof(stFlag), "%s", next_arg_value(argv, &nargs, stFlag));
			// v20: default is still integer-FFT-length in Kdoubles, but add support for [float]M,
			// where floating-point arg must be exactly representable, such that [float]*2^10 is integer:
			i64arg = -1ull;
			darg = strtod(stFlag,&cptr);
			if(strlen(cptr)) {
				if(STREQ(cptr,"M") || STREQ(cptr,"m")) // add lower case m KK 2026-07-12 as a stopgap until a full case-insensitive teatment for all user cmd line input is implemented
					i64arg = darg*1024;
				else if(STREQ(cptr,"K") || STREQ(cptr,"k")) // add lower case k KK 2026-07-12, see above comment
					i64arg = darg;
				else {
					fprintf(stderr,"ERROR: FFT-length argument = %s: the only non-numeric suffixes allowed are K and M, or the lowercase equivalents k and m\n",stFlag);
					exit(EXIT_FAILURE);
				}
			} else
				i64arg = darg;
			// Must be in range [MIN_FFT_LENGTH_IN_K,MAX_FFT_LENGTH_IN_K], def'd in Mdata.h:
			// v21: a bad -fft argument is a *user input* error, same as the out-of-range -radset handled
			// further down - report it and exit cleanly rather than ASSERT, which aborts with a core dump:
			if(i64arg < MIN_FFT_LENGTH_IN_K || i64arg > MAX_FFT_LENGTH_IN_K) {
				sprintf(cbuf  , "ERROR: FFT-length argument = %" PRIu64 ", must be in range [%u,%u]K\n",i64arg,MIN_FFT_LENGTH_IN_K,MAX_FFT_LENGTH_IN_K);
				fprintf(stderr,"%s", cbuf);	exit(EXIT_FAILURE);
			}
			fftlen = (uint32)i64arg;	// Note this is the REAL-vector FFT length
			if((i = get_fft_radices(fftlen, 0, 0x0, 0x0, 0)) != 0) {
				sprintf(cbuf  , "ERROR: FFT length %d K not available.\n",fftlen);
				fprintf(stderr,"%s", cbuf);	exit(EXIT_FAILURE);
			}
			// If user has supplied a set of complex-FFT radices, their product must equal half the real-FFT length:
			if(rad_prod) { ASSERT((rad_prod>>9) == fftlen,"Product of user-supplied set of complex-FFT radices must equal half the real-FFT length!"); }
		}

		/* v19.1: Enhance the -radset flag to take either an index into the big table in get_fft_radices(),
		or an actual set of comma-separated FFT radices? If the expected -radset[whitespace]numeric arg-pair
		is immediately followed by a comma, assume it's a set of radices, read those in, check whether said
		set is supported and if so, set radset to the corresponding table-index numeric value: */
		else if(STREQ(stFlag, "-radset"))
		{
			snprintf(stFlag, sizeof(stFlag), "%s", next_arg_value(argv, &nargs, stFlag));

			// Check if it's a comma-separated actual set of complex-FFT radices:
			char_addr = stFlag;
			cptr = strchr(char_addr,',');
			if(!cptr) {	// It's a radix-set index
				// A bad index is a user input error, like a bad -fft argument above: report it and exit
				// cleanly. (atoll() would read non-numeric text as index 0 and silently run that set.)
				i64arg = strtoull(stFlag,&cptr,10);
				if(cptr == stFlag || *cptr != '\0' || stFlag[0] == '-' || i64arg >= 20) {
					fprintf(stderr,"ERROR: radix-set index argument = %s: must be an integer in [0,19], or a comma-separated set of radices\n",stFlag);
					exit(EXIT_FAILURE);
				}
				radset = (uint32)i64arg;
			} else {	// It's a set of complex-FFT radices
				// One pass over the comma-separated list, bounding the count as we go: stFlag is
				// STR_MAX_LEN bytes, so a user-supplied -radset arg can hold hundreds of tokens while
				// rvec[]/rvec2[] hold ten, and the radix-product and FFT-length checks further down
				// only run once every store has been made - far too late to prevent the overflow.
				// The last token has no trailing comma, so the loop handles it and then exits.
				// Derive the capacity from the array itself so the bound cannot drift from it:
				const uint32 max_rad = sizeof(rvec)/sizeof(rvec[0]);
				numrad = 0;
				for(;;) {
					cptr = strchr(char_addr,',');
					if(cptr) {	// Copy substring into cbuf and null-terminate:
						strncpy(cbuf,char_addr,(cptr-char_addr));	cbuf[cptr-char_addr] = '\0';
					} else {	// A properly formatted radix-set arg ends with ',[numeric]':
						strcpy(cbuf,char_addr);
					}
					// Convert current radix to long and sanity-check:
					i64arg = atoll(cbuf);	ASSERT(!(i64arg>>12), "user-supplied radices must be < 2^12 ... halting.");
					if(numrad >= max_rad) {
						sprintf(cbuf  , "ERROR: -radset argument specifies more than the %u complex-FFT radices supported.\n",max_rad);
						fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf);
					}
					rvec[numrad++] = (uint32)i64arg;
					if(!cptr) break;
					char_addr = cptr+1;
				}
				if(numrad < max_rad) { rvec[numrad] = 0; }	// Null-terminate the vector just for aesthetics, if there is room for a terminator
				// Compute the radix product and make sure it's < 2^30, constraint due to the (fftlen < 2^31) one:
				rad_prod = 1; i64arg = 1ull;
				for(i = 0; i < numrad; i++) {
					i64arg *= rvec[i];	ASSERT(!(i64arg>>30), "Product of complex-FFT radices supplied via -radset argument must be < 2^32 ... halting.");
				}
				rad_prod = (uint32)i64arg;
				// If user has supplied a real-FFT length (in Kdoubles) via -fftlen, product of the complex-FFT radices must equal half that value:
				if(fftlen) {
					ASSERT((rad_prod>>9) == fftlen,"Product of user-supplied set of complex-FFT radices must equal half the real-FFT length!");
				} else {
					fftlen = rad_prod>>9;	// If user supplies fftlen via cmd-line arg after -radset, that's OK,
								// we'll overwrite fftlen with user-supplied value and repeat the above check then
				}
				// Now loop over the available radix sets for this FFT length and see if we find a match,
				// in which case j holds #radices and rvec2[] holds the corresponding radices on return.
				// Note that get_fft_radices takes real-FFT length in terms of Kdoubles:
				i = 0;
				while(!get_fft_radices(fftlen, i++, (uint32 *)&j, rvec2, (int)max_rad)) {	// 0-return means radset index is in range
					if(j != numrad) continue;
					// #radices matches, see if actual complex radices do
					for(j = 0; j < numrad; j++) {
						if(rvec[j] != rvec2[j]) break;
					}
					if(j == numrad) {	// i -= 1 here to undo post-increment in above get_fft_radices() call
						radset = i-1; break;
					}
				}
				// The init-value of radset -1 getting overwritten with something >= 0 means success:
				ASSERT(radset >= 0, "User-supplied set of complex-FFT radices not supported.");
			}
		}

		else if(STREQ(stFlag, "-shift"))
		{
			snprintf(stFlag, sizeof(stFlag), "%s", next_arg_value(argv, &nargs, stFlag));
			i64arg = atoll(stFlag);
			// Must be < 2^32, though store in a uint64 for later bignum-upgrades:
			ASSERT(!(i64arg>>32), "shift argument must be < 2^32 ... halting.");
			RES_SHIFT = i64arg;
		}

		// v20: Add p-1 support:
		else if(STREQ(stFlag, "-b1"))
		{
			snprintf(stFlag, sizeof(stFlag), "%s", next_arg_value(argv, &nargs, stFlag));
			i64arg = atoll(stFlag);
			// Must be < 2^32:
			ASSERT(!(i64arg>>32), "P-1 Stage 1 bound must be < 2^32 ... halting.");
			B1 = (uint32)i64arg;
			ASSERT(testType != TEST_TYPE_PRP, "b1-argument implies P-1 factoring; that and PRP-test types not simultaneously specifiable.");
			testType = TEST_TYPE_PM1;
		}
		else if(STREQ(stFlag, "-b2")) {
			snprintf(stFlag, sizeof(stFlag), "%s", next_arg_value(argv, &nargs, stFlag));
			// Allow Stage 2 bounds to be > 2^32:
			B2 = atoll(stFlag);
			ASSERT(testType != TEST_TYPE_PRP, "b2-argument implies P-1 factoring; that and PRP-test types not simultaneously specifiable.");
			testType = TEST_TYPE_PM1;
		}
		else if(STREQ(stFlag, "-b2_start")) {
			snprintf(stFlag, sizeof(stFlag), "%s", next_arg_value(argv, &nargs, stFlag));
			// Allow Stage 2 bounds to be > 2^32:
			B2_start = atoll(stFlag);
			ASSERT(testType != TEST_TYPE_PRP, "b2_start-argument implies P-1 factoring; that and PRP-test types not simultaneously specifiable.");
			testType = TEST_TYPE_PM1;
		}

		else if(STREQ(stFlag, "-nthread"))
		{
		#ifndef MULTITHREAD
			ASSERT(0,"Multithreading must be enabled in build to permit -nthread argument!");
		#else
			ASSERT(cpu == FALSE && core == FALSE,"Only one of -nthread, -cpu and -core flags permitted!");
			snprintf(stFlag, sizeof(stFlag), "%s", next_arg_value(argv, &nargs, stFlag));
			i64arg = atoll(stFlag);
			// Must be < 2^32:
			ASSERT(!(i64arg>>32), "nthread argument must be < 2^32 ... halting.");
			NTHREADS = (uint32)i64arg;
			nthread = TRUE;
			// Use the same affinity-setting code here as for the -cpu option, but simply for the first
			// NTHREADS cores of this process's inherited CPU-affinity mask (= cores [0:NTHREADS-1] unless
			// that mask has been restricted by taskset/numactl/systemd/a batch scheduler):
			setDefaultAffinity(NTHREADS);
		#endif
		}

		else if(STREQ(stFlag, "-cpu"))
		{
		#ifndef MULTITHREAD
			ASSERT(0,"Multithreading must be enabled in build to permit -cpu argument!");
		#else
			ASSERT(nthread == FALSE && core == FALSE,"Only one of -nthread, -cpu and -core flags permitted!");
			snprintf(stFlag, sizeof(stFlag), "%s", next_arg_value(argv, &nargs, stFlag));
			parseAffinityString(stFlag);
			cpu = TRUE;
		#endif
		}

	#if INCLUDE_HWLOC
		else if(STREQ(stFlag, "-core"))
		{
		#ifndef MULTITHREAD
			ASSERT(0,"Multithreading must be enabled in build to permit -core argument!");
		#else
			ASSERT(cpu == FALSE && nthread == FALSE,"Only one of -nthread, -cpu and -core flags permitted!");
			snprintf(stFlag, sizeof(stFlag), "%s", next_arg_value(argv, &nargs, stFlag));
			NTHREADS = parseAffinityTriplet(stFlag,TRUE);	// 2nd-arg = TRUE: Use hwloc-generated topology, via '-core lo:hi[:threads_per_core]'
			if(NTHREADS > MAX_THREADS) {
				fprintf(stderr,"ERROR: NTHREADS [ = %d] must not exceed those of available logical cores = 0-%d!\n",NTHREADS,MAX_THREADS-1);
				exit(EXIT_FAILURE);
			}
			// parseAffinityTriplet() only fills in CORE_SET, so make the same inherited-mask check as for -cpu:
			warnCoreSetOutsideAffinityMask();
			core = TRUE;
		#endif
		}
	#endif // endif(INCLUDE_HWLOC?)

		/******************************************************************************************/
		/* MAKE SURE ALL OTHER FLAG-PROCESSING SECTIONS SET userSetExponent TO A NONZERO VALUE!!! */
		/******************************************************************************************/

		else if(STREQ(stFlag, "-m") || STREQ(stFlag, "-mersenne"))
		{
			snprintf(stFlag, sizeof(stFlag), "%s", next_arg_value(argv, &nargs, stFlag));
			expo = atoll(stFlag);
			userSetExponent = 1;
			// Use 0-pad slot in MvecPtr[] to store user-set-exponent data - that can point to either MersVec
			// or MvecPRP. if -prp is invoked after the -m {+int} flag, at that point copy any exponent set
			// here from MersVec[numTest].exponent to MvecPRP[numTest].exponent :
			MvecPtr[numTest].exponent = expo;
			start = numTest; finish = start+1;
			modType = MODULUS_TYPE_MERSENNE;
		}

		else if(STREQ(stFlag, "-prp"))	// This flag optionally takes a numeric base arg, and trips us into PRP-test mode
		{
			if(nargs < argc) {
				snprintf(stFlag, sizeof(stFlag), "%s", argv[nargs++]);
				if(isdigit((unsigned char)stFlag[0])) {
					// Range-check the full-width parse *before* narrowing: testing PRP_BASE+1 == 0
					// afterwards only catches a value whose low 32 bits happen to be 0xFFFFFFFF,
					// so e.g. -prp 4294967297 silently became base 1:
					const uint64 prp_base64 = strtoull(stFlag,0x0,10);
					if(prp_base64 > 0xFFFFFFFFull) {
						snprintf(cbuf,sizeof(cbuf), "*** ERROR: Numeric arg to -prp flag, '%s', overflows uint32 field.\n", stFlag);
						ASSERT(0,cbuf);
					}
					PRP_BASE = (uint32)prp_base64;
				}
				else
					--nargs;
			}
			// Use 0-pad slot in MvecPRP[] to store user-set-exponent data:
			ASSERT(MvecPtr == MersVec,"-prp flag invoked, but MvecPtr does not reflect the default MersVec init-value!");
			MvecPtr = MvecPRP;
			if(MersVec[numTest].exponent) {
				MvecPtr[numTest].exponent = MersVec[numTest].exponent;
				MersVec[numTest].exponent = 0ull;
			}
			if(!PRP_BASE)	// If user has not (yet) specified base, default = 3; if -base comes later in cmd-line, it will override
				PRP_BASE = 3;
			modType = MODULUS_TYPE_MERSENNE;
			testType = TEST_TYPE_PRP;
		}

		else if(STREQ(stFlag, "-base"))
		{
			snprintf(stFlag, sizeof(stFlag), "%s", next_arg_value(argv, &nargs, stFlag));
			i64arg = atoll(stFlag);
			PRP_BASE = (uint32)i64arg;
		}

		else if(STREQ(stFlag, "-f") || STREQ(stFlag, "-fermat"))
		{
			snprintf(stFlag, sizeof(stFlag), "%s", next_arg_value(argv, &nargs, stFlag));
			i64arg = atoll(stFlag);
			// Must be < 2^32:
			ASSERT(!(i64arg>>32), "Fermat-number-index argument must be < 2^32 ... halting.");
			findex = (uint32)i64arg;
			/* Make sure the Fermat number index is in range: */
			if(findex < 13 || findex > 63) {
				fprintf(stderr, " Fermat number index must be in the range [13,63].\n");
				return ERR_EXPONENT_ILLEGAL;
			}
			userSetExponent = 1;
			FermVec[numFerm].Fidx = findex;
			start = numFerm; finish = start+1;
			modType = MODULUS_TYPE_FERMAT;
		}

		else
		{
			fprintf(stderr, "*** ERROR: Unrecognized flag %s.\n", stFlag);
			print_help();
		}
	}	/* end of command-line-argument processing while() loop */

#ifdef MULTITHREAD
	// Say what the selected logical CPUs are in physical terms (cores, threads per core) and what the
	// cache sizes are, and warn if SMT siblings were selected without -core asking for that: what
	// '-cpu 0:3' means depends on the OS's and vendor's logical-CPU numbering, and scaling reports
	// are not comparable without this.
	if(cpu || nthread || core) report_cpu_topology(core);
#endif

	// Nov 2020: Sanity-check any p-1 bounds:
	if(testType == TEST_TYPE_PM1) {
		ASSERT((modType == MODULUS_TYPE_MERSENNE || modType == MODULUS_TYPE_FERMAT) && userSetExponent, "P-1 in command-line mode requires a Mersenne or Fermat-number modulus to be specified via '-m [int]' or '-f [int]'.");
		CMDLINE_B1 = B1; CMDLINE_B2 = B2; CMDLINE_B2_START = B2_start;	// Save as given, before pm1_check_bounds() adjusts them
		pm1_check_bounds();
	}

	// The coverage sweep picks its own FFT lengths, exponents and radix sets, and indexes the Mersenne
	// reference table: any of -fft, -radset, -m or -f would either be ignored or leave start/finish
	// pointing at a single-case slot, so that the sweep runs nothing and still reports success.
	if(sweepMode) {
		if(fftlen || radset != -1 || userSetExponent || modType != MODULUS_TYPE_MERSENNE) {
			fprintf(stderr,"ERROR: -s c cannot be combined with -fft, -radset, -m or -f.\n");	exit(EXIT_FAILURE);
		}
	}

	if(!modType)
		modType = MODULUS_TYPE_MERSENNE;

	// v21: Keep the MODULUS_TYPE global in sync with our local modType - main() itself calls
	// get_default_fft_length(), which needs to know whether to use the Mersenne-mod or the
	// Fermat-mod schedule of supported FFT lengths. (ernstMain() re-sets the global from its
	// own mod_type argument on each call, and for workfile-driven runs from the workfile entry.)
	MODULUS_TYPE = modType;

	// Now that have determined the modType, copy any user-set FFT length into the appropriate field:
	if(fftlen) {
		/* Don't set userSetExponent here, since -fftlen can be invoked without an explicit exponent */
		if(modType == MODULUS_TYPE_FERMAT) {
			FermVec[numFerm].fftLength = fftlen;
			start = numFerm; finish = start+1;
		} else {
			MvecPtr[numTest].fftLength = fftlen;
			start = numTest; finish = start+1;
		}
	}
	// If user has specified a radix set, make sure an FFT length has also specified:
	if(radset != -1) {
		if(modType == MODULUS_TYPE_FERMAT)
			iarg = FermVec[numFerm].fftLength;
		else
			iarg = MvecPtr[numTest].fftLength;

		if(iarg == 0) {
			sprintf(cbuf  , "*** ERROR: Must specify a valid FFT length on command line before -radset argument!\n");
			fprintf(stderr,"%s", cbuf);	exit(EXIT_FAILURE);	// v21: bad user input - clean error exit, not ASSERT/abort+core
		}

		/* Make sure it's a valid radix set index for this FFT length: */
		if((i = get_fft_radices(iarg, radset, (uint32 *)&idum, 0x0, 0)) != 0) {
			if     (i == ERR_FFTLENGTH_ILLEGAL)
				sprintf(cbuf  , "ERROR: FFT length %d K illegal!\n", iarg);
			else if(i == ERR_RADIXSET_UNAVAILABLE)
				sprintf(cbuf  , "ERROR: radix set index %d for FFT length %d K exceeds maximum allowable of %d.\n",radset, iarg, idum-1);
			else
				sprintf(cbuf  , "ERROR: Unknown error-code value %d from get_fft_radices(), called with radix set index %d, FFT length %d K\n",i,radset, iarg);

			// v21: an out-of-range radix set for this build is a *user input* error (e.g. SIMD builds offer
			// fewer radix sets per FFT length than scalar ones, since the small-leading-radix carry routines
			// are scalar-only) - report it and exit cleanly rather than ASSERT, which aborts with a core dump:
			fprintf(stderr,"%s", cbuf);	exit(EXIT_FAILURE);
		}

	}

	// Use selfTest == TRUE or -iters (in the single-FFT-length-timing case) to differentiate between timing-test and production runs.
	// In fact it eases the logic to explicitly set selfTest = TRUE whenever iters is set (but not nec. the converse), so do that here:
	if(iters) selfTest = TRUE;

	// A user-specified self-test exponent (-m) or Fermat index (-f) is stored in the empty 0-pad slot of
	// MvecPtr[]/FermVec[], whose reference residues are 0. The residue-verification path (below) then treats
	// it as brand-new data (new_data = TRUE) and never checks the computed residues against the built-in
	// reference table - even when the exponent/index + FFT length exactly match a tabulated entry (the bogus
	// "Non-default exponent" warning is the symptom). For Fermat numbers, -f is the only way to run the
	// self-test, so their residues were never verified at all (see #98/#123). If the user-specified
	// exponent/index and FFT length match a reference-table entry, redirect the self-test to that entry so
	// the residues are actually verified against the tabulated values.
	// Not for p-1, whose stage 1 residue has nothing in common with the tabulated primality-test ones:
	if(selfTest && userSetExponent && testType != TEST_TYPE_PM1) {
		if(modType == MODULUS_TYPE_FERMAT) {
			for(i = 0; i < numFerm; i++) {
				if(FermVec[i].Fidx == FermVec[numFerm].Fidx && FermVec[i].fftLength == FermVec[numFerm].fftLength) {
					start = i; finish = i+1; userSetExponent = 0; break;
				}
			}
		} else {
			for(i = 0; i < numTest; i++) {
				if(MvecPtr[i].exponent == MvecPtr[numTest].exponent && MvecPtr[i].fftLength == MvecPtr[numTest].fftLength) {
					start = i; finish = i+1; userSetExponent = 0; break;
				}
			}
		}
	}

	if(modType == MODULUS_TYPE_MERSENNE && !selfTest)
	{
		if(userSetExponent) {
			ASSERT(start > 0, "userSetExponent = TRUE but self-test starting-index unset!");
			sprintf(cbuf, "ERROR: Production-run-mode [-iters not invoked] does not allow command-line\nsetting of exponent - that must be read from the %s file.\n",WORKFILE);
			ASSERT(0,cbuf);
		} else if(start == -1) {
			start = numTest; finish = start+1;
		}
		if(radset != -1) {
			sprintf(cbuf, "ERROR: Production-run-mode [-iters not invoked] allows command-line setting of\nFFT length, but not the radix set - that must be read from the mlucas.cfg file.\n");
			ASSERT(0,cbuf);
		}
	ERNST_MAIN:
		if((retVal = ernstMain(modType,testType,0,MvecPtr[start].fftLength,0,0,0,&Res64,&Res35m1,&Res36m1,scrnFlag,&runtime)) != 0)
		{
			printMlucasErrCode(retVal);

			/* If need to run a timing self-test at a particular FFT length, do that and then try again... */
			if((retVal & 0xff) == ERR_RUN_SELFTEST_FORLENGTH) {
				quick_self_test = TRUE;
				snprintf(quick_estr, sizeof(quick_estr), "%s", ESTRING);
				selfTest = TRUE;
				k = (uint32)(retVal >> 8);
				if((i = get_fft_radices(k, 0, 0x0, 0x0, 0)) != 0) {
					sprintf(cbuf, "ERROR: FFT length %d K not available.\n",k);
					fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf);
				}
				/* v21: The cfg-file entry a remedial self-test writes is permanent, so a repeat request
				for a length we have already self-tested means this retry cycle is making no progress -
				bail with a diagnostic rather than spinning forever. A legitimate second request always
				names a different (larger) length, e.g. one reached via roundoff-triggered FFT upsizing.
				The self-test counter is a belt-and-braces bound in case some path we have not foreseen
				manages to cycle over two or more alternating lengths:
				*/
				if(k == selftest_fftlen_prev) {
					sprintf(cbuf, "ERROR: A timing self-test at FFT length %u K has already been run in this session, yet the\n"
						"production run still finds no entry for that length in %s. Refusing to loop.\n"
						"Please check that %s is writeable and contains exactly one valid entry for %u K,\n"
						"or generate one manually via a '-fft %u -iters 100' self-test.\n", k,CONFIGFILE,CONFIGFILE,k,k);
					fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf);
				}
				if(++selftest_count > 16) {
					sprintf(cbuf, "ERROR: %u remedial timing self-tests have been run in this session, the latest for FFT\n"
						"length %u K, and the production run still cannot start. Refusing to loop - please check %s.\n", selftest_count,k,CONFIGFILE);
					fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf);
				}
				selftest_fftlen_prev = k;

				/* v21: Run the remedial self-test using the modulus type the failed production run
				actually used - previously this was unconditionally forced to MODULUS_TYPE_MERSENNE,
				so for a workfile-driven Fermat assignment the self-test wrote mlucas.cfg while the
				missing entry was in fermat.cfg, and the retry re-requested the same length forever:
				*/
				modType = MODULUS_TYPE;
			/**** IF POSSIBLE, USE ONE OF THE STANDARD TEST EXPONENTS HERE, SO CAN CHECK RES64s!!! ****/
				if(modType == MODULUS_TYPE_FERMAT) {
					for(i = 0; i < numFerm; i++) {
						if((uint32)FermVec[i].fftLength == k) {
							userSetExponent = 0;
							start = i; finish = start+1;
							break;
						}
					}
					if(i == numFerm) {
						userSetExponent = 1;
						/* For a Fermat-mod run ESTRING holds the Fermat-number index, not the binary exponent: */
						FermVec[numFerm].Fidx = (uint32)convert_base10_char_uint64(ESTRING);
						FermVec[numFerm].fftLength = k;
						start = numFerm; finish = start+1;
					}
				} else {
					for(i = 0; i < numTest; i++) {
						if((uint32)MvecPtr[i].fftLength == k) {
							userSetExponent = 0;
							start = i; finish = start+1;
							break;
						}
					}
					if(i == numTest) {
						userSetExponent = 1;
						MvecPtr[numTest].exponent = convert_base10_char_uint64(ESTRING);
						MvecPtr[numTest].fftLength = k;
						start = numTest; finish = start+1;
					}
				}
				goto TIMING_TEST_LOOP;
			}
			/* ...Otherwise barf. */
			else {
				fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf);
			}
		} else {
			fprintf(stderr, "\n  Done ...\n\n");
			exit(EXIT_SUCCESS);
		}
	}
	/* If user specified iters and FFT length but no exponent, get default Mersenne exponent for that FFT length: */
	else if(modType == MODULUS_TYPE_MERSENNE)
	{
		if(MvecPtr[start].exponent == 0)
		{
			i = MvecPtr[start].fftLength;
			ASSERT(i > 0                  ,"Require i > 0                  ");
			ASSERT(i <=MAX_FFT_LENGTH_IN_K,"Require i <=MAX_FFT_LENGTH_IN_K");

			// If FFT length is not represented in reference-residue array, find nearest prime <= 0.99*given_N_get_maxP(FFT length):
			for(j = 0; j < numTest; j++) {
				if(i == MvecPtr[j].fftLength) break;
			}
			// v21: the not-found test used to be (i != MvecPtr[j].fftLength), which can never be true:
			// on fall-through j == numTest, and MvecPtr[numTest] is the scratch slot into which the
			// -fft argument was just copied, so MvecPtr[j].fftLength == i by construction. The effect
			// was that this whole auto-pick-an-exponent branch was dead and `-fft L -iters N` for an L
			// absent from the reference table exited with "nor user-supplied command-line exponent"
			// instead of running - which is precisely why the 17 legal FFT lengths that have no table
			// row (all the 31*2^k and 63*2^k ones) had never been self-tested by anybody. The
			// equivalent loop ~30 lines above, in the ERR_RUN_SELFTEST_FORLENGTH handler, gets this
			// right with (i == numTest); match it.
			if(j == numTest) {
				hi = (99*given_N_get_maxP(i<<10)/100) | 0x1;	// Make sure starting value is odd. v21: Cut to 99% of pmax_rec
				lo = hi - 1000;	if(lo < PMIN) lo = PMIN;
				for(expo = hi; expo >=lo; expo -= 2) {
					if(isPRP64(expo)) {
						MvecPtr[numTest].exponent = expo;
						break;
					}
				}
				if(expo < lo || lo >= hi) {
					fprintf(stderr, "ERROR: unable to find a prime in the interval %" PRIu64 " <= x <= %" PRIu64 ".\n", lo, hi);
					ASSERT(0,"0");
				}
			} else {	/* Use the corresponding entry of MvecPtr: */
				start = j; finish = start+1;
			}
		}
		/* If user specified exponent but no FFT length, get default FFT length for that exponent: */
		else if(MvecPtr[numTest].exponent && (MvecPtr[numTest].fftLength == 0))
			MvecPtr[numTest].fftLength = get_default_fft_length((uint64)(MvecPtr[numTest].exponent));
	}
	else if(modType == MODULUS_TYPE_FERMAT)
	{
		if(FermVec[start].Fidx == 0) {
			i = FermVec[start].fftLength;
			ASSERT(i > 0                  ,"Require i > 0                  ");
			ASSERT(i <=MAX_FFT_LENGTH_IN_K,"Require i <=MAX_FFT_LENGTH_IN_K");

			if(i > FermVec[numFerm-1].fftLength)	/* Computing a new-largest entry? */
				FermVec[numFerm].Fidx = (i << 4);
			else {	/* Find the corresponding entry of FermVec: */
				for(lo = 0; lo < numFerm; lo++) {
					if(FermVec[lo].fftLength >= i) {
						start = lo; finish = start+1;	/* Using >= here allows for non-power-of-2 FFT lengths */
						break;
					}
				}
				if(lo >= numFerm) {
					fprintf(stderr, "ERROR: unable to find FFT length %d K in the Reference Residue table.\n", i);
					ASSERT(0,"0");
				}
			}
		}
		/* If user specified exponent but no FFT length, get default FFT length for that exponent: */
		else if(findex && (FermVec[numFerm].fftLength == 0))
			FermVec[numFerm].fftLength = get_default_fft_length((uint64)1 << findex);
	} else{
		ASSERT(0,"modType not recognized!");
	}

TIMING_TEST_LOOP:

	if(selfTest) {
		fprintf(stderr, "\n           Mlucas selftest running.....\n\n");
		// v21: is_prime()/next_prime() self-test - see util.c. Costs ~1 ms, and only self-test runs pay it:
		ASSERT(test_is_prime() == 0, "test_is_prime() returns nonzero!");
		/* We have precomputed 100, 1000 and 10000-iteration residues for the predefined self-test exponents: */
		if( userSetExponent && (modType == MODULUS_TYPE_MERSENNE) ) {
			fprintf(stderr, "\n********** Non-default exponent - you will need to manually verify that the residue **********");
			fprintf(stderr, "\n********** triplets output for this self-test match for all FFT radix combinations! **********\n\n");
		} else if( iters && (iters != 100) && (iters != 1000) && (iters != 10000) ) {
			fprintf(stderr, "\n********** #Iters not one of [100,1000,10000] - you will need to manually verify that  **********");
			fprintf(stderr, "\n********** residue triplets output for self-test match for all FFT radix combinations! **********\n\n");
		} else if( testType == TEST_TYPE_PRP && PRP_BASE != 3 ) {
			fprintf(stderr, "\n********** Non-default PRP base - you will need to manually verify that the residue **********");
			fprintf(stderr, "\n********** triplets output for this self-test match for all FFT radix combinations! **********\n\n");
		}
		fprintf(stderr, "/****************************************************************************/\n\n");
	}
	/* FFT-radix configuration file is named mlucas.cfg or fermat.cfg,
	depending on whether Mersenne or Fermat number test is being done.

	The .cfg file stores data about the optimal FFT parameters at each runlength
	on the host platform. This file is generated by running one of the automated self-tests.

	The first line in the file is assumed to contain the VERSION datum of the version program
	which was used to generate the timing data contained therein. For pre-v3.0 (for which the
	format was different than this) this is of course not true, but that's OK, since in such
	a case (or one in which the .cfg file is unreadable or nonexistent) a new set of timing
	runs is triggered, by way of the cfgNeedsUpdating() function returning a nonzero value.

	Each subsequent line in the file is assumed to start with a pair of integers, followed by an optional
	comment or supplemental data (we may choose to make some such data mandatory or at least meaningful in
	terms of their influencing execution if present, at some future date). The first integer is the FFT length
	(in units of 1K), i.e. the number of doubles used to store the residues for the number being tested.
	(Note that the program does a complex-data FFT, i.e. treats this vector as a complex vector of half the length.)
	The second integer on each line is the index of the optimal set of FFT radices with respect to the supported
	FFT radix sets for the particular FFT length. (The available FFT radices can be found in the large table in
	the switch(n){} structure of the function get_fft_radices() in the get_fft_radices.c source file.)
	The optimal set of complex radices and the per-iteration timing it yields on the host platform are written
	to the comment field right of each FFT-length/optimal-radix-set pair.

	NOTE that the ordering of the {FFT length | Index of best radix set} lines is not considered to be
	important, e.g. by the get_preferred_fft_radix() routine, thus if we find that we need timing data for
	a particular FFT length, we can append the results to any pre-existing ones in the relevant .cfg file.
	That saves us the headache of having to contemplate doing on-the-fly re-sorting of the file contents.
	*/
	if(modType == MODULUS_TYPE_FERMAT)
		strcpy(CONFIGFILE,"fermat.cfg");
	else
		strcpy(CONFIGFILE,"mlucas.cfg");

	/* Determine mode in which to open the file. There are several cases to consider here:

	0) There is no valid (i.e. readable, containing valid data) .cfg file in the run directory.

	ACTION: In this case we open the .cfg file in write mode (i.e. blow away any previous file contents
	or create a new file if none existed before) and write fresh timing entries
	for the FFT lengths of the particular self-test being performed.

	1) There is a valid .cfg file, but with a version string corresponding to a code version
	which is sufficiently older that new timings are needed.

	ACTION: Same as (0) - generate new .cfg file data.

	2) There is a valid .cfg file with a compatible (in the sense of not requiring retiming)
	program-version entry on line 1.

	ACTION: 2 possibilities here:

		(a) If a timing test: Open the file in append mode and generate/write timing data for FFT lengths
		in the current set of self-tests. If some FFT lengths of the old and new self-test timing data overlap,
		we will wind up with mutliple entries for the repeated FFT lengths, but that's OK, since in such cases
		the get_preferred_fft_radix() function will simply grab the entry with the best timing from among those.

		(b) If a regular LL test, look for an entry for the requisite FFT length. If multiple entries for that
		length, get_preferred_fft_radix() function will simply grab the entry with the best timing from among those.
		If a valid entry is found for that length but an entry for a larger FFT length is also found having a better
		timing, the larger FFT length will be used for the run. If no valid entry is found for the default FFT length,
		a quick set of timing tests at the length will be run in order to generate one, then go back to square (b).
	*/
	FILE_ACCESS_MODE[0] = FILE_ACCESS_READ;
	FILE_ACCESS_MODE[1] = FILE_ACCESS_UPDATE;	/* Include this in mlucas_fopen, so can
													(a) check whether it exists and is writeable;
													(b) if so, read the first line;
												in one fell swoop. */
	fp = mlucas_fopen(CONFIGFILE,FILE_ACCESS_MODE);
	if(!fp) {
		sprintf(cbuf, "INFO: Unable to find/open %s file in %s mode ... creating from scratch.\n", CONFIGFILE, FILE_ACCESS_MODE);
		fprintf(stderr,"%s",cbuf);
		new_cfg = TRUE;
	} else {
		/* Program version string assumed to be stored in line 1 of .cfg file -
		if it's not, the .cfg file is by definition outdated:
		*/
		if(fgets(g_in_line, sizeof(g_in_line), fp))
			new_cfg = cfgNeedsUpdating(g_in_line);
		else
			new_cfg = TRUE;

		fclose(fp); fp = 0x0;
	}

	/* If existing .cfg file is for current program version, file-append mode is appropriate;
	otherwise set up to re-open in write mode, which will clear any previous file contents:
	*/
	FILE_ACCESS_MODE[1] = FILE_FORMAT_ASCII;
	if(new_cfg)
		FILE_ACCESS_MODE[0] = FILE_ACCESS_WRITE;
	else
		FILE_ACCESS_MODE[0] = FILE_ACCESS_APPEND;

	/* v21: Build the '-s c' coverage-sweep list.

	Motivation: every -s tier steps through rows of the MersVec[]/MvecPRP[] reference-residue tables, so
	the set of FFT lengths the self-test can ever exercise is exactly the set of lengths appearing in
	those tables. It is not all the legal ones. In a SIMD build get_fft_radices() accepts 153 distinct
	FFT lengths offering 603 (length, radix set) pairs, of which the tables reach 136 lengths / 564 pairs.
	The 17 lengths with no table row are precisely the odd-31 and odd-63 families - 992, 1008, 1984, 2016,
	3968, 4032, 7936, 8064, 15872, 16128, 31744, 32256, 63488, 64512, 129024, 258048, 516096 - and they
	are the only place leading radices 63, 992, 1008 and 4032 are ever used. Four of the 34 leading radices
	a SIMD build can select thus had, before this, no self-test coverage of any kind; the silent-wrong-
	residue defects found in radix992 and in the ODD_RADIX==63 carry paths (radix63/1008/4032) all lived
	there, which is why they survived for years of green self-tests.

	Why this needs no new reference data: the Res64/Res35m1/Res36m1 triplet after a fixed number of
	iterations is a function of the exponent and the iteration count *only*. It is invariant under the
	choice of FFT length and radix set - that invariance is the whole basis of the "N of M radix-sets
	passed" consensus already implemented below. So for an uncovered length L we can borrow the exponent
	AND the stored residues of the nearest table row at a length L0 <= L: the exponent is guaranteed to
	fit (it fits at the smaller L0, and roundoff error only improves with the extra headroom), and the
	stored triplet is the correct answer for it at L just as it is at L0. Every uncovered length thereby
	gets a fully reference-anchored test, with no new data to generate and nothing to get wrong.

	Scope: lengths up to the largest one in the Large tier. The five uncovered lengths above that
	(63488K and up, the largest needing a 4 GB residue array) are left to explicit '-fft L -iters 100'
	invocations, which do now work for an off-table L - see the comment on the not-in-table test above. */
	if(sweepMode) {
		const uint32 odd_ok[] = {1,3,5,7,9,11,13,15,31,63};	// Legal odd components, per get_fft_radices()
		uint32 lmax = MersVec[numTeensy+numTiny+numSmall+numMedium+numLarge-1].fftLength, len;
		for(i = 0; i < (int)(sizeof(odd_ok)/sizeof(odd_ok[0])); i++) {
			for(len = odd_ok[i]; len <= lmax; len <<= 1) {
				if(get_fft_radices(len, 0, 0x0, 0x0, 0) != 0) continue;	// Not a supported length
				for(j = 0; j < numTest; j++) { if((uint32)MvecPtr[j].fftLength == len) break; }
				if(j < numTest) continue;								// Already covered by some tier
				ASSERT(nsweep < (int)(sizeof(sweepVec)/sizeof(sweepVec[0])), "sweepVec[] overflow");
				sweepVec[nsweep++] = len;
			}
		}
		// Insertion-sort ascending, so the sweep runs cheapest-first and mlucas.cfg comes out ordered:
		for(i = 1; i < nsweep; i++) {
			len = sweepVec[i];
			for(j = i; j > 0 && sweepVec[j-1] > len; j--) sweepVec[j] = sweepVec[j-1];
			sweepVec[j] = len;
		}
		if(!nsweep) {
			fprintf(stderr,"INFO: every supported FFT length has a reference-table row - nothing to sweep.\n");
			goto DONE;
		}
		ASSERT(start == 0, "coverage sweep: starting index must be 0!");
		finish = nsweep;
		fprintf(stderr,"Coverage sweep over the %d supported FFT length(s) with no reference-table row:\n   ",nsweep);
		for(i = 0; i < nsweep; i++) fprintf(stderr," %u",sweepVec[i]);
		fprintf(stderr,"\n\n");
	}

	/* What's the max. FFT length (in K) for the set of self-tests? */
	if(sweepMode)
		maxFFT = sweepVec[nsweep-1];
	else
		maxFFT = MvecPtr[finish-1].fftLength;

	for (xNum = start; xNum < finish; xNum++)    /* Step through the exponents */
	{
		new_data = FALSE;	Res64 = Res36m1 = Res35m1 = 0ull;

		/* v21: Which reference-table row supplies this pass's exponent and residues? Normally xNum
		itself; in coverage-sweep mode, the scratch row at index numTest, filled from the nearest
		table row at or below the swept FFT length (see the sweepVec[] block above). */
		xRow = xNum;
		if(sweepMode) {
			for(j = numTest-1; j >= 0; j--) { if(MvecPtr[j].fftLength <= (int)sweepVec[xNum]) break; }
			ASSERT(j >= 0, "coverage sweep: no reference-table row at or below the swept FFT length!");
			MvecPtr[numTest] = MvecPtr[j];		// Struct copy: exponent + all three residue triplets
			MvecPtr[numTest].fftLength = sweepVec[xNum];
			xRow = numTest;
			fprintf(stderr,"Coverage sweep: FFT length %u K, using exponent %" PRIu64 " and reference residues from the %d K table row.\n",
				sweepVec[xNum],MvecPtr[numTest].exponent,MvecPtr[j].fftLength);
		}

		/* If it's a self-test [i.e. timing test] and user hasn't specified #iters, set to default: */
		if(selfTest && !iters) {
			if(NTHREADS > 4)
				iters = 1000;
			else
				iters = 100;
		}

		// The reference triplets only cover 100, 1000 and 10000 iterations. For any other -iters
		// value mvec_res_t_idx keeps its initial 0, so without this flag the run below would be
		// compared against the 100-iteration reference and report a bogus Res64 Error:
		have_ref = (iters == 100 || iters == 1000 || iters == 10000);
		if(have_ref) {
			mvec_res_t_idx = NINT( log((double)iters)/log(10.) ) - 2;	/* log10(iters) - 2, use slower NINT rather than DNINT here since latter needs correct rounding mode */
			ASSERT(mvec_res_t_idx < 3,"main: mvec_res_t_idx out of range!");
			// Use empty-data-slot at top of MersVec[] or MvecPRP[], respectively, for primality & prp single-case tests:
			if( (modType == MODULUS_TYPE_MERSENNE && MvecPtr[xRow].res_t[mvec_res_t_idx].sh0 == 0)
			 || (modType == MODULUS_TYPE_FERMAT   && FermVec[xNum].res_t[mvec_res_t_idx].sh0 == 0) )
			{	// New self-test residue being computed:
				new_data = TRUE;
				new_res.sh0 = new_res.sh1 = new_res.sh2 = 0ull;
			}
		} else {
			// No reference residue exists for this iteration count, so treat it as new data: the radix
			// sets are then held to the cross-radix-set consensus below. Otherwise every radix set that
			// runs error-free would be counted as having passed without its residue ever being compared
			// with any other, and the fastest could be written to the .cfg file whatever it computed:
			new_data = TRUE;
			new_res.sh0 = new_res.sh1 = new_res.sh2 = 0ull;
		}

		/* Init best-radix-set, best-runtime and #radix-sets-which-succeeded for this FFT length: */
		runtime_best = wruntime_best = 0.0;
		radix_best = -1;
		nradix_set_succeed = 0;
		nradix_set_skipped = 0;	// #radix-sets this build has no implementation for - not failures, see below

		/* If user-specified radix set, do only that one: */
		if(radset >= 0)
			radix_set = radset;
		else
			radix_set = 0;

		if(modType == MODULUS_TYPE_MERSENNE) {
			iarg = MvecPtr[xRow].fftLength;
			cur_expo = (uint64)MvecPtr[xRow].exponent;
		} else if(modType == MODULUS_TYPE_FERMAT) {
			iarg = FermVec[xNum].fftLength;
			cur_expo = (uint64)FermVec[xNum].Fidx;
		}

		// For SIMD builds only use FFT lengths which are at least a multiple of 4 Kdoubles:
	  #if 0//def USE_SSE2	*** v21: Removed array padding for FFT < 32K, disabled this "skip"
		if(iarg & 3) continue;
	  #endif

		while(get_fft_radices(iarg, radix_set, &NRADICES, RADIX_VEC, 10) == 0)	/* Try all the radix sets available for this FFT length. */
		{
			if(modType == MODULUS_TYPE_FERMAT)
			{
				// Zero means "no reference": ernstMain then stores the computed value instead of comparing.
				Res64   = have_ref ? FermVec[xNum].res_t[mvec_res_t_idx].sh0 : 0ull;
				Res35m1 = have_ref ? FermVec[xNum].res_t[mvec_res_t_idx].sh1 : 0ull;
				Res36m1 = have_ref ? FermVec[xNum].res_t[mvec_res_t_idx].sh2 : 0ull;
				retVal = ernstMain(modType,testType,(uint64)FermVec[xNum].Fidx    ,iarg,radix_set,maxFFT,iters,&Res64,&Res35m1,&Res36m1,scrnFlag,&runtime);
			}
			else if(modType == MODULUS_TYPE_MERSENNE)
			{
				Res64   = have_ref ? MvecPtr[xRow].res_t[mvec_res_t_idx].sh0 : 0ull;
				Res35m1 = have_ref ? MvecPtr[xRow].res_t[mvec_res_t_idx].sh1 : 0ull;
				Res36m1 = have_ref ? MvecPtr[xRow].res_t[mvec_res_t_idx].sh2 : 0ull;
				retVal = ernstMain(modType,testType,(uint64)MvecPtr[xRow].exponent,iarg,radix_set,maxFFT,iters,&Res64,&Res35m1,&Res36m1,scrnFlag,&runtime);
			}
			else if(testType == TEST_TYPE_PM1) {
				retVal = ernstMain(modType,testType,(uint64)MvecPtr[xRow].exponent,iarg,radix_set,maxFFT,iters,&Res64,&Res35m1,&Res36m1,scrnFlag,&runtime);
			}
			else
				ASSERT(0,"Unsupported modulus and/or test type!");

			// (retVal != 0) relates to dangerously high ROEs, use maxErr to decide whether to accept radix set.
			/*** (to-do: factor in #occurrences) ***/
			// AME,MME contain avgMaxErr and maxMaxErr for iter-interval, ROE_ITER holds #maxErr > 0.40625;	ROE_VAL recapitulates MME
			// (meaning we can use it to store some additional ROE-related measure should that become desirable in the future):
			if(selfTest && ( !userSetExponent && ((iters == 100) || (iters == 1000) || (iters == 10000)) )
			&&	 ( (iters ==   100 && MME > 0.40625)	// Even a single ROE unacceptable for such a short run
				|| (iters ==  1000 && MME > 0.42   )
				|| (iters == 10000 && MME >=0.4375 ) ) )
			{
				fprintf(stderr, "***** Excessive level of roundoff error detected - this radix set will not be used. *****\n");
				++ncase_skip;
				if(radset >= 0) {	// If user-specified radix set, do only that one:
					++nfail_unusable; goto DONE;
				}
				runtime = 0.0; ++radix_set; continue;
			}
			else if(retVal)	// Bzzzzzzzzzzzt!!! That answer is incorrect. The penalty is death:
			{
				printMlucasErrCode(retVal);
				// ERR_RADIX0_UNAVAILABLE means "this build has no working implementation of this leading radix"
				// - e.g. the many radixNN_ditN_cy_dif1.c "No AVX-512 support; Skipping this leading radix."
				// self-rejections, and the mers|fermat_mod_square guards on known-broken leading radices. That is
				// "not applicable", not "computed the wrong answer", so it must not count against this FFT length
				// in the pass-fraction test below: a length whose remaining radix sets are all correct should still
				// get a cfg-file entry. Note we deliberately do NOT extend this to ERR_ASSERT, which the mod_square
				// routines also return for the genuine "max_fp < 0.01 during DWT-unweighting" numerical failure -
				// that one is a wrong-answer signal and must keep counting as a failure.
				if(retVal == ERR_RADIX0_UNAVAILABLE) {
					nradix_set_skipped++;
					if( !userSetExponent && ((iters == 100) || (iters == 1000) || (iters == 10000)) )
						fprintf(stderr, "This radix set is not available in this build - skipping it (not counted as a failure).\n");
				} else if( !userSetExponent && ((iters == 100) || (iters == 1000) || (iters == 10000)) )
					fprintf(stderr, "Error detected - this radix set will not be used.\n");
				// v21: A wrong *answer* (ERR_INCORRECT_RES64, which ernstMain also returns for an
				// identically-zero residue) is categorically different from a radix set which merely
				// declined to run - excessive ROE, a bad carry, an unsupported feature. The former is
				// always a defect in the program under test; the latter can be a legitimate property
				// of this build/host. Score them separately so callers can gate on the former alone.
				++ncase_skip;
				// (ERR_ZERO_RESIDUE: the self-test's identically-zero-residue check now returns its own code.)
				if((retVal & 0xff) == ERR_INCORRECT_RES64 || (retVal & 0xff) == ERR_ZERO_RESIDUE)
					++nfail_wrong;
				if(radset >= 0) {	// If user-specified radix set, do only that one:
					if((retVal & 0xff) != ERR_INCORRECT_RES64 && (retVal & 0xff) != ERR_ZERO_RESIDUE) ++nfail_unusable;
					goto DONE;
				}
				runtime = 0.0; ++radix_set; continue;
			}
			else if(radset >= 0)	// If user-specified radix set, do only that one:
			{
				++ncase_pass;	goto DONE;
			}
			// v21: reject a residue some different case already returned (see selftest_res64_is_repeat()). This must
			// come before the new-data consensus bookkeeping below: a rejected result must not become the consensus
			// anchor or count towards nradix_set_succeed, else the correct sibling radix sets are rejected against it.
			else if(selftest_res64_is_repeat(Res64, cur_expo, (uint32)iarg, (uint32)iters))
			{
				printMlucasErrCode(ERR_DUPLICATE_RES64);
				runtime = 0.0; ++radix_set; continue;
			}
			else if(new_data)	// New self-test residues being computed - write to .cfg file if get a consensus value:
			{
				// v21: the "have we anchored the consensus yet?" test used to be (!new_res.sh0), which
				// conflates "no anchor yet" with "the anchor is 0". If the first radix set to get this
				// far returned Res64 == 0 - the exact signature of the radix1008/4032 and AVX-512
				// radix1024 silent-wrong-answer defects - the anchor stayed falsy, so *every* radix set
				// re-took the "first" arm and was counted as having succeeded, whatever it computed,
				// and a .cfg entry was written asserting a 0 consensus residue. Anchor on the count of
				// radix sets which have reached this point instead, which cannot be spoofed by a value.
				if(!nradix_set_succeed)	// First of the available radix sets:
				{
					new_res.sh0 = Res64  ;
					new_res.sh1 = Res35m1;
					new_res.sh2 = Res36m1;
					nradix_set_succeed++;	// This assumes when doing such a new-data-selftest the initial radset gives the correct result,
											// which may not be justified, but we can add fancier consensus-weighing logic later, if needed.
				}
				else if			// All subsequent radix sets must match to produce a consensus result:
				(
					new_res.sh0 == Res64
				 &&	new_res.sh1 == Res35m1
				 &&	new_res.sh2 == Res36m1
				)
				{
					nradix_set_succeed++;
				} else {
					// Res64 is invariant under choice of radix set, so a mismatch here means one of the
					// two radix sets is computing the wrong answer. With no stored reference we cannot
					// say which, but we can say the build is broken - score it as a wrong answer.
					fprintf(stderr, "  ***   Res64 disagrees with the consensus of the preceding radix set(s) at this FFT length   ***\n");
					fprintf(stderr, " current   = %016" PRIX64 ", %11.0f, %11.0f\n", Res64      ,(double)Res35m1    ,(double)Res36m1    );
					fprintf(stderr, " consensus = %016" PRIX64 ", %11.0f, %11.0f\n", new_res.sh0,(double)new_res.sh1,(double)new_res.sh2);
					++nfail_wrong;	++ncase_skip;
					runtime = 0.0; ++radix_set; continue;
				}
			} else {	// If not a new-data self-tests (i.e. it's a regular -s one), getting here means the current radset succeeded:
				nradix_set_succeed++;
			}
			++ncase_pass;

			// Record this accepted case's residue for the cross-case duplicate check, which is made in the
			// else-if chain above (so that a rejected duplicate never seeds new_res or counts as a success):
			selftest_res64_record(Res64, cur_expo, iarg, iters);

			/* 16 Dec 2007: Added the (runtime != 0) here to workaround the valid-timing-test-but-runtime = 0
			issue on systems with round-to-nearest-second granularity of the clock() function: */
		#if 1
			if( runtime_best == 0.0 || ((runtime != 0) && (runtime < runtime_best)) ) {
				runtime_best = runtime;
		#else	//*** This ROE-weighted scheme is having some unexpected suboptimal results - revisit later: ***
			// v20: Multiply runtime in sec by 1 + [weighted sum of ROE data] to prefer
			// more-accurate radix-combos among ones with similar runtimes:
			wruntime = runtime*(1 + 4*AME + MME);	// Give AME more weight as it is less noisy
			if( runtime_best == 0.0 || ((runtime != 0) && (wruntime < wruntime_best)) ) {
				// Use ROE-weighted runtimes in above comparison but save actual runtime for later cfg-file writing:
				runtime_best = runtime;
				wruntime_best = wruntime;
		#endif
				radix_best = radix_set;
				// Dec 2014: Changed from reporting [min,max]MME for all radsets @ the given FFT length - which is
				// confusing since what one really cares about is the ROE levels of the best-timed radset, not the ones
				// which were discarded as being slower - to reporting [AME,MME] for the best-timed radset:
				// May 2015: It would help if I actually moved this code inside the (new best runtime?) if()...
				roerr_avg = AME;
				roerr_max = MME;
			}

			fprintf(stderr, "\n");
			++radix_set;
		}

		// If get no successful reference-Res64-matching results, or less than half of results @this FFT length match, skip it:
		// The denominator counts only the radix sets this build can actually run: ones which self-rejected with
		// ERR_RADIX0_UNAVAILABLE are unimplemented here, not wrong, so counting them as failures would discard an
		// FFT length whose remaining radix sets all produce the correct residue. When every set was skipped the
		// (radix_best < 0) test still catches the length, so no cfg entry gets written on a vacuous 0-of-0.
		nradix_set_tried = radix_set - nradix_set_skipped;	// #radix-sets actually attempted by this build
		// A command-line p-1 run is not a timing test: its residue is a stage 1 one, and its runtime covers PM1_S1_PROD_BITS
		// iterations rather than iters, so neither belongs in the cfg file:
		if(testType == TEST_TYPE_PM1) {
			// Nothing to record
		}
		else if(radix_best < 0 || runtime_best == 0.0 || nradix_set_succeed < (nradix_set_tried+1)/2)
		{
			sprintf(cbuf, "WARNING: %d of %d radix-sets at FFT length %u K passed (%d skipped as unavailable in this build) - skipping it. PLEASE CHECK YOUR BUILD OPTIONS.\n",nradix_set_succeed,nradix_set_tried,iarg,nradix_set_skipped);
			fprintf(stderr,"%s", cbuf);
			++nfail_unusable;	// v21: this length was claimed by the sweep but not actually tested
			/* A Mersenne production run came here for the one length it needs. Rather than give up (see the
			error after this loop), try the next-larger whole-K length, provided ernstMain will accept it: a
			production run reverts any forced length more than 9/8 of the default back to the default, which
			would bring us straight back here. Once only, and Mersenne only, as the lookups use MvecPtr[]: */
			if(quick_self_test && !quick_fallback && modType == MODULUS_TYPE_MERSENNE) {
				j = iarg << 10;
				do { j = get_nextlarger_fft_length(j); } while(j && (j & 1023));
				k = j >> 10;
				if(k && 8*k <= 9*get_default_fft_length(convert_base10_char_uint64(quick_estr))) {
					sprintf(cbuf, "INFO: trying the next-larger FFT length, %u K, instead.\n", k);
					fprintf(stderr,"%s", cbuf);
					quick_fallback = 1;
					// The production retry at ERNST_MAIN takes its FFT length from this slot:
					MvecPtr[numTest].fftLength = k;
					// Already in the cfg file? Timing it again would add a duplicate entry. The lookup expects the
					// radix globals clear, as ernstMain leaves them on entry, but the failed timing tests have set them:
					for(i = 0; i < 10; i++) { RADIX_VEC[i] = 0; }
					NRADICES = 0;
					if(get_preferred_fft_radix(k)) {
						quick_self_test = selfTest = 0; start = numTest; finish = start+1;
						modType = MODULUS_TYPE_MERSENNE;
						goto ERNST_MAIN;
					}
					for(i = 0; i < numTest; i++) {
						if((uint32)MvecPtr[i].fftLength == k) {
							userSetExponent = 0;
							start = i; finish = start+1;
							break;
						}
					}
					if(i == numTest) {
						userSetExponent = 1;
						MvecPtr[numTest].exponent = convert_base10_char_uint64(quick_estr);
						start = numTest; finish = start+1;
					}
					goto TIMING_TEST_LOOP;
				}
				k = iarg;	// For the error message after the loop
			}
		}
		/* If get a nonzero best-runtime, write the corresponding radix set index to the .cfg file: */
		else
		{
			sprintf(cbuf, "INFO: %d of %d radix-sets at FFT length %u K passed (%d skipped as unavailable in this build) - writing cfg-file entry.\n",nradix_set_succeed,nradix_set_tried,iarg,nradix_set_skipped);
			fprintf(stderr,"%s", cbuf);	++nfft_done;

			/* Divide by the number of iterations done in the self-test: */
		#ifdef MULTITHREAD	// In || mode the mod_square routines use getRealTime() to accumulate wall-clock time, thus CLOCKS_PER_SEC not needed
			tdiff = runtime_best/iters;
		#else
			tdiff = runtime_best/((double)iters*CLOCKS_PER_SEC);
		#endif
			/* Replace any entry this file already holds for this FFT length, rather than appending a
			second one that get_preferred_fft_radix() would then refuse to read past. See the
			cfgDropStaleEntry() comment: */
			if(!new_cfg && !cfgDropStaleEntry((uint32)iarg)) {
				snprintf(cbuf, sizeof(cbuf), "ERROR: Unable to replace the existing entry for FFT length %uK in %s, and appending a second one would leave a file that later runs refuse to read. Check that the directory holding %s is writable, or delete that entry by hand, and retry.\n", iarg, CONFIGFILE, CONFIGFILE);
				fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf);
			}
			fp = mlucas_fopen(CONFIGFILE,FILE_ACCESS_MODE);
			if(!fp) {
				sprintf(cbuf  , "INFO: Unable to open %s file in %s mode ... \n", CONFIGFILE, FILE_ACCESS_MODE);
				fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf);
			}

			/* Put code version on line 1.
			Only want to do this once; subsequent mlucas_fopen/fprintf are in append mode:
			*/
			if(new_cfg && FILE_ACCESS_MODE[0] == FILE_ACCESS_WRITE) {
				fprintf(fp, "%s\n", VERSION);
				FILE_ACCESS_MODE[0]=FILE_ACCESS_APPEND;
			}

			/* Print per-iteration time in sec and best FFT radix set into comment field.
			   Use fixed-width padded formats so #bytes per line is constant (needed to allow update mode).

			   5/01/2007: eliminate the print of radix_best, since that makes things dependent on the tables
			   in get_fft_radices() never changing - we only care about the actual *radices*, not the index into
			   the get_fft_radices case{} selector which yields them.
			*/
			fprintf(fp, "%10d  msec/iter = %7.2f  ROE[avg,max] = [%10.9f, %10.9f]  radices = ", iarg, 1000*tdiff, roerr_avg, roerr_max);
			/*
				Double-check existence of, and print info about,
				best radix set found for this FFT length:
			*/
			if(get_fft_radices(iarg, radix_best, &NRADICES, RADIX_VEC, 10) != 0) {
				sprintf(cbuf  , "ERROR: alleged best-radix-set index %u is unsupported.\n",radix_best);
				fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf);
			}
			/* Zero-pad the radices-printing to the full length of the RADIX_VEC array
			so each line has same length (needed to allow update mode):
			*/
			for(i = 0; i < 10; i++){ fprintf(fp,"%3u",RADIX_VEC[i]); };

			/* Record the thread count the timing was taken with. The fastest radix set at one thread
			is often not the fastest at 4 or 16 - the FFT-phase working set grows with thread count -
			so get_preferred_fft_radix() only trusts entries whose thread count matches the current run,
			and a cfg file may hold one entry per (FFT length, thread count). Fixed width like the rest
			of the line; entries written by older versions lack the field and are accepted for any count: */
			fprintf(fp, "  nthreads = %4u", NTHREADS);

			/* If it's a new self-test residue being computed, add the SH residues to the .cfg file line */
			if(new_data)
				fprintf(fp, "\tp = %s: %d-iter Res mod 2^64, 2^35-1, 2^36-1 = %016" PRIX64 ", %11.0f, %11.0f",ESTRING,iters,new_res.sh0,(double)new_res.sh1,(double)new_res.sh2);

			fprintf(fp,"\n");
			fclose(fp); fp = 0x0;

			/* if just adding entry for a single FFT length needed for current exponent, return to here: */
			if (quick_self_test) {
				quick_self_test = selfTest = 0; start = numTest; finish = start+1;
				/* v21: The remedial self-test may have been run with modType switched to the production
				run's modulus type - restore the value the (necessarily Mersenne-mod) ERNST_MAIN block
				above was entered with before retrying the production run: */
				modType = MODULUS_TYPE_MERSENNE;
				goto ERNST_MAIN;
			}
		}

		fprintf(stderr, "/ **************************************************************************** /\n\n");
	}

	/* v21: Getting here with quick_self_test still set means the remedial timing self-test above failed
	to produce a usable cfg-file entry for the length the production run needs (e.g. every radix set at
	that length was rejected for excessive roundoff error). Previously we fell straight through to the
	"Done" print and a 0 exit status, silently having done no work on the assignment at all:
	*/
	if(quick_self_test) {
		sprintf(cbuf, "ERROR: The timing self-test at FFT length %u K yielded no usable radix set, so no %s\n"
			"entry could be written and the current assignment cannot be run. PLEASE CHECK YOUR BUILD OPTIONS.\n", k,CONFIGFILE);
		fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf);
	}

DONE:
	/* v21: Self-test exit-code contract. Before this, main() returned 0 unconditionally from here,
	including after printing "WARNING: 0 of N radix-sets at FFT length L K passed - PLEASE CHECK YOUR
	BUILD OPTIONS" - so no script or CI step invoking `Mlucas -s <tier>` could distinguish a clean
	sweep from a build in which nothing at all worked. The diagnosis was being printed and discarded.

		0 - clean: every radix set tried either matched its reference / the cross-radix-set consensus,
			or was skipped for a reason that does not impugn the answer (excessive ROE, unsupported
			feature, bad carry), and every FFT length in the requested range yielded a .cfg entry.
		1 - at least one case returned a WRONG ANSWER: a residue mismatch against the built-in
			reference tables, a disagreement between radix sets at the same FFT length (Res64 is
			invariant under choice of radix set, so a disagreement is a defect by construction), or an
			identically-zero residue. This is never a legitimate outcome and always indicates a bug in
			the program, the compiler, or the hardware.
		2 - no wrong answers, but at least one FFT length in the requested range had too few usable
			radix sets to write a .cfg entry, i.e. the sweep silently did not test what it claimed.

	Callers wanting the strongest gate should treat any nonzero status as failure; callers on a host
	with a known-marginal FFT length can gate on status 1 alone and still catch every wrong answer. */
	if(selfTest) {
		/* Always print a one-glance summary, pass or fail. Without it the only record of a radix set
		having been skipped is a line buried thousands of lines up in the log, which is how e.g. the
		fact that a stock AVX2 build fails every radix set at 1K and 2K went unremarked. */
		fprintf(stderr, "\n  Self-test summary: %u of %u (FFT length, radix set) case(s) ran and gave the expected residue;\n",
			ncase_pass,ncase_pass+ncase_skip);
		fprintf(stderr, "  %u case(s) did not (excessive roundoff error, carry/assert failure, or a wrong residue);\n",ncase_skip);
		fprintf(stderr, "  %u FFT length(s) got a .cfg entry, %u had too few usable radix sets and were NOT tested.\n",nfft_done,nfail_unusable);
		if(nfail_wrong | nfail_unusable) {
			fprintf(stderr, "\n  Self-test FAILED:\n");
			if(nfail_wrong)
				fprintf(stderr, "    %u case(s) returned a wrong answer (residue mismatch, radix-set disagreement or zero residue).\n",nfail_wrong);
			if(nfail_unusable)
				fprintf(stderr, "    %u FFT length(s) had too few usable radix sets and were skipped - they were NOT tested.\n",nfail_unusable);
			fprintf(stderr, "\n  Done ...\n\n");
			return nfail_wrong ? 1 : 2;
		}
	}
	fprintf(stderr, "\n  Done ...\n\n");
	return(0);
}

/******************/

/* v18: Add reparse-command-line-args-to-extract-desired-flag-value function for residue shift.
Assumes the basic program-start command-parsing has been done, thus dispenses with the former's bad-arg checking.
Can expand as needed to cover other options as the need arises.
*/
uint64	parse_cmd_args_get_shift_value(void)
{
	uint64	i64arg = -1ull;	// 0 is a valid value, so init = -1 (= 0xfff...fff in unsigned form)
	char	stFlag[STR_MAX_LEN];
	/******** command-line-argument processing while() loop: ********/
	int i, nargs = 1;
	while(global_argv[nargs])
	{
		snprintf(stFlag, sizeof(stFlag), "%s", global_argv[nargs++]);
		if(STREQ(stFlag, "-shift"))
		{
			snprintf(stFlag, sizeof(stFlag), "%s", next_arg_value(global_argv, &nargs, stFlag));
			/* Convert the shift argument to a uint64: */
			i64arg = 0;
			for(i = 0; i < sizeof(stFlag) && stFlag[i] != '\0'; i++) {
				if(isdigit((unsigned char)stFlag[i])) {
					i64arg = 10*i64arg + (stFlag[i]-CHAROFFSET);
					/* Check for overflow: */
					if(i64arg % (uint64)10 != (uint64)(stFlag[i]-CHAROFFSET))
					{
						snprintf(cbuf,sizeof(cbuf), "*** ERROR: -shift argument %s overflows uint64 field.\n", stFlag);
						fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf);
					}
				} else {
					snprintf(cbuf,sizeof(cbuf), "*** ERROR: Non-numeric character encountered in -shift argument %s.\n", stFlag);
					fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf);
				}
			}
		}
	}
	return i64arg;
}

/******************/

void print_help(void)
{
	fprintf(stderr, "Please refer to the help.txt file for the full list of command line options.\n");
	exit(EXIT_SUCCESS);
}

/******************/

/* The self-test appends one line per FFT length to the .cfg file, and only truncates the file when
its version string is out of date. So a second self-test run in the same directory - re-running a
tier, or running the Mersenne ladder and then the PRP one over the same lengths, which is what the
CI job does - appended a *second* entry for every length already present.

get_preferred_fft_radix() refuses a .cfg file holding two entries for one length ("Multiple cfg-file
entries for FFT length %uK ... please delete or comment out all but one entry"), so two self-tests in
one directory were enough to leave behind a .cfg file that aborted every subsequent production run
there, until the user hand-edited it. The program was writing a file it then refused to read.

Drop any existing entry for this FFT length before the caller appends the new one. The thread count
is part of an entry's identity where the file records one - get_preferred_fft_radix() only trusts
entries whose count matches the current run, so a .cfg file may legitimately hold one entry per
(FFT length, thread count) - hence only an entry with a matching count is replaced. An entry with no
thread-count field is replaced unconditionally: it is exactly what this run is re-timing.

Writes via a scratch file next to the target and mlucas_rename()s over it, so an interrupted rewrite
cannot truncate the .cfg file. (Not a bare rename(): the Windows CRT one refuses to replace an existing
file, so there every drop would fail.) A failure at any step, including a read or write error part-way
through, leaves the original untouched.

Returns TRUE if the caller may append its entry: there was nothing to drop, or the drop succeeded.
Returns FALSE if an entry the reader would count may still be in the file - appending then would
recreate exactly the duplicate this function exists to prevent, so the caller must not.
*/
int cfgDropStaleEntry(uint32 kblocks)
{
	char tmp_name[STR_MAX_LEN], line[STR_MAX_LEN];
	FILE *fp, *ft;
	char *nt_addr;
	uint32 i, nt, ndrop = 0;
	int first = TRUE, rd_err, wr_err;

	snprintf(tmp_name, sizeof(tmp_name), "%s.new", CONFIGFILE);	// All names MLUCAS_PATH-relative
	if(!(fp = mlucas_fopen(CONFIGFILE, "r")))	// No .cfg file yet - nothing to drop
		return TRUE;
	/* NULL if the directory is read-only; scan the file anyway, to learn whether anything needed dropping: */
	ft = mlucas_fopen(tmp_name, "w");
	while(fgets(line, sizeof(line), fp)) {
		if(first) {	// Line 1 is the program version, not an entry - and would parse as a length
			first = FALSE;	if(ft) fputs(line, ft);	continue;
		}
		if(sscanf(line, "%u", &i) == 1 && i == kblocks && strstr(line, "msec/iter =")) {
			/* get_preferred_fft_radix() counts a line as an entry only if it also holds a timing, so a
			same-length line without one (a comment starting with a number, say) is kept. Of the entries,
			keep exactly the ones it may skip - a parseable thread count other than this run's - and drop
			the rest, so the two always agree on what is a duplicate: */
			nt_addr = strstr(line, "nthreads =");
			if(!(nt_addr && sscanf(nt_addr + 10, "%u", &nt) == 1 && nt != (uint32)NTHREADS)) {
				++ndrop;	continue;
			}
		}
		if(ft) fputs(line, ft);
	}
	/* fgets() returns NULL on a read error just as at EOF, and a failed fputs() leaves only the
	stream's sticky error flag, which fclose() need not report - so check both streams, else a
	truncated copy could be rename()d over the original. A read error also means an entry may sit
	in the part of the file not seen: */
	rd_err = ferror(fp);
	fclose(fp);
	if(!ft)
		return !rd_err && !ndrop;
	wr_err = ferror(ft);
	if(fclose(ft))
		wr_err = TRUE;
	if(!rd_err && !ndrop) {	// Nothing to replace
		mlucas_remove(tmp_name);	return TRUE;
	}
	if(!rd_err && !wr_err && !mlucas_rename(tmp_name, CONFIGFILE))
		return TRUE;
	mlucas_remove(tmp_name);
	return FALSE;
}

/******************/

/* Given an input line (presumed to be the first line of the mlucas.cfg or fermat.cfg file,
which is presumed to contain the program version that was used to generate said .cfg file),
returns nonzero (which should be taken as a proxy for TRUE) if the .cfg file needs to be updated
via a new round of timing tests, FALSE otherwise.
*/
int	cfgNeedsUpdating(const char *p_in_line)
{
	/* For the foreseeable future, version numbers will be of form x.yz, with x a 2-digit integer,
	y an int having 3 digits or less, and z an optional alphabetic suffix. We choose these such that
	retiming is only necessary between versions that differ in x or in the leading digit of y,
	i.e. we'd need to regenerate .cfg files in going from version 16.9 to 17.0 or from 17.0 to 17.141,
	but not between versions 17.0x and 17.0g or between 17.1 and 17.141.

	This reduces the "retime?" decision to a simple comparison of the leading 4 characters of the version string.
	*/
	return STRNEQN(p_in_line, VERSION, 4);
}

/******************/

const char *returnMlucasErrCode(uint32 ierr)
{
	// A single well-defined error code is a nonzero value in [1,ERR_MAX]. Anything else - 0 (no error) reaching
	// here, a value > ERR_MAX, or a bitmask with 2 or more bits set as a result of distinct modmul-error types
	// having occurred within a single batch of modmuls - is not a simple lookup, so describe it as such rather
	// than asserting and killing an otherwise-healthy run over a diagnostic-string lookup failure:
	if(ierr < 1 || ierr > ERR_MAX)
		return "unknown/composite error code";
	return err_code[ierr-1];
}

void	printMlucasErrCode(uint32 ierr)
{
	/* Error type indicated by lowest byte: */
	uint32 i = (ierr & 0xff);

	if(i == 0)
		fprintf(stderr, "\n Return with error code 0 - no errors.\n");
	else if(i < ERR_MAX)
		fprintf(stderr, "\n Return with code %s\n", err_code[i-1]);
	else
		fprintf(stderr, "\n Return with unknown error error code %u - suggest running under a debugger.\n\n",(uint32)ierr);

	/* High bytes should only be nonzero if low byte == ERR_RUN_SELFTEST_FORLENGTH: */
	if((ierr>>8) != 0)
	{
		ASSERT(i==ERR_RUN_SELFTEST_FORLENGTH, "High bytes should only be nonzero if low byte == ERR_RUN_SELFTEST_FORLENGTH!");
	}
}

/******************/

/* Set of functions to Read/Write full-length residue data in bytewise format
from a primality-test or p-1 factoring run.

The format is an extension (to multiple moduli and assignment types) of the following -
EWM's notes added in {}:

	From: Richard Crandall <crandall>
	Date: Tue, 15 Dec 98 10:35:03 -0800
	To: Jason Stratos Papadopoulos <jasonp@glue.umd.edu>
	Subject: FORMAT definition for Pepin residue files
	Cc: F24 Millenium Group -- George Woltman <woltman@magicnet.magicnet.net>, Joe
	Buhler <jpb@reed.edu>, Richard Crandall <crandall@cascade.reed.edu>

	PEPIN RESIDUE FILE DEFINITION	{EWM - we use for any kind of full-modulus-length
									residue, be it from a primality test, p-1, or ECM run}

	(F_24 Millenium Group, advent T'giving 1998,
	first residues stored 5 Dec 1998 via REC's
	integer convolution checker.)

	ENTITIES IN FILE

	The (endian-platform-independent) residue file contains:

	{t}: EWM - add a leading byte whose value indicates the assignment type,
		i.e. stores the corresponding TEST_TYPE value as defined in Mdata.h
		(Even though those #defines get stored in long ints, we assume a max.
		value of 255.)

	{m}: EWM - add a leading byte whose value indicates the modulus type,
		i.e. stores the corresponding MODULUS_TYPE value as defined in Mdata.h
		(as with TEST_TYPE field, assume a max.	value of 255.)

	s:  The number of squarings of 3 {EWM: or LL iterations, or whatever; expanded to 8 bytes}
		that have been performed to generate said file, stored as four bytes,
		the low byte first.

		{EWM: extend s to 8 bytes, and store the following, depending on the case:

		NONFACTORIAL PRIMALITY/COMPOSITENESS TEST: number of iterations (typically
			modular squarings or some slight variant thereof) performed so far;

		P-1 FACTORIZATION:	If stage 1 using LR binary powering, #of bits processed
							so far (i.e. again = modular squarings performed).

							If stage 1 using prime-by-prime powering (e.g. if we are
							extending the depth of a previous p-1 run), most-recent
							stage 1 prime (or power thereof) processed. Assumes stage
							1 primes processed in strictly ascending order.

							If stage 2, most-recent stage 2 prime processed.

		ECM FACTORIZATION:	{TODO: Need to fill in details here}

		NOTE: For p-1 and ECM, the stage 1 and 2 bounds can be found in
		character form following the residue data (see below.)
		}

	r: For modulus N, exactly ceiling(log2(N)/8) residue bytes,
	   starting with low byte first in the file, ending with high byte. If balanced-digit
	   representation is used during the computation, this must be adjusted at file-write
	   time so that the whole residue is a standard, least non-negative
	   one (i.e. all bytes deemed positive).

	{c0}: EWM - an 8-byte unsigned integer checksum containing residue modulo 2^64, i.e.
		the least-significant 64 residue bits. This is all-but-useless as a residue integrity
		check, but is included for arcane code-historical reasons. This field may be repurposed
		at some later point.

	{c1}: EWM - a  5-byte unsigned integer checksum containing residue modulo 2^35 - 1.

	{c2}: EWM - a  5-byte unsigned integer checksum containing residue modulo 2^36 - 1.

	{a}: EWM - an arbitrary number (but of reasonably limited length, say <= 2^20 bytes)
		of ascii character bytes storing any other data needed to fully characterize the
		computation, e.g. stage bounds, possibly even a condensed run history, if more
		than one person has contributed pieces of the full computation.

EWM - added in v18:
	{kblocks}: 4 bytes to store the FFT length (in Kdoubles) actually
		used at time of savefile write. This is needed to support the code auto-switching
		to a larger-than-default FFT length during the run as a result of excessive ROE.

	{shift}: 8 bytes to store the circular bitwise residue-shift value at the time of the
		savefile write. Note that the unshifted residue is what is actually written to the file.

EWM - added in v19:
	For PRP-tests, second bytewise residue array and associated [c0,c1,c2] checksum triplet.
	The 8-byte {c0}-checksum field is repurposed here to store a circular bitwise residue-shift
	value which to apply to the G-check residues after reading it.

EWM - added in v20:
	{e1} A 4-byte field storing the cumulative number of occurrences of convolution-output fractional
	roundoff errors (ROE) >= 0.4375 (>= for LL, > for PRP)for the test in question.

	{e2} A 4-byte field storing the number of occurrences of Gerbicz-check errors for the test in question.
*/

/* Dec 2017: For Fermat case the Pepin primality test is indistinguishable from an Euler-PRP test and
e.g. cofactor-PRP tests start from Pepin residue. Thus for this modulus type these two
disparate-seeming test types are acceptable; add this little utility function to enforce that:
*/
int test_types_compatible(uint32 t1, uint32 t2)
{
	if(MODULUS_TYPE == MODULUS_TYPE_FERMAT)
		return (t1 <= TEST_TYPE_MAX) && (t2 <= TEST_TYPE_MAX);
	else	// For Mersennes cofactor-PRP test must start from a PRP, not LL, residue, so continue to enforce strict equality of test types:
		return t1 == t2;
}

/* v21: Write the [nbyte] low bytes of [val] to *fp, low byte first, returning 0 if any of the writes
fails. Prior to v21 every fixed-width savefile field was written using unchecked fputc(), so a write
error - a filesystem which has just filled up being the realistic case - silently truncated the
savefile. And since the secondary savefile gets written immediately afterward from the same in-memory
data, both copies ended up damaged in the same way, with nothing whatsoever printed to screen or
logfile. Contrast the residue-body fwrite() in write_ppm1_residue(), whose return value has always
been checked: that one fails loudly and leaves the secondary savefile holding the previous good
checkpoint, from which the run then restarts cleanly. Same failure, same filesystem - the only
difference is whether the return value gets looked at, so look at all of them:
*/
int write_savefile_field(FILE *fp, const uint64 val, const uint32 nbyte)
{
	uint32 i;
	for(i = 0; i < nbyte; i++) {
		if(fputc((int)((val >> (8*i)) & 0xff), fp) == EOF)
			return 0;
	}
	return 1;
}

/* v21: A savefile is only as good as the bytes which actually made it out of the stdio buffer: a
failed fclose() means buffered data was lost, i.e. exactly the silent-truncation case the checked
writes above exist to prevent. Treat it the same way - abort while the *other* savefile copy still
holds the previous good checkpoint, rather than proceed with two damaged copies on disk:
*/
void close_savefile(const char *fname, FILE *fp)
{
	if(mlucas_fclose_atomic(fname,fp)) {
		snprintf(cbuf,sizeof(cbuf),"ERROR: close of savefile %s failed - filesystem full? Aborting rather than leave a silently-truncated savefile.\n",fname);
		mlucas_fprint(cbuf,0);	ASSERT(0,cbuf);
	}
}

/* v21: Several savefile fields were added in later program versions, so a savefile whose data simply
stops where such a field would begin may be one written by an older version. But it may equally be a
current-format savefile which a failed write truncated, and prior to v21 the two were conflated: the
older-format reading was simply assumed, and since that makes read_ppm1_savefiles() return *success*,
a truncated savefile got accepted and the still-valid backup copy sitting next to it was never even
consulted. So sanity-check the older-format claim before accepting it - a savefile written by an older
version ends *exactly* at a format boundary, thus:
	[1] the EOF must have occurred on the very first byte of the missing field, not partway through it;
	[2] the file length must exactly equal [expect_len], the length such an older-format savefile has
	    for this exponent and test type;
	[3] the run must not need any of the fields which are being skipped: if [need_gcheck] is set the
	    Gerbicz-check residue is one of them, and no older-format savefile contains it - reading such a
	    file would leave the G-check accumulator uninitialized.
Returns 1 if the older-format reading holds up, 0 if the file is simply damaged. [nread] = number of
bytes the caller's read loop consumed, the one which returned EOF included.
*/
int savefile_ends_at(const char *func, const char *fname, FILE *fp, uint32 nread, uint64 expect_len, int need_gcheck)
{
	long fsize;
	if(need_gcheck) {
		sprintf(cbuf,"%s: savefile %s lacks the Gerbicz-check residue this test type requires.\n",func,fname);
		fprintf(stderr,"%s", cbuf);	return 0;
	}
	if(nread != 1) {	// EOF partway through a field: no version of the program ever wrote such a file
		sprintf(cbuf,"%s: savefile %s ends in mid-field - truncated, not an older-format savefile.\n",func,fname);
		fprintf(stderr,"%s", cbuf);	return 0;
	}
	if(fseek(fp,0L,SEEK_END) != 0 || (fsize = ftell(fp)) < 0L) {
		sprintf(cbuf,"%s: Unable to determine length of savefile %s.\n",func,fname);
		fprintf(stderr,"%s", cbuf);	return 0;
	}
	if((uint64)fsize != expect_len) {
		sprintf(cbuf,"%s: savefile %s is %ld bytes, but an older-format one would be %" PRIu64 " - truncated.\n",func,fname,fsize,expect_len);
		fprintf(stderr,"%s", cbuf);	return 0;
	}
	return 1;
}

/*** READ: Assumes a valid file pointer has been gotten via a call of the form
fp = mlucas_fopen(RESTARTFILE,"rb");
***/
// Reads an [nbytes]-long LL|Pepin|PRP|p-1 residue and validates the associated mod(2^64,2^35-1,2^36-1) checksums:
int read_ppm1_residue(const uint32 nbytes, FILE *fp, uint8 arr_tmp[], uint64 *Res64, uint64 *Res35m1, uint64 *Res36m1)
{
	const char func[] = "read_ppm1_residue";
	uint32 i,j;
	uint64 itmp64;
	const uint64 two35m1 = (uint64)0x7FFFFFFFFull, two36m1 = (uint64)0xFFFFFFFFFull;	/* 2^35,36-1 */

	*Res64 = *Res35m1 = *Res36m1 = 0ull;	// 0 value on return indicates failure of some kind

	i = fread(arr_tmp, sizeof(char), nbytes, fp);		/* Read bytewise residue...	*/
	if(i != nbytes)	{ sprintf(cbuf, "%s: Error reading bytewise residue array.\n",func)										; return 0; }
	if(ferror(fp))	{ sprintf(cbuf, "%s: Unknown Error reading bytewise residue array.\n",func)								; return 0; }
	if(feof(fp))	{ sprintf(cbuf, "%s: End-of-file encountered while attempting to read bytewise residue array.\n",func)	; return 0; }

	/* 8 bytes for Res64: */
	for(j = 0; j < 8; j++) {
		i = fgetc(fp);	*Res64 += (uint64)i << (8*j);
	}
	/* 5 bytes for Res35m1: */
	for(j = 0; j < 5; j++) {
		i = fgetc(fp);	*Res35m1 += (uint64)i << (8*j);
	}
	if(*Res35m1 > two35m1) { sprintf(cbuf, "%s: *Res35m1 should be <= 2^35",func); return 0; }
	/* 5 bytes for Res36m1: */
	for(j = 0; j < 5; j++) {
		i = fgetc(fp);	*Res36m1 += (uint64)i << (8*j);
	}
	if(*Res36m1 > two36m1) { sprintf(cbuf, "%s: *Res36m1 should be <= 2^36",func); return 0; }

	// Checksums: Check Res64,Res35m1,Res36m1 checksum vs the ones extracted from the residue byte-array read from the file:
	/* Since arr_tmp may hold previous-exponent data in its high bits (if previous p > current one), need to zero
	those out before calling any mi64 functions which treat arr_tmp as a 64-bit-limb array rather than a byte-array:
	*/
	j = 8 - (nbytes&7);	// nbytes%8 = #significant bytes in high limb; j = #bytes needing zeroing at the high end of the limb
	for(i = nbytes; i < nbytes+j; i++) arr_tmp[i] = 0;
  #ifdef USE_BIG_ENDIAN
	mi64_bswap((uint64*)arr_tmp, (nbytes+7)>>3);	// Byte stream -> native limbs;
  #endif
	itmp64 = ((uint64 *)arr_tmp)[0];
	if(*Res64 != itmp64) {
		sprintf(cbuf, "%s: On restart: Res64 checksum error! Got %" PRIX64 ", expected %" PRIX64 "\n"  ,func,itmp64,*Res64); return 0;
	}
	i = (nbytes+7)>>3;	// # of 64-bit limbs
	itmp64 = mi64_div_by_scalar64((uint64 *)arr_tmp,two35m1,i,0x0);
	if(*Res35m1 != itmp64) {
		sprintf(cbuf, "%s: On restart: Res35m1 checksum error! Got %" PRIX64 ", expected %" PRIX64 "\n",func,itmp64,*Res35m1); return 0;
	}
	itmp64 = mi64_div_by_scalar64((uint64 *)arr_tmp,two36m1,i,0x0);
	if(*Res36m1 != itmp64) {
		sprintf(cbuf, "%s: On restart: Res36m1 checksum error! Got %" PRIX64 ", expected %" PRIX64 "\n",func,itmp64,*Res36m1); return 0;
	}
	return 1;
}

// Returns 1 on successful read, 0 otherwise:
// v19: For PRP-tests, also write a second Gerbicz-check residue array [arr2] and associated S-H checksum triplet [i1,i2,i3]
// v20: Distributed deep p-1 S2 may use B2 >= 2^32, so make ilo a uint64-ptr; add filename arg since S2 appends '.s2' to RESTARTFILE:
int read_ppm1_savefiles(const char *fname, uint64 p, uint32 *kblocks, FILE *fp, uint64 *ilo,
	uint8 arr1[], uint64 *Res64, uint64 *Res35m1, uint64 *Res36m1,
	uint8 arr2[], uint64 *i1   , uint64 *i2     , uint64 *i3     )
{
	const char func[] = "read_ppm1_savefiles";
	uint32 i,j,k,len,nbytes = 0,nerr;
	uint64 itmp64, nsquares = 0ull, *avec = (uint64 *)arr1, exp[4],pow[4],rem[4];
	/* v21: Parse the savefile fields which live in globals into locals, and copy them to the globals
	only once the read has fully succeeded. Formerly PRP_BASE, NERR_ROE and NERR_GCHECK were written
	directly, so a *failed* read left them holding fgetc()-EOF garbage (0xFEFEFEFF) which nothing ever
	restored: if the secondary savefile was unusable too, the ensuing start-from-scratch then ran as a
	"4278124287-PRP test", and the poisoned error counters got written into every later savefile and
	reported to the server as a maximal hardware-error code. Init from the globals so that fields which
	the file does not contain (older formats) are left as-is, exactly as before:
	*/
	uint32 prp_base = PRP_BASE, nerr_roe = NERR_ROE, nerr_gcheck = NERR_GCHECK, nerr_jacobi = NERR_JACOBI;
	uint64 res_shift = 0ull, gcheck_shift = GCHECK_SHIFT, len_v17,len_v19,len_v20;
	uint128 ui128,vi128; uint192 ui192,vi192; uint256 ui256,vi256;	// Fixed-length 2/3/4-word ints for stashing results of multiword modexp.
	// Local buffer for the known-factor-check messages: the callers pass the global g_cstr as fname, and
	// still need the savefile name in it after we return, to fall back to the secondary or rename/delete it:
	char kf_msg[STR_MAX_LEN];
	*Res64 = 0ull;	// 0 value on return indicates failure of some kind
	ASSERT(arr1 != 0x0, "Null arr1 pointer!");
	if(!file_valid(fp)) {
		sprintf(cbuf, "%s: File pointer invalid for read!\n",func);	ASSERT(0, cbuf);
	}
	fprintf(stderr, " INFO: restart file %s found...reading...\n",fname);
	/* t: */
	i = fgetc(fp);
	if(!test_types_compatible(i, TEST_TYPE)) {
		sprintf(cbuf, "%s: TEST_TYPE != fgetc(fp)\n",func);
		return 0;
	}
	/* m: */
	if((i = fgetc(fp)) != MODULUS_TYPE) {
		// For some reason, this fubared in my rerun-final-F25-iterations-from-33.55m (fgetc = 176, MODULUS_TYPE = 3)
		// but residue OK, so emit error msg but allow execution past it:
		sprintf(cbuf, "ERROR: %s: MODULUS_TYPE != fgetc(fp)\n",func);
		return 0;
	}
	/* s: */
 	for(j = 0; j < 8; j++) {
		i = fgetc(fp);	nsquares += (uint64)i << (8*j);
	}
	// v20: E.g. distributed deep p-1 S2 may use B2 >= 2^32: Only allow nsquares >= 2^32 if it's an S2 restart:
	if(TEST_TYPE == TEST_TYPE_PM1) {
		if(strstr(fname, ".s2")) {
			if(nsquares > 0xFFFFFFFFull)
				ASSERT(B2_start <= nsquares, "P-1 stage 2 restart requires (B2_start in worktodo assignment) <= (savefile nsquares field)!");
		} else {	// It's a stage 1 restart:
			ASSERT(nsquares <= 0xFFFFFFFFull, "P-1 stage 1 restart: savefile nsquares value out of bounds!");
			// nsquares >= ~1.5*B1 means the savefile's in-progress Stage 1 was run to a larger B1 than
			// the current run's. compute_pm1_s1_product() normally recovers that B1 from the '.s1_prod' product-savefile
			// and adopts it before we get here (or refuses to continue if it cannot); if we still land here, the original
			// B1 could not be recovered. Fail with actionable guidance rather than the bare bounds-assert (a partial powering
			// to the larger B1 is not a completed - nor a valid partial - Stage 1 at the smaller B1: proceeding loses factors).
			if(nsquares >= 1.5*(double)B1) {
				snprintf(cbuf,sizeof(cbuf), "ERROR: %s: P-1 Stage 1 restart-file iteration count [%" PRIu64 "] is too large for the current B1 = %u.\n"
					"The in-progress Stage 1 was run to a larger B1; its '.s1_prod' product-savefile (which records that B1) is missing or unreadable, so it cannot be recovered automatically.\n"
					"Re-run with the original (larger) '-b1 <N>', or delete this exponent's P-1 savefiles to start a fresh run.\n", func, nsquares, B1);
				mlucas_fprint(cbuf,1);	ASSERT(0, "P-1 Stage 1 restart B1-mismatch: see preceding message.");
			}
		}
		// If S2 restart and (nsquares > B2_start), read the ensuing S2 interim residue; if (nsquares == B2_start)
		// it means S2 started but was aborted for some reason before writing an interim S2 residue. That will set
		// *ilo = B2_start below and trigger a 'return 0' following the ensuing read_ppm1_residue() call, which
		// the S2 code interprets as "start stage 2 from B2_start."
	} else {	// For primality-tests, make sure nsquares < 2^32 and copy to ilo:
		if(nsquares > p) {	// v21: change from >= p to > p, since Mersenne-PRP restart-to-check-CF will have nsquares == p:
			sprintf(cbuf,"%s: nsquares = %" PRIu64 " out of range, should be < p = %" PRIu64 "\n",func, nsquares, p);
			return 0;
		} else if(nsquares > 0xFFFFFFFFull) {
			sprintf(cbuf,"%s: nsquares = %" PRIu64 " out of range, current limit = 2^32-1.\n",func, nsquares);
			return 0;
		}
	}
	*ilo = nsquares;

	/* Set the expected number of residue bytes, depending on the modulus: */
	if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE) {
		nbytes = (p + 7)/8;
		TRANSFORM_TYPE = REAL_WRAPPER;
	} else if(MODULUS_TYPE == MODULUS_TYPE_FERMAT) {
		sprintf(cbuf, "%s: MODULUS_TYPE_FERMAT but (p mod 8) != 0",func);
		ASSERT((p & 7) == 0,cbuf);
		nbytes = (p>>3) + 1;
		TRANSFORM_TYPE = RIGHT_ANGLE;
	}
	/* v21: Exact lengths of the two historical savefile formats which end short of the current one, used
	by savefile_ends_at() to tell a legitimately-shorter older-format savefile from a truncated current one:
		pre-v18: t,m,s header (10 bytes) + residue and its S-H checksum triplet (nbytes+18);
		    v19: the above + kblocks (3) + RES_SHIFT (8), and if a G-check test, + PRP_BASE (4)
		         + G-check residue and its checksum triplet (nbytes+18) + GCHECK_SHIFT (8):
	*/
	len_v17 = (uint64)nbytes + 28;
	// v21: p-1 keeps its Gerbicz check-product appended after the error counts, not in the PRP slot (see write_ppm1_savefiles):
	const int gblock_mid = DO_GCHECK && (TEST_TYPE != TEST_TYPE_PM1);
	len_v19 = len_v17 + 11 + (gblock_mid ? (uint64)nbytes + 30 : 0ull);
	len_v20 = len_v19 + 8;	// v21: + the two 4-byte error counts (NERR_ROE, NERR_GCHECK)
	PM1_GCHECK_FILE_HAS_PRODUCT = 0;

	i = read_ppm1_residue(nbytes, fp, arr1, Res64,Res35m1,Res36m1);
	if(!i) return 0;

	/* For PRP-tests of N with known-factors (e.g. prelude to a cofactor-PRP postprocessing step),
	R. Gerbicz [post #79 of https://mersenneforum.org/showthread.php?t=18748&page=8] suggests, using
	the specific case of the (m)th Fermat number F_m to illustrate:

		Have you checked that:
			(3^(2^(2^m)) mod F_m) mod q = 3^(2^(2^m)) mod q
		is true for the stored interim residues?

		Since you have 3^(2^(2^m)) mod F_n then to get the left side is trivial and you can get quickly
		the right side, because q is small , the check is cheap. Though it is not that very-very strong
		check, but the two known factors could find a mismatch with probability = 1-(1e-10) which is
		still quite impressive. Note that we don't get the strength of 1/(q-1) or 1/znorder(Mod(3,q))
		because the order is divisible by a "large" power of two, and that will be lost in the iterated
		squarings of a wrong residue.

	(For Pepin-test residue, we'd actually check (3^(2^(2^m - 1)) mod F_m) mod q = 3^(2^(2^m - 1)) mod q.)
	More generally, for the powermod residue R = a^pow (mod N) where N has prime factor q, we check whether

		a^pow (mod N) = a^pow (mod q).

	If pow > q, the RHS can be simplified using Fermat's little theorem, a^(q-1) == 1 (mod q), thus
	a^pow == a^pow' (mod q), where pow' = pow (mod q-1).

	Ex: For the final Pépin-test residue R for F30 (N = 2^2^30 + 1, pow = (N-1)/2 = 2^(2^30 - 1)), with
	2 known small prime factors p = 640126220763137 and q = 1095981164658689, we get pow' =

		p: pow' = 2^(2^30 - 1) (mod p-1) = 433448099512320, R == 367500396407933 (mod p)
			[bc code: n = 2^30-1; pow = modpow_lr2(n,p-1); modpow_lr(3,pow,p)]
		q: pow' = 2^(2^30 - 1) (mod q-1) =  96576634617856, R ==  95971534699540 (mod q).

	Note: This FLT-shortcut does not work for products of prime factors, since even though products of
	Fermat-number factors are base-2 Fermat pseudoprimes, they are not base-3 such. For example, for
	F25, the product of 3 known factors: f = 11528509095030405010053836714337362416244581466113; n = 2^25-1; pow = modpow_lr2(n,f-1); modpow_lr(3,pow,f)
	gives:
			pow = 8069349577210892231936784610857835297469527752704
		3^pow%f =  820422345454042236417736966133820291898601368899 ,
	but my mi64_div routine gives the correct remainder 3398198221728141144755902061331087657421092620571, which clearly differs from 3^pow%f result.
	(Also added CRT routine to nt_utils.txt, which takes the 3 remainders mod the known prime factors and confirms the DIV result.)
	*/
	if(TEST_TYPE == TEST_TYPE_PRP) {
		len = (nbytes+7)>>3; j = p&63; itmp64 = avec[len-1];	ASSERT((itmp64 >> j) == 0ull, "High limb of residue array1 does not have upper bits cleared!");
		for(i = 0; KNOWN_FACTORS[i] != 0ull; i += 4) {
			// rem[] and pow[] get only the low j limbs written, but the checks below look at all 4 limbs, so clear
			// both for each factor; otherwise a longer factor earlier in the list leaves its high limbs behind:
			mi64_clear(pow,4); mi64_clear(rem,4);
			j = mi64_getlen(KNOWN_FACTORS+i,4);	// j = number of nonzero limbs in curr_fac (alloc 4 limbs per in KNOWN_FACTORS[])
			snprintf(kf_msg,sizeof(kf_msg),"Computing %" PRIu64 "-squaring residue R (mod known prime q = %s)\n",nsquares,&cbuf[convert_mi64_base10_char(cbuf, KNOWN_FACTORS+i, j, 0)] ); mlucas_fprint(kf_msg,1);
			mi64_div(avec,KNOWN_FACTORS+i, len,j, 0x0,rem);	// R (mod p) returned in rem[]
			k = mi64_getlen(rem,4);	// j = number of nonzero limbs in remainder
			snprintf(kf_msg,sizeof(kf_msg),"\tA: R == %s (mod q)\n",&cbuf[convert_mi64_base10_char(cbuf, rem, k, 0)] ); mlucas_fprint(kf_msg,1);
			if(j == 1) {
				exp[0] = twopmmodq64(nsquares,KNOWN_FACTORS[i]-1);	// pow' = 2^nsquares (mod p-1)
			} else if(j == 2) {
				vi128.d0 = nsquares; vi128.d1 = 0ull;
				ui128.d0 = KNOWN_FACTORS[i]-1; ui128.d1 = KNOWN_FACTORS[i+1];
				ui128 = twopmmodq128(vi128,ui128);	// pow' = 2^nsquares (mod p-1)
				exp[0] = ui128.d0; exp[1] = ui128.d1;
			} else if(j == 3) {
				vi192.d0 = nsquares; vi192.d1 = vi192.d2 = 0ull;
				ui192.d0 = KNOWN_FACTORS[i]-1; ui192.d1 = KNOWN_FACTORS[i+1]; ui192.d2 = KNOWN_FACTORS[i+2];
				ui192 = twopmmodq192(vi192,ui192);	// pow' = 2^nsquares (mod p-1)
				exp[0] = ui192.d0; exp[1] = ui192.d1; exp[2] = ui192.d2;
			} else if(j == 4) {
				vi256.d0 = nsquares; vi256.d1 = vi256.d2 = vi256.d3 = 0ull;
				ui256.d0 = KNOWN_FACTORS[i]-1; ui256.d1 = KNOWN_FACTORS[i+1]; ui256.d2 = KNOWN_FACTORS[i+2]; ui256.d3 = KNOWN_FACTORS[i+3];
				ui256 = twopmmodq256(vi256,ui256);	// pow' = 2^nsquares (mod p-1)
				exp[0] = ui256.d0; exp[1] = ui256.d1; exp[2] = ui256.d2; exp[3] = ui256.d3;
			} else
				ASSERT(0, "Only known-factors < 2^256 supported!");
			// Raise PRP base (usually but not always 3) to the just-computed power; result in 4-limb local-array pow[].
			// mi64_scalar_modpow_lr needs the base < q, which a one-limb known factor need not exceed:
			mi64_scalar_modpow_lr((j == 1) ? PRP_BASE % KNOWN_FACTORS[i] : PRP_BASE, exp, KNOWN_FACTORS+i, j, pow);
			snprintf(kf_msg,sizeof(kf_msg),"\tB: R == %s (mod q)\n",&cbuf[convert_mi64_base10_char(cbuf, pow, j, 0)] ); mlucas_fprint(kf_msg,1);
			if (mi64_getlen(pow,4) != k || !mi64_cmp_eq(pow,rem,k)) {
				snprintf(cbuf,sizeof(cbuf),"Full-residue == %u^nsquares (mod q) check fails!", PRP_BASE); mlucas_fprint(cbuf,0);
				ASSERT(0, cbuf);
			}
		}
	}
#if 0
/* Above pow' = 2^(2^30 - 1) (mod p-1) = 433448099512320 = 2^35.3.5.29^2 example:
My 2^-p (mod q) code needs q odd ... we note q = (p-1) = 2^32.103.1447 = 2^32.149041, so first try positive-power version:
q = 2^32.qodd, so compute r' = 2^(p-32) (mod qodd = 149041) = 100920 = 2^3.3.5.29^2, whence r = 2^32.r' = 433448099512320
The inverse of r' (mod qodd) = 38455, and that is just the output of the negative-powering r'' = 2^(-(p-32)) (mod 149041).
Thus r'.r'' = 100920.38455 == 1 (mod 149041), BUT (2^32.r').(2^32.r'') = 433448099512320.165162967367680 !== 1 (mod p-1).
Thus if we use a negative-power algo, to recover 2^p (mod q = 2^k.qodd):
1. Compute negative-power r'' = 2^(-(p-k)) (mod qodd);
2. Compute mod-inverse r' = (r'')^-1 (mod qodd);
3. Then 2^k.r' = 2^p (mod q = 2^k.qodd). */
#endif

	// FFT length in K (3 bytes) - first added this in v18:
	i = *kblocks = 0;
	for(j = 0; j < 3 && i != EOF; j++) {
		i = fgetc(fp);	*kblocks += (uint64)i << (8*j);
	}
	if((int)i == EOF) {	// v21: EOF here means either a pre-v18 savefile or a truncated current-format one - which?
		*kblocks = 0;
		if(!savefile_ends_at(func,fname,fp,j,len_v17,gblock_mid)) return 0;
		sprintf(cbuf,"%s: Hit EOF in read of FFT-kblocks in savefile %s ... assuming a pre-v18 savefile.\n",func,fname); mlucas_fprint(cbuf,1);
		goto SAVEFILE_READ_DONE;
	}
	/* May 2018: 8 bytes for circular-shift to apply to the (unshifted) residue read from the file: */
	i = 0;
	for(j = 0; j < 8 && i != EOF; j++) {
		i = fgetc(fp);	res_shift += (uint64)i << (8*j);
	}
	if(i == EOF) {
		res_shift = 0ull;
		if(!savefile_ends_at(func,fname,fp,j,len_v17+3,gblock_mid)) return 0;
		sprintf(cbuf,"%s: Hit EOF in read of residue-shift in savefile %s ... assuming a pre-v18 savefile.\n",func,fname); mlucas_fprint(cbuf,1);
		goto SAVEFILE_READ_DONE;
	}

  // v19: For PRP-tests, also read a second Gerbicz-check residue array [arr2] and associated S-H checksum triplet [i1,i2,i3]:
  if(gblock_mid) {	// v21: Change to key off DO_GCHECK, to allow Fermat-mod Pepin-tests to use the Gerbicz check, too
	ASSERT(arr2 != 0x0, "Null arr2 pointer!");
	prp_base = 0;
	for(j = 0; j < 4; j++) {
		i = fgetc(fp);
		if((int)i == EOF) {	// v21: Formerly unchecked, leaving PRP_BASE = 0xFEFEFEFF on a failed read
			sprintf(cbuf, "%s: Hit EOF in read of PRP-base in savefile %s!\n",func,fname);
			fprintf(stderr,"%s", cbuf);	return 0;
		}
		prp_base += i << (8*j);
	}
	i = read_ppm1_residue(nbytes, fp, arr2, i1,i2,i3);
	if(!i) return 0;
	// G-check residues all need to be clshifted by residue-shift count at the ITERS_BETWEEN_GCHECK_UPDATESth PRP-test iteration:
	gcheck_shift = 0ull;
	for(j = 0; j < 8; j++) {
		i = fgetc(fp);
		if((int)i == EOF) {	// v21: ditto for GCHECK_SHIFT
			sprintf(cbuf, "%s: Hit EOF in read of G-check residue-shift in savefile %s!\n",func,fname);
			fprintf(stderr,"%s", cbuf);	return 0;
		}
		gcheck_shift += (uint64)i << (8*j);
	}
  }

  // v20: Read cumulative #errs for ROE >= 0.4375 (>= for LL, > for PRP) and Gerbicz-check for the test in question.
  // If it's a restart from a v19 run, emit a warning and simply start these from their main()-init values of 0:
	nerr = 0ull;
	for(j = 0; j < 4; j++) {
		i = fgetc(fp);
		if(i == EOF) {
			if(!j) {	// v21: As above, only believe "older-format savefile" if the file length says so:
				if(!savefile_ends_at(func,fname,fp,1,len_v19,FALSE)) return 0;
				sprintf(cbuf, "%s: Restart from v19 savefile %s - will start tracking #errors encountered at this point.\n",func,fname);
				mlucas_fprint(cbuf,1);
				goto SAVEFILE_READ_DONE;
			} else {	// If at least the first of the 3 bytes exists, all 3 had better be there:
				sprintf(cbuf, "%s: Expected 4 nerr bytes in savefile %s!\n",func,fname);
				fprintf(stderr,"%s", cbuf);
				return 0;
			}
		}
		nerr += i << (8*j);
	}
	nerr_roe = MAX(nerr,nerr_roe);	// If restart-from-savefile as result of hitting an ROE, preserve the runtime-incremented value of NERR_ROE:
	// Similar handling for G-check error count:
	nerr = 0ull;
	for(j = 0; j < 4; j++) {
		i = fgetc(fp);
		if((int)i == EOF) {	// v21: This loop formerly had no EOF check at all, so a savefile truncated in its
			// last 4 bytes read back as NERR_GCHECK = 0xFEFEFEFF = 4278124287 with the read still reporting
			// success - which then got submitted to the server as error-code 0x00F00000 ("15 Gerbicz errors")
			// plus a literal "gerbicz":4278124287, even for test types which have no Gerbicz check at all:
			sprintf(cbuf, "%s: Expected 4 G-check-error-count bytes in savefile %s!\n",func,fname);
			fprintf(stderr,"%s", cbuf);	return 0;
		}
		nerr += i << (8*j);
	}
	nerr_gcheck = MAX(nerr,nerr_gcheck);
	/* v21: Jacobi-check failure count, appended after the v20 fields so that older readers - which stop after the two
	counts above - are unaffected. Absent from v20/v21-format savefiles: EOF on its first byte, with the file length
	confirming a complete v20-format file, means "not tracked yet" and the count continues from its current value: */
	nerr = 0ull;
	for(j = 0; j < 4; j++) {
		i = fgetc(fp);
		if((int)i == EOF) {
			if(!j) {
				if(!savefile_ends_at(func,fname,fp,1,len_v20,FALSE)) return 0;
				goto SAVEFILE_READ_DONE;
			} else {
				sprintf(cbuf, "%s: Expected 4 Jacobi-check-error-count bytes in savefile %s!\n",func,fname);
				fprintf(stderr,"%s", cbuf);	return 0;
			}
		}
		nerr += i << (8*j);
	}
	nerr_jacobi = MAX(nerr,nerr_jacobi);
	/* v21: p-1 stage 1 Gerbicz check-product, appended after everything older readers know about: an 8-byte epoch-start
	field (0 = the epoch runs from the stage 1 seed, the only form written) and the product residue with its checksum
	triplet. EOF at the first byte, with the length confirming a complete v21 file, means "no product" and the caller
	starts a new check epoch from the residue: */
	if(DO_GCHECK && TEST_TYPE == TEST_TYPE_PM1 && arr2 != 0x0) {
		uint64 epoch = 0ull;
		for(j = 0; j < 8; j++) {
			i = fgetc(fp);
			if((int)i == EOF) {
				if(!j) {
					if(!savefile_ends_at(func,fname,fp,1,len_v20+4,FALSE)) return 0;
					goto SAVEFILE_READ_DONE;
				} else {
					sprintf(cbuf, "%s: Expected 8 check-product epoch bytes in savefile %s!\n",func,fname);
					fprintf(stderr,"%s", cbuf);	return 0;
				}
			}
			epoch += (uint64)i << (8*j);
		}
		if(epoch != 0ull) {
			sprintf(cbuf, "%s: savefile %s carries a check-product with epoch start %" PRIu64 " - unsupported, starting a new epoch.\n",func,fname,epoch);
			mlucas_fprint(cbuf,1);
			goto SAVEFILE_READ_DONE;
		}
		if(!read_ppm1_residue(nbytes, fp, arr2, i1,i2,i3)) return 0;
		PM1_GCHECK_FILE_HAS_PRODUCT = 1;
	}

SAVEFILE_READ_DONE:
	// v21: Read succeeded - only now commit the parsed values to their globals:
	RES_SHIFT = res_shift;	PRP_BASE = prp_base;	GCHECK_SHIFT = gcheck_shift;
	NERR_ROE = nerr_roe;	NERR_GCHECK = nerr_gcheck;	NERR_JACOBI = nerr_jacobi;
	/* Don't deallocate arr1 here, since we'll need it later for savefile writes. */
	return 1;
}

/* WRITE: Assumes the following:
[1] a valid file pointer has been gotten via a call of the form fp = mlucas_fopen(RESTARTFILE,"wb");
[2] any circular shift stored in the global RES_SHIFT has been removed in the preceding call to convert_res_FP_bytewise.
v19: For PRP-tests, also write a second Gerbicz-check residue array [arr2] and associated S-H checksum triplet [i1,i2,i3]
*/
void write_ppm1_residue(const uint32 nbytes, FILE *fp, const uint8 arr_tmp[], const uint64 Res64, const uint64 Res35m1, const uint64 Res36m1)
{
	const char func[] = "write_ppm1_residue";
	uint32 i;
	 #ifdef USE_BIG_ENDIAN
	// Residue is held as native 64-bit limbs; the savefile format is a little-endian byte stream, so write byte i of the
	// residue as bits 8*(i%8)...8*(i%8)+7 of limb i/8. This reads the limbs without modifying the (const) array:
	const uint64 *x = (const uint64 *)arr_tmp;
	for(i = 0; i < nbytes; i++) {
		if(fputc((int)(x[i>>3] >> ((i&7)<<3)) & 0xff, fp) == EOF) break;
	}
	 #else
	/* Write bytewise residue r... */
	i = fwrite(arr_tmp, sizeof(char), nbytes, fp);
	 #endif
	if(i != nbytes) {
		fclose(fp); fp = 0x0;
		snprintf(cbuf,sizeof(cbuf),"%s: Error writing residue to restart file.\n",func);
		mlucas_fprint(cbuf,0);	ASSERT(0,cbuf);
	}
	/* ...and checksums (Res64: 8 bytes, Res35m1 and Res36m1: 5 bytes each) - v21: check these writes
	as well, since a savefile truncated here reads back as an older-format, i.e. valid, one: */
	if(!write_savefile_field(fp,Res64,8) || !write_savefile_field(fp,Res35m1,5) || !write_savefile_field(fp,Res36m1,5)) {
		fclose(fp); fp = 0x0;
		snprintf(cbuf,sizeof(cbuf),"%s: Error writing residue checksums to restart file.\n",func);
		mlucas_fprint(cbuf,0);	ASSERT(0,cbuf);
	}
}

// v20: E.g. distributed deep p-1 S2 may use B2 >= 2^32, so make ihi a uint64; add filename arg since S2 appends '.s2' to RESTARTFILE:
void write_ppm1_savefiles(const char *fname, uint64 p, int n, FILE *fp, uint64 ihi,
	uint8 arr1[], uint64 Res64, uint64 Res35m1, uint64 Res36m1,
	uint8 arr2[], uint64 i1   , uint64 i2     , uint64 i3     )
{
	uint32 i,kblocks,nbytes = 0;
	ASSERT(file_valid(fp),"write_ppm1_savefiles: File pointer invalid for write!");
	// Make sure n is a proper (unpadded) FFT-length, i.e. is a multiple of 1K:
	kblocks = (n >> 10);
	ASSERT(n == (kblocks << 10),"Not a proper unpadded FFT length");

	/* See the function read_ppm1_savefiles() for the file format here. v21: All the fixed-width fields
	go out through write_savefile_field(), which checks its writes - see the comment on that function: */
	/* t: */	i  = write_savefile_field(fp,TEST_TYPE   ,1);
	/* m: */	i &= write_savefile_field(fp,MODULUS_TYPE,1);
	/* s: */	i &= write_savefile_field(fp,ihi         ,8);
	if(!i) goto SAVEFILE_WRITE_ERR;

	/* Set the expected number of residue bytes, depending on the modulus: */
	if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE) {
		nbytes = (p + 7)/8;
		TRANSFORM_TYPE = REAL_WRAPPER;
	} else if(MODULUS_TYPE == MODULUS_TYPE_FERMAT) {
		ASSERT(p % 8 == 0,"write_ppm1_savefiles: p % 8 == 0");
		nbytes = (p/8) + 1;	// We don't expect > p bits except in the highly unlikely case of a prime-Fermat Pepin-test result
		TRANSFORM_TYPE = RIGHT_ANGLE;
	}

	write_ppm1_residue(nbytes, fp, arr1, Res64,Res35m1,Res36m1);

	// v18: FFT length in K (3 bytes), then circular-shift to apply to the residue read from the file (8 bytes):
	i  = write_savefile_field(fp,kblocks  ,3);
	i &= write_savefile_field(fp,RES_SHIFT,8);
	if(!i) goto SAVEFILE_WRITE_ERR;

  // v19: For PRP-tests, also write a second Gerbicz-check residue array [arr2] and associated S-H checksum triplet [i1,i2,i3]:
  if(DO_GCHECK && TEST_TYPE != TEST_TYPE_PM1) {	// v21: Change to key off DO_GCHECK, to allow Fermat-mod Pepin-tests to use the Gerbicz check, too
	if(!write_savefile_field(fp,PRP_BASE,4)) goto SAVEFILE_WRITE_ERR;
	write_ppm1_residue(nbytes, fp, arr2, i1,i2,i3);
	// G-check residues all need to be clshifted by residue-shift count at the ITERS_BETWEEN_GCHECK_UPDATESth PRP-test iteration:
	if(!write_savefile_field(fp,GCHECK_SHIFT,8)) goto SAVEFILE_WRITE_ERR;
  }
	// v20: Write cumulative #errs for ROE >= 0.4375 (>= for LL, > for PRP) and Gerbicz-check for the test in question:
	i  = write_savefile_field(fp,NERR_ROE   ,4);
	i &= write_savefile_field(fp,NERR_GCHECK,4);
	i &= write_savefile_field(fp,NERR_JACOBI,4);	// v21: appended last, so older readers can ignore it
	if(!i) goto SAVEFILE_WRITE_ERR;
	/* v21: p-1 stage 1 Gerbicz check-product, appended so that older readers (which stop after the error counts) are
	unaffected - the PRP layout's mid-file slot would be mis-parsed by them. Written only for an epoch that runs from the
	stage 1 seed (the 8-byte field says so with a 0); an epoch started from a loaded residue writes no product and the
	next restart simply begins another: */
	if(DO_GCHECK && TEST_TYPE == TEST_TYPE_PM1 && PM1_GCHECK_EPOCH_START == 0 && arr2 != 0x0) {
		if(!write_savefile_field(fp,0ull,8)) goto SAVEFILE_WRITE_ERR;
		write_ppm1_residue(nbytes, fp, arr2, i1,i2,i3);
	}
	return;

SAVEFILE_WRITE_ERR:	// v21: Formerly these writes were unchecked, so a full filesystem silently truncated
	// the savefile - and, the secondary copy being written straight afterward from the same data, both
	// copies alike. Abort here instead, at which point the *other* copy still holds the previous good
	// checkpoint, exactly as already happens when the residue-body write above fails:
	fclose(fp);
	snprintf(cbuf,sizeof(cbuf),"write_ppm1_savefiles: Error writing savefile %s - filesystem full? Aborting rather than leave a silently-truncated savefile.\n",fname);
	mlucas_fprint(cbuf,0);	ASSERT(0,cbuf);
}

/*********************/

/*
Function to take an n-digit Mersenne or Fermat-mod residue in bytewise savefile form,
apply the required circular shift read into the global RES_SHIFT during the preceding
bytewise-savefile read and convert it to balanced-digit floating-point form.

In the Mersenne-mod case the residue digits are stored consecutively in the a[] array.

In the Fermat-mod case the digits are arranged in (j,j+n/2) (i.e. right-angle transform) order.
*/
int 	convert_res_bytewise_FP(const uint8 ui64_arr_in[], double a[], int n, const uint64 p)
{
	uint32 nbytes;
	uint64 nbits;
	int bimodn,curr_char,findex,ii,j = 0,j1 = 0,k,pass,rbits;
	int bw,sw,bits[2];
	uint64 base[2];	/* Assume base may be > 2^32 (e.g. for mixed FFT/FGT)
						but < 2^53, i.e. fits in a double */
	int64 itmp,cy;
	uint64 curr_word, curr_wd64;
	int pow2_fft;

	ASSERT(MODULUS_TYPE,"MODULUS_TYPE not set!");
	ASSERT(MODULUS_TYPE <= MODULUS_TYPE_MAX,"MODULUS_TYPE out of range!");

	ASSERT(TRANSFORM_TYPE,"TRANSFORM_TYPE not set!");
	ASSERT(TRANSFORM_TYPE <= TRANSFORM_TYPE_MAX,"TRANSFORM_TYPE out of range!");

	/* Set the number of residue bytes, which is the same for Mersenne (2^p-1) and Fermat-mod (2^p+1, with p = 2^findex)
	despite the fact the latter can formally be as large as 2^p, since only ever hit that if it`s the last residue of
	a Pepin test and the number hqppens to be prime. (We would love for that exception to break some other ASSERTion in the code): */
	if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE)
	{
		ASSERT(TRANSFORM_TYPE == REAL_WRAPPER,"convert_res_bytewise_FP: TRANSFORM_TYPE == REAL_WRAPPER");
	}
	else if(MODULUS_TYPE == MODULUS_TYPE_FERMAT)
	{
		ASSERT(TRANSFORM_TYPE == RIGHT_ANGLE,"convert_res_bytewise_FP: TRANSFORM_TYPE == RIGHT_ANGLE");
		/* If Fermat number, make sure exponent a power of 2: */
		findex = trailz64(p);
		ASSERT((p >> findex) == 1,"convert_res_bytewise_FP: (p >> findex) == 1");

		ASSERT(p % 8 == 0,"convert_res_bytewise_FP: p % 8 == 0");
	}
	nbytes = (p + 7)/8;
	// Apply the circular shift:
	uint32 is_ferm = (MODULUS_TYPE == MODULUS_TYPE_FERMAT);
	mi64_shlc((uint64*)ui64_arr_in, (uint64*)ui64_arr_in, p, RES_SHIFT, (p+63+is_ferm)>>6, is_ferm);
	const uint64*x64 = (const uint64*)ui64_arr_in;

	/* Vector length a power of 2? */
	pow2_fft = (n >> trailz32(n)) == 1;

	bits[0] = p/n;		ASSERT(bits[0] > 1,"convert_res_bytewise_FP: bits[0] > 1");
	base[0] = 1 << bits[0];

	if(MODULUS_TYPE == MODULUS_TYPE_FERMAT && pow2_fft == TRUE)
		bits[1] =     bits[0];
	else
		bits[1] = 1 + bits[0];
	base[1] = 1 << bits[1];

	bw = p%n;	/* cf. mers_mod_square.c	*/
	sw = n - bw;

	/*...Now form the SH residues, converting to positive-digit form along the way...	*/

	curr_char = 0;	/* Current byte to be read from the ui64_arr_in array */
	nbits = 0;		/* Total bits accumulated so far in the residue	*/
	rbits = 0;		/* # of bits left in our 64-bit buffer after processing of previous word	*/
	curr_wd64 = 0;	/*      bits left in our 64-bit buffer after processing of previous word	*/
	cy = 0;

	/* For right-angle transform, need to process odd and even-index elements
	separately, via a pair of stride-2 passes through the array:
	*/
	if(TRANSFORM_TYPE == REAL_WRAPPER)
	{
		bimodn = 0;
		ii = 0;		/* Index into the BASE array. */
		/* If bw > 0 (i.e. n does not divide p), lowest-order digit always a bigword:	*/
		if(bw > 0)
			ii = 1;

		for(j = 0; j < n; j++)
		{
		#ifdef USE_AVX512
			j1 = (j & mask03) + br16[j&15];
		#elif defined(USE_AVX)
			j1 = (j & mask02) + br8[j&7];
		#elif defined(USE_SSE2)
			j1 = (j & mask01) + br4[j&3];
		#else
			j1 = j;
		#endif
			j1 = j1 + ( (j1>> DAT_BITS) << PAD_BITS );	/* padded-array fetch index is here */

			/* If rbits (# of bits left in current 64-bit window of the bytewise residue)
			is less than bits[ii] (number we need to fill the current digit of a[]), write
			the bits we have to curr_word, grab the next 8 bytes of ui64_arr_in[] and finish
			the write of the remaining (bits[ii] - rbits) of curr_word:
			*/
			if(rbits < bits[ii])
			{
				itmp = curr_wd64;
				ASSERT(itmp < (1ull<<rbits),"convert_res_bytewise_FP: itmp >= 2^rbits!");

				/* Now grab the next 64 bits of the bytewise residue... */
				curr_wd64 = 0;
				for(k = 0; k < 8; k++)
				{
					curr_wd64 += ((x64[curr_char>>3] >> ((curr_char&7)<<3)) & 0xFFull) << (k<<3); curr_char++;
					if(curr_char == nbytes)
						break;
				}
				/* ...and use the LS (bits[ii] - rbits) of the just-grabbed 64
				to fill in the high part of the bits[ii] bits of itmp: */
				curr_word = (curr_wd64 << (64 - (bits[ii] - rbits)));	/* Off-shift everything but the bits we need... */
				curr_word = (curr_word >> (64 -  bits[ii]));	/* Now right-shift so LSB of the bits we need goes in <rbits> slot... */
				itmp +=  curr_word;
				curr_wd64 >>= (bits[ii] - rbits);
				rbits = 64 - (bits[ii] - rbits);	/* # of bits now left in curr_wd64 */
			}
			else	/* Grab the LS bits[ii] bits of curr_wd64 and stick them in itmp */
			{
				curr_word = (curr_wd64 << (64 - bits[ii]));			/* Off-shift everything but the bits we need... */
				itmp = (curr_word >> (64 - bits[ii]));
				curr_wd64 >>= bits[ii];
				rbits -= bits[ii];					/* # of bits now left in curr_wd64 */
			}

			itmp += cy;		/* Add in any carry from the previous digit
							and normalize result so |current digit| <= base[ii]/2. */
			if(itmp > 0) {
				cy = itmp >> bits[ii];
				itmp -= (cy << bits[ii]);
				if(itmp > (base[ii]>>1))
				{
					itmp -= base[ii];
					cy += 1;
				}
			} else {
				cy = 0;
			}
			a[j1]= (double)itmp;
			nbits += bits[ii];
			bimodn += bw;
			if(bimodn >= n) bimodn -= n;
			ii = (uint32)(sw - bimodn) >> 31;
		}
	}
	else
	{
	  for(pass = 0; pass <=1; pass++)
	  {
		bimodn = n;

		for(j = pass; j < n; j += 2)
		{
		#ifdef USE_AVX512
			j1 = (j & mask03) + br16[j&15];
		#elif defined(USE_AVX)
			j1 = (j & mask02) + br8[j&7];
		#elif defined(USE_SSE2)
			j1 = (j & mask01) + br4[j&3];
		#else
			j1 = j;
		#endif
			j1 = j1 + ( (j1>> DAT_BITS) << PAD_BITS );	/* padded-array fetch index is here */

			ii = (bimodn > sw);					/*       i = 1 if a bigword,   0 if a smallword */
			bimodn -= sw;						/* result >= 0 if a bigword, < 0 if a smallword */
			bimodn += ( ((int)ii-1) & n);		/*       add 0 if a bigword,   N if a smallword */

			/* If rbits (# of bits left in current 64-bit window of the bytewise residue)
			is less than bits[ii] (number we need to fill the current digit of a[]), write
			the bits we have to curr_word, grab the next 8 bytes of ui64_arr_in[] and finish
			the write of the remaining (bits[ii] - rbits) of curr_word:
			*/
			if(rbits < bits[ii])
			{
				itmp = curr_wd64;
				ASSERT(itmp < (1<<rbits),"convert_res_bytewise_FP: itmp >= 2^rbits!");

				/* Now grab the next 64 bits of the bytewise residue... */
				curr_wd64 = 0;
				for(k = 0; k < 8; k++)
				{
					curr_wd64 += ((x64[curr_char>>3] >> ((curr_char&7)<<3)) & 0xFFull) << (k<<3); curr_char++;
				}
				/* ...and use the LS (bits[ii] - rbits) of the just-grabbed 64
				to fill in the high part of the bits[ii] bits of itmp: */
				curr_word = (curr_wd64 << (64 - (bits[ii] - rbits)));	/* Off-shift everything but the bits we need... */
				curr_word = (curr_word >> (64 -  bits[ii]));	/* Now right-shift so LSB of the bits we need goes in <rbits> slot... */
				itmp +=  curr_word;
				curr_wd64 >>= (bits[ii] - rbits);
				rbits = 64 - (bits[ii] - rbits);	/* # of bits now left in curr_wd64 */
			}
			else	/* Grab the LS bits[ii] bits of curr_wd64 and stick them in itmp */
			{
				curr_word = (curr_wd64 << (64 - bits[ii]));			/* Off-shift everything but the bits we need... */
				itmp = (curr_word >> (64 - bits[ii]));
				curr_wd64 >>= bits[ii];
				rbits -= bits[ii];					/* # of bits now left in curr_wd64 */
			}

			itmp += cy;		/* Add in any carry from the previous digit
							and normalize result so |current digit| <= base[ii]/2. */
			if(itmp > 0) {
				cy = itmp >> bits[ii];
				itmp -= (cy << bits[ii]);
				if(itmp > (base[ii]>>1))
				{
					itmp -= base[ii];
					cy += 1;
				}
			} else {
				cy = 0;
			}
			a[j1]= (double)itmp;
			nbits += bits[ii];
		}
	  }
	}

	ASSERT(curr_char == nbytes, "convert_res_bytewise_FP: curr_char == (p+7)/8");
	ASSERT(nbits == p    ,"convert_res_bytewise_FP: nbits == p    ");
	ASSERT(curr_wd64 == 0,"convert_res_bytewise_FP: curr_word == 0");

	/*
	Fold any carryout from the conversion to balanced-representation form
	into the LS word of the residue (e.g. if cy = 1, this amounts to subtracting
	the modulus from the positive-digit form to get the balanced-digit form):
	*/
	/* Should have carryout of +1 Iff MS word <= 0; otherwise expect 0 carry.
	(MS word == 0 with cy = 1 is a legal boundary case: an all-1-bits top digit
	plus an incoming carry of 1 normalizes to 0 with carryout 1 - the a[0] += cy
	fold below handles that correctly, same as the MS word < 0 case.): */
	if(cy && (a[j1] > 0 || cy != +1))
	{
		snprintf(cbuf, sizeof(cbuf), "convert_res_bytewise_FP: Illegal combination of nonzero carry = %" PRId64 ", most sig. word = %20.4f\n", cy, a[j1]);
		ASSERT(0, cbuf);
	}

	if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE)
		a[0] += cy;
	else if(MODULUS_TYPE == MODULUS_TYPE_FERMAT)
		a[0] -= cy;
	else
		ASSERT(0,"Illegal modulus type!");
	return TRUE;
}

/*********************/

/*
Function to take an n-digit Mersenne or Fermat-mod residue in balanced-digit
floating-point form, convert it to bytewise form, un-apply circular shift
stored in the global RES_SHIFT, and (optionally) generate Selfridge-Hurwitz checksums from the result.

In the Mersenne-mod case the residue digits are assumed to be stored consecutively in the a[] array.

In the Fermat-mod case digits assumed arranged in (j,j+n/2), i.e. right-angle transform, order.

***NOTE:*** To convert a generic multiword int (i.e. not w.r.to a particular
modulus) from/to balanced-digit fixed-base floating-point form and uint64
form, use the mi64_cvt_double_uint64() and mi64_cvt_uint64_double() functions in mi64.c .
*/
void	convert_res_FP_bytewise(const double a[], uint8 ui64_arr_out[], int n, const uint64 p, uint64 *Res64, uint64 *Res35m1, uint64 *Res36m1)
{
	const char func[] = "convert_res_FP_bytewise";
	int bimodn,curr_bits,curr_char,cy,findex,ii,j,j1,k,pass,rbits,msw_lt0,bw,sw,bits[2],pow2_fft;
	uint64 nbits,curr_wd64,base[2];	/* Assume base may be > 2^32 (e.g. for mixed FFT/FGT) but < 2^53, i.e. fits in a double */
	double atmp;
	int64 itmp;
	const uint64 two35m1 = (uint64)0x00000007FFFFFFFFull, two36m1 = (uint64)0x0000000FFFFFFFFFull;	/* 2^35,36-1 */
	uint64 *u64_ptr = (uint64 *)ui64_arr_out;

	ASSERT(MODULUS_TYPE,"MODULUS_TYPE not set!");
	ASSERT(MODULUS_TYPE <= MODULUS_TYPE_MAX,"MODULUS_TYPE out of range!");
	ASSERT(TRANSFORM_TYPE,"TRANSFORM_TYPE not set!");
	ASSERT(TRANSFORM_TYPE <= TRANSFORM_TYPE_MAX,"TRANSFORM_TYPE out of range!");

	/* If Fermat number, make sure exponent a power of 2: */
	if(MODULUS_TYPE == MODULUS_TYPE_FERMAT)
	{
		ASSERT(TRANSFORM_TYPE == RIGHT_ANGLE,"convert_res_FP_bytewise: TRANSFORM_TYPE == RIGHT_ANGLE");
		findex = trailz64(p);
		ASSERT((p >> findex) == 1,"convert_res_FP_bytewise: (p >> findex) == 1");
	}
	else if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE)
		ASSERT(TRANSFORM_TYPE == REAL_WRAPPER,"convert_res_FP_bytewise: TRANSFORM_TYPE == REAL_WRAPPER");
	else
		ASSERT(0,"Illegal modulus type!");

	/* Vector length a power of 2? */
	pow2_fft = (n >> trailz32(n)) == 1;

	bits[0] = p/n;
	base[0] = 1 << bits[0];

	if(MODULUS_TYPE == MODULUS_TYPE_FERMAT && pow2_fft == TRUE)
		bits[1] =     bits[0];
	else
		bits[1] = 1 + bits[0];
	base[1] = 1 << bits[1];

	bw = p%n;	/* cf. mers_mod_square.c	*/
	sw = n - bw;

	/*
	If most-significant digit in the balanced-representation form is < 0, add the modulus to the residue.
	For Mersenne (2^p-1) and Fermat (2^p+1) moduli, combine this with the normalize-to-nonnegative-digit
	step (which we do in any event) by simply initializing the carry into the latter to -1 or +1, respectively.
	In this case we expect the carryout of the normalization loop to = -1, indicating that the MS word has
	been accordingly normalized during the loop - add an assertion check to that effect.
	*/
	cy=0;		/* init carry.	*/
	msw_lt0 = 0;
	atmp = 0.0;	// To make sure the find-most-significant-nonzero-element check below actually finds a nonzero element
	for(j = n-1; j >= 0; j -= TRANSFORM_TYPE)
	{
	#ifdef USE_AVX512
		j1 = (j & mask03) + br16[j&15];
	#elif defined(USE_AVX)
		j1 = (j & mask02) + br8[j&7];
	#elif defined(USE_SSE2)
		j1 = (j & mask01) + br4[j&3];
	#else
		j1 = j;
	#endif
		j1 = j1 + ( (j1>> DAT_BITS) << PAD_BITS );	/* padded-array fetch index is here */
		atmp = a[j1];
		if(atmp != 0.0) {
		//	fprintf(stderr,"convert_res_FP_bytewise: found MSW[%u] = %20.15f, LSW[%u] = %20.15f\n",j,atmp,0,a[0]);
			if(atmp < 0.0) {
				msw_lt0 = 1;	/* MS word was < 0 prior to normalization */
				if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE)
					cy = -1;
				else if(MODULUS_TYPE == MODULUS_TYPE_FERMAT)
					cy = +1;
			}
			break;
		}
	}
	// v18: In Fermat-mod case, if above loop over the odd-indexed elements (the upper residue half
	// in the right-angle transform data layout) found no nonzero element, try the even-indexed ones:
	if(atmp == 0.0 && TRANSFORM_TYPE == RIGHT_ANGLE) {
		for(j = n-2; j >= 0; j -= TRANSFORM_TYPE)
		{
		#ifdef USE_AVX512
			j1 = (j & mask03) + br16[j&15];
		#elif defined(USE_AVX)
			j1 = (j & mask02) + br8[j&7];
		#elif defined(USE_SSE2)
			j1 = (j & mask01) + br4[j&3];
		#else
			j1 = j;
		#endif
			j1 = j1 + ( (j1>> DAT_BITS) << PAD_BITS );	/* padded-array fetch index is here */
			atmp = a[j1];
			if(atmp != 0.0) {
			//	fprintf(stderr,"convert_res_FP_bytewise: found MSW[%u] = %20.15f, LSW[%u] = %20.15f\n",j,atmp,0,a[0]);
				if(atmp < 0.0) {
					msw_lt0 = 1;	/* MS word was < 0 prior to normalization */
					if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE)
						cy = -1;
					else if(MODULUS_TYPE == MODULUS_TYPE_FERMAT)
						cy = +1;
				}
				break;
			}
		}
	}

	/*...Now form the SH residues, converting to positive-digit form along the way...	*/

	curr_char = 0;	/* Current byte to be written to in the ui64_arr_out array */
	nbits = 0;		/* Total bits accumulated so far in the residue	*/
	rbits = 0;		/* # of Upper bits left over from processing of previous word	*/
	curr_wd64 = 0;	/*      Upper bits left over from processing of previous word	*/

	if(TRANSFORM_TYPE == REAL_WRAPPER)
	{
		bimodn = 0;
		ii = 0;		/* Index into the BASE array. */
		/* If bw > 0 (i.e. n does not divide p), lowest-order digit always a bigword:	*/
		if(bw > 0)
			ii = 1;

		for(j = 0; j < n; j++)
		{
		#ifdef USE_AVX512
			j1 = (j & mask03) + br16[j&15];
		#elif defined(USE_AVX)
			j1 = (j & mask02) + br8[j&7];
		#elif defined(USE_SSE2)
			j1 = (j & mask01) + br4[j&3];
		#else
			j1 = j;
		#endif
			j1 = j1 + ( (j1>> DAT_BITS) << PAD_BITS );	/* padded-array fetch index is here */
			atmp = a[j1];
			if(atmp != NINT(atmp)) {
				sprintf(cbuf,"%s: Input float-residue elements must have 0 fractional part! A[%u (of %u)] = %20.10f",func,j,n,atmp);
				ASSERT(0, cbuf);
			}
			itmp = (int64)(atmp+ cy);	/* current digit in int64 form, subtracting any borrow from the previous digit.	*/
			if(itmp < 0) {			/* If current digit < 0, add the current base and set carry into next-higher digit = -1	*/
				itmp += (base[ii]);
				cy = -1;
			} else {
				cy = 0;
			}
			ASSERT(itmp >= 0,"convert_res_FP_bytewise: itmp >= 0");

		/* Update 8-byte residue buffer last, since this one modifies itmp: */
			ASSERT(rbits < 8,"convert_res_FP_bytewise: rbits < 8");
			ASSERT(curr_wd64 < (1<<rbits),"convert_res_FP_bytewise: curr_wd64 >= 2^rbits!");

			itmp = (itmp << rbits) + curr_wd64;
			curr_bits = bits[ii] + rbits;

			rbits = curr_bits;
			for(k = 0; k < curr_bits/8; k++) {
				ui64_arr_out[curr_char++] = itmp & 255;
				itmp = (uint64)itmp>>8;
				rbits -= 8;
			}
			curr_wd64 = (int)itmp;

			nbits += bits[ii];

			bimodn += bw;
			if(bimodn >= n) bimodn -= n;
			ii = (uint32)(sw - bimodn) >> 31;
		}
	}
	else	/* Complex right-angle transform */
	{
	  /* For right-angle transform, need to process odd and even-index elements
	  separately, via a pair of stride-2 passes through the array:
	  */
	  for(pass = 0; pass <=1; pass++)
	  {
		bimodn = n;

		for(j = pass; j < n; j += 2)
		{
			ii = (bimodn > sw);					/*       i = 1 if a bigword,   0 if a smallword */
			bimodn -= sw;						/* result >= 0 if a bigword, < 0 if a smallword */
			bimodn += ( ((int)ii-1) & n);		/*       add 0 if a bigword,   N if a smallword */
		#ifdef USE_AVX512
			j1 = (j & mask03) + br16[j&15];
		#elif defined(USE_AVX)
			j1 = (j & mask02) + br8[j&7];
		#elif defined(USE_SSE2)
			j1 = (j & mask01) + br4[j&3];
		#else
			j1 = j;
		#endif
			j1 = j1 + ( (j1>> DAT_BITS) << PAD_BITS );	/* padded-array fetch index is here */
			atmp = a[j1];
			if(atmp != NINT(atmp)) {
				sprintf(cbuf,"%s: Input float-residue elements must have 0 fractional part! A[%u (of %u) = %20.10f] = ",func,j,n,atmp);
				ASSERT(0, cbuf);
			}
			itmp = (int64)(atmp+ cy);	/* current digit in int64 form, subtracting any borrow from the previous digit.	*/
			if(itmp < 0) {			/* If current digit < 0, add the current base and set carry into next-higher digit = -1	*/
				itmp += (base[ii]);
				cy = -1;
			} else {
				cy = 0;
			}
			ASSERT(itmp >= 0,"convert_res_FP_bytewise: itmp >= 0");

		/* Update 8-byte residue buffer last, since this one modifies itmp: */
			ASSERT(rbits < 8,"convert_res_FP_bytewise: rbits < 8");
			ASSERT(curr_wd64 < (1<<rbits),"convert_res_FP_bytewise: curr_wd64 >= 2^rbits!");

			itmp = (itmp << rbits) + curr_wd64;
			curr_bits = bits[ii] + rbits;

			rbits = curr_bits;
			for(k = 0; k < curr_bits/8; k++) {
				ui64_arr_out[curr_char++] = itmp & 255;
				itmp = (uint64)itmp>>8;
				rbits -= 8;
			}
			curr_wd64 = (int)itmp;
			nbits += bits[ii];
		}
	  }
	}
	/* Should have carryout of -1 Iff MS word < 0; otherwise expect 0 carry: */
	if(cy && (!msw_lt0 || cy != -1))
	{
		sprintf(cbuf, "convert_res_FP_bytewise: Illegal combination of nonzero carry = %d, msw_lt0 = %d\n", cy, msw_lt0);
		ASSERT(0, cbuf);
	}
	/* Residue should contain ceiling(p/8) bytes: */
	ASSERT(rbits < 8, "rbits >= 8");
	if(rbits) {
		ASSERT(curr_wd64 < (1<<rbits),"convert_res_FP_bytewise: curr_wd64 >= 2^rbits!");
		ui64_arr_out[curr_char++] = curr_wd64 & 255;
		curr_wd64 >>= 8;
	}
	ASSERT(curr_char == (p+7)/8,"convert_res_FP_bytewise: curr_char == (p+7)/8");
	ASSERT(nbits == p          ,"convert_res_FP_bytewise: nbits == p          ");
	ASSERT(curr_wd64 == 0      ,"convert_res_FP_bytewise: curr_wd64 == 0      ");

	// Remove the circular shift ... have no mi64_shrc function, so use that b-bit rightward cshift equivalent to (p-b)-bit left-cshift.
	// (But must guard against RES_SHIFT = 0, since in that case the left-shift count == p and mi64_shlc requires shift count strictly < p):
	/*** Jun 2022: For Fermat-mod case With nonzero shift, clause below kicks in, leading to j 1-too-large in mi64_shlc call if we use
	this formal count of #limbs-in-modulus. Since high residue bit only = 1 in the case of the final Pepin-test residue of a Fermat prime,
	must omit said high limb in residue-shift-and-sign-flip below, hence no p+63+(MODULUS_TYPE == MODULUS_TYPE_FERMAT):
	***/
	j = (p+63)>>6;	// # of 64-bit limbs
  #ifdef USE_BIG_ENDIAN
	mi64_bswap(u64_ptr, j);	// Byte stream -> native limbs
  #endif
	uint32 sign_flip = (MODULUS_TYPE == MODULUS_TYPE_FERMAT);
	/* Whether the residue needs an explicit negation here depends on both RES_SIGN (set by the final mod-squaring:
	1 = the shifted residue currently in a[] is the negative of 2^RES_SHIFT * R) and on whether we do the rotate:
	the (p - RES_SHIFT)-bit lcshift carries an implicit factor 2^p == -1 (mod Fm), so it un-negates a sign-flipped
	residue and negates an unflipped one. With RES_SHIFT = 0 there is no rotate and hence no implicit factor, so
	the two cases invert. Prior to this fix the RES_SHIFT = 0 case was skipped entirely, which negated the reported
	residue of any shifted run whose final shift happened to land on 0. */
	int negate = sign_flip && (RES_SHIFT ? !RES_SIGN : (RES_SIGN != 0));
	if(RES_SHIFT) {
	//	fprintf(stderr,"convert_res_FP_bytewise: removing shift = %" PRIu64 "\n",RES_SHIFT);
		mi64_shlc(u64_ptr, u64_ptr, p, p-RES_SHIFT,j,sign_flip);
	}
	// Rather than doing an explicit Fm - R, can simply do a bitwise-complement of the residue vector and add 2:
	if(negate) {
	//	fprintf(stderr,"%s: Flipping sign of residue...\n",func);
		// Fm - R = (2^p - 1 - R) + 2, i.e. bitwise-complement then increment by 2. The increment must be
		// carry-propagated: R = 1 makes limb 0 of the complement = 2^64-2, and the +2 carries out of it.
		// R = 1 is precisely the negated final Pépin residue of a Fermat *prime*, so dropping that carry
		// rendered N-1 as (2^p - 2^64) rather than 0 in every nonzero-shift run.
		for(ii = 0; ii < j; ii++) { u64_ptr[ii] = ~u64_ptr[ii]; }
		// Carryout of the add is nonzero only in that R = 1 case, where the exact result 2^p is correctly
		// represented by the low p bits being 0 - so discarding the carryout is what we want:
		mi64_add_scalar(u64_ptr, 2ull, u64_ptr, j);
	}
	/* Checksums: */
	if(Res64  ) *Res64 = ((uint64 *)ui64_arr_out)[0];
	if(Res35m1) *Res35m1 = mi64_div_by_scalar64((uint64 *)ui64_arr_out,two35m1,j,0x0);
	if(Res36m1) *Res36m1 = mi64_div_by_scalar64((uint64 *)ui64_arr_out,two36m1,j,0x0);
//	fprintf(stderr,"Res35m1,Res36m1: %" PRIu64 ",%" PRIu64 "\n",*Res35m1,*Res36m1);
}

/*********************/
// Takes len-limb residue vector a[] and returns Selfridge-Hurwitz residues via the 3 arglist pointers:
void res_SH(uint64 a[], uint32 len, uint64 *Res64, uint64 *Res35m1, uint64 *Res36m1)
{
	const uint64 two35m1 = (uint64)0x7FFFFFFFFull, two36m1 = (uint64)0xFFFFFFFFFull;	/* 2^35-1,36-1 */
	*Res64  = a[0];
	*Res35m1 = mi64_div_by_scalar64(a,two35m1,len,0x0);
	*Res36m1 = mi64_div_by_scalar64(a,two36m1,len,0x0);
}

/*********************/
uint32 get_default_factoring_depth(uint64 p)
{
/* Sample: here's how to set things to factor to a constant k-depth: */
#if 1
	const uint32 KMAX_BITS = 40;
	return (uint32) ceil(log(1.0*p)/log(2.0)) + 1 + KMAX_BITS;

#else

	uint32 qbitsmax;
/* These default depths are designed to match those of Prime95 v24, as described here:
	https://www.mersenneforum.org/showthread.php?t=4213
**** To-do: reverse order, add cases for > pmax, < pmin *****/
	     if(p <=23390000)
		qbitsmax = 66;
	else if(p > 23390000)	/* k ~= 40.5 bits */
		qbitsmax = 66;
	else if(p > 29690000)
		qbitsmax = 67;
	else if(p > 37800000)
		qbitsmax = 68;
	else if(p > 47450000)
		qbitsmax = 69;
	else if(p > 58520000)
		qbitsmax = 70;
	else if(p > 75670000)
		qbitsmax = 71;
	else if(p > 96830000)	/* k ~= 44.5 bits at the starting value of p*/
		qbitsmax = 72;

	/* If it's hardware on which factoring (at least my implementation) is slow, allow 64 bits max: */
  #if defined(INTEGER_MUL_32)
	if(qbitsmax > 64)
		qbitsmax = 64;
  #endif

	return qbitsmax;
#endif


}

/*********************/

int	is_hex_string(const char *s, int len)
{
	int i;
	ASSERT(s != 0x0, "Null ptr to is_hex_string()");
	for(i = 0; i < len; ++i)
	{
		if( !isxdigit((unsigned char)s[i]) )
			return FALSE;
	}
	return TRUE;
}

/*********************/

/* Which kind of assignment does workfile line 'line' hold? The answer is one of the TEST_TYPE_ values - TEST_TYPE_PRIMALITY
(Test, DoubleCheck), TEST_TYPE_PRP (PRP, PRPDC), TEST_TYPE_PM1 (Pminus1, Pfactor), TEST_TYPE_TF (Factor), TEST_TYPE_ECM - read
from the keyword part of the line, i.e. the part left of the first '=' (so "Fermat,Test=..." is a primality test), or 0 if the
line is not an assignment line or its keyword is not one of those. */
int	workline_test_type(const char *line)
{
	const char *cp = line, *eq;
	char kw[64];
	size_t len;
	ASSERT(line != 0x0, "Null ptr to workline_test_type()");
	while(isspace((unsigned char)*cp)) { ++cp; }
	if(!isalpha((unsigned char)*cp) || (eq = strchr(cp,'=')) == 0x0)
		return 0;
	len = eq - cp;	if(len >= sizeof(kw)) len = sizeof(kw)-1;
	memcpy(kw, cp, len);	kw[len] = '\0';
	// Check for p-1 first, since "Pfactor" contains "factor" - and keep the case rules of the assignment reader above:
	if(stristr(kw,"pminus1") != 0x0 || stristr(kw,"pfactor") != 0x0)
		return TEST_TYPE_PM1;
	if(strstr(kw,"PRP") != 0x0)
		return TEST_TYPE_PRP;
	if(strstr(kw,"Test") != 0x0 || strstr(kw,"DoubleCheck") != 0x0)
		return TEST_TYPE_PRIMALITY;
	if(strstr(kw,"Factor") != 0x0)
		return TEST_TYPE_TF;
	if(strstr(kw,"ECM") != 0x0)
		return TEST_TYPE_ECM;
	return 0;
}

/*********************/

/* The worktodo line the current assignment was read from, verbatim, so the end-of-assignment code can find that
exact line again. Matching on exponent and kind alone (workline_is_current_assignment) is not enough: a line the user
inserted above it while it ran, with the same exponent and kind but a different assignment ID - a reassignment, or a
PRPDC, which also parses as PRP - would be credited with the result and removed, and the line actually run would be
left to run again. CURR_WORKLINE (declared at the top of this file) is empty when the assignment did not come from the
workfile. */

// Do two workfile lines hold the same text, ignoring trailing whitespace (CR, LF, a missing final newline)?
static int worklines_equal(const char *a, const char *b)
{
	size_t la = strlen(a), lb = strlen(b);
	while(la && isspace((unsigned char)a[la-1])) { --la; }
	while(lb && isspace((unsigned char)b[lb-1])) { --lb; }
	return (la == lb && la > 0 && !memcmp(a, b, la));
}

/* Does the workfile still hold CURR_WORKLINE verbatim? If so, the end-of-assignment code matches that line and no other;
if not (the user edited the running line itself, or there is no workfile line), it falls back to the exponent-and-kind
match. Uses its own line buffer, since callers keep theirs in g_in_line. */
int	curr_workline_in_workfile(void)
{
	char line[STR_MAX_LEN];
	int found = FALSE;
	FILE *fptr;
	if(!CURR_WORKLINE[0] || (fptr = mlucas_fopen(WORKFILE,"r")) == 0x0)
		return FALSE;
	while(!found && fgets(line, sizeof(line), fptr)) {
		found = worklines_equal(line, CURR_WORKLINE);
	}
	fclose(fptr);
	return found;
}

/* The end-of-assignment matcher: the verbatim line when the workfile still holds it (exact_present, from
curr_workline_in_workfile()), else workline_is_current_assignment(): */
int	workline_is_completed_assignment(const char *line, int test_type, int exact_present)
{
	return exact_present ? worklines_equal(line, CURR_WORKLINE) : workline_is_current_assignment(line, test_type);
}

/* Does workfile line 'line' hold the assignment which has just been completed, i.e. the one whose exponent is ESTRING
(the Mersenne exponent p, or for a Fermat number the index m) and whose kind is 'test_type'? The match is on the exponent
*field* of the assignment, not on a substring of the line: a 32-hex Primenet assignment ID, a longer exponent, a TF-depth
or any other field which merely contains the same digits must not match.

The line is parsed as [Modulus,]Keyword=[AID,]fields...  where AID is an optional 32-hex-char assignment ID or "n/a".
Assignments given as k,b,n,c (PRP, Pminus1, Pfactor) carry the exponent as the 3rd field, n = p for a Mersenne modulus
and n = 2^m for a Fermat modulus; all others (Test, DoubleCheck, Factor, ...) carry it as the 1st field, as p or m.

Assignments of different kinds for the same exponent are different assignments, e.g. a PRP and an LL test, or a p-1 and a
primality test: the line is accepted only if workline_test_type() says it is of the kind the caller asks for. (A trial-
factoring run is the one exception, since it finishes off a Test or DoubleCheck line just as it does a Factor one.) Callers
pass TEST_TYPE, except when the current run is the p-1 half of a PRP or LL assignment which is just being split in two, in
which case the line to find is still the PRP or LL one, whose kind they get from workline_test_type() of the edited copy
of that line. */
int	workline_is_current_assignment(const char *line, int test_type)
{
	const char *cp = line, *eq, *fld_start;
	char *endp;
	int i, linetype, is_kbnc;
	uint64 expo, fld;
	ASSERT(line != 0x0, "Null ptr to workline_is_current_assignment()");
	while(isspace((unsigned char)*cp)) { ++cp; }
	if(!isalpha((unsigned char)*cp) || (eq = strchr(cp,'=')) == 0x0)
		return FALSE;
	// Assignment type is determined by the keyword part of the line, i.e. the part left of the '=':
	linetype = workline_test_type(line);
	if(linetype != test_type && !(test_type == TEST_TYPE_TF && linetype == TEST_TYPE_PRIMALITY))
		return FALSE;
	is_kbnc = (linetype == TEST_TYPE_PM1 || linetype == TEST_TYPE_PRP);
	cp = eq + 1;
	while(isspace((unsigned char)*cp)) { ++cp; }
	// Skip the optional assignment ID, which must be followed by a comma:
	if(is_hex_string(cp,32)) {
		cp += 32;
	} else if(STREQN_NOCASE(cp,"n/a",3)) {
		cp += 3;
	} else {
		cp = 0x0;
	}
	if(cp) {
		while(isspace((unsigned char)*cp)) { ++cp; }
		if(*cp != ',') return FALSE;
		++cp;
	} else {
		cp = eq + 1;
	}
	// Seek to the exponent field, which is the 3rd one in the k,b,n,c form, the 1st otherwise:
	for(i = (is_kbnc ? 2 : 0); i > 0; --i) {
		if((cp = strchr(cp,',')) == 0x0) return FALSE;
		++cp;
	}
	while(isspace((unsigned char)*cp)) { ++cp; }
	fld_start = cp;
	fld = strtoull(fld_start, &endp, 10);
	if(endp == fld_start)	// No digits
		return FALSE;
	while(isspace((unsigned char)*endp)) { ++endp; }
	if(*endp != ',' && *endp != '\0')	// The field must end here, not run on into more digits or other characters
		return FALSE;
	expo = strtoull(ESTRING, 0x0, 10);
	if(MODULUS_TYPE == MODULUS_TYPE_FERMAT && is_kbnc) {
		return (expo < 64 && fld == (1ull << expo));
	}
	return (fld == expo);
}

/*********************/

/* In assignment lines in which the first four [decimal-numeric] values following the '=' are expected to contain ints
k,b,n,c of types [uint32,uint32,uint64, int32] which specify a modulus M = k*b^n+c, parse and sanity-check same.

Assumes:
	1. The arglist char* points to the first character following the test-type specifier (e.g. PRP, Test, Pminus1, etc)
		in the assignment line in question;
	2. Since my code at this time only supports Mersenne-number (M = 2^p - 1) and Fermat-number (M = 2^2^m + 1)
		moduli, assumes that k = 1, b = 2, c = (-1 or +1) and (n prime if c = -1, n  =  2^m if c = +1).

Returns two values:
	1. Return value of the function: For legal [k,b,n,c]-quartet specifiers, a char-pointer to the next character in
		the input string after the numerical value for the c-element of the quartet;
	2. The Mersenne-number exponent (p in 2^p - 1) or Fermat-number index (m in  2^2^m + 1).

Inputs in_str violating the above assumptions cause both return value to be set = 0.

Side effect:
	For legal assignment lines of the specified form, sets the value of the global MODULUS_TYPE,
	to MODULUS_TYPE_MERSENNE for c = -1 and MODULUS_TYPE_FERMAT for c = +1;
*/
char *check_kbnc(char *in_str, uint64 *p) {
	const char func[] = "check_kbnc";
	char *char_addr = in_str, *cptr = 0x0;
	int i = 0;
	while(1) {
		if((char_addr = strstr(char_addr, "=")) == 0x0) {
			fprintf(stderr,"Expected '=' not found in assignment-specifying line!"); break;
		}
		char_addr++;
		while(isspace((unsigned char)*char_addr)) { ++char_addr; }	// Skip any whitespace following the equals sign
		if(is_hex_string(char_addr, 32)) {
			cptr = char_addr + 32;
			if((char_addr = strstr(cptr, ",")) == 0x0) {
				fprintf(stderr,"%s: Expected ',' not found in assignment-specifying line!\n",func); break;
			} else
				++char_addr;
		} else if(STREQN_NOCASE(char_addr,"n/a",3)) {
			cptr = char_addr + 3;
			if((char_addr = strstr(cptr, ",")) == 0x0) {
				fprintf(stderr,"%s: Expected ',' not found in assignment-specifying line!\n",func); break;
			} else
				++char_addr;
		}
		/*
		Since my code only supports Mersenne and Fermat-number moduli, check to ensure
		that k = 1, b = 2, c = (+1 or -1) and (n prime if c = -1, n  =  2^m if c = +1):
		*/
		i = (int)strtol(char_addr, &cptr, 10);
		if(i != 1) {
			fprintf(stderr,"%s: In modulus expression m = k*b^n+c, only k = 1 currently supported!\n",func); break;
		}
		if((char_addr = strstr(cptr, ",")) == 0x0) {
			fprintf(stderr,"%s: Expected ',' not found in assignment-specifying line!\n",func); break;
		}
		i = (int)strtol(char_addr+1, &cptr, 10);
		if(i != 2) {
			fprintf(stderr,"%s: In modulus expression m = k*b^n+c, only b = 2 currently supported!\n",func); break;
		}
		if((char_addr = strstr(cptr, ",")) == 0x0) {
			fprintf(stderr,"%s: Expected ',' not found in assignment-specifying line!\n",func); break;
		}
		*p = strtoull(char_addr+1, &cptr, 10);	ASSERT(*p != -1ull, "strtoull() overflow detected.");
		if(*p > PMAX) {
			fprintf(stderr,"%s: Exponent n in modulus expression m = k*b^n+c exceeds limit! (Suggest checking for unsigned overflow.)\n",func); break;
		}
		if((char_addr = strstr(cptr, ",")) == 0x0) {
			fprintf(stderr,"%s: Expected ',' not found in assignment-specifying line!\n",func); break;
		}
		i = (int)strtol(char_addr+1, &cptr, 10);
		if(ABS(i) != 1) {
			fprintf(stderr,"%s: In modulus expression m = k*b^n+c, only c = +-1 currently supported!\n",func); break;
		}
		if(i == -1) {
			uint32 phi32 = (*p >> 32);
			if((phi32 && !isPRP64(*p)) || (!phi32 && !is_prime((uint32)*p))) {
				fprintf(stderr,"%s: Mersenne exponent must be prime!\n",func); break;
			}
			MODULUS_TYPE = MODULUS_TYPE_MERSENNE;
		} else if(i == 1) {
			if(!isPow2_64(*p)) {
				fprintf(stderr,"%s: Fermat exponent must be a power of 2!\n",func); break;
			}
			*p = trailz64(*p);	// Code requires p contain Fermat-number *index* (not exponent), just as in a FermatTest assignment
			MODULUS_TYPE = MODULUS_TYPE_FERMAT;
		}
		return cptr;
	}
	// If we get here, return null *p and function values, indicating 'invalid assignment format':
	*p = 0ull;
	return 0x0;
}

/*********************/

/* v19: Add basic JSON-formatted result report. Examples:
	{"status":"C", "exponent":86749043, "worktype":"LL", "res64":"9EEA7CAD97A07648", "fft-length":4718592, "shift-count":6030412, "error-code":"00000000", "program":{"name":"Mlucas", "version":"18.0"}, "timestamp":"2019-11-11 01:23:45", "user":"madpoo", "computer":"mediaboy", "aid":"ABCDEF012456789 ABCDEF012456789"}
	{"status":"C", "exponent":110527, "worktype":"PRP-3", "res64":"E95075F756DD7BEB", "residue-type":1, "res2048":"E5E2DB84978E0355041AE377E588931B54FC75DCAD705044F21F17D0C8D5F524E98C535101C6DA9799F1433934FBAC2090761B1F4D8EA1F91AD63D03D477312E42F1CE7666C5E776A49A5BBDA146543C3CB1D74E0400CF6E81DF35173741289C76E69DB909726E50ECEE697F69A92E6BDF27A6AC6C9591EF97753F4555BABBFB26A385F78497ACAA4F7738A1E3C01564975DBDD3306C89FE7946B1523698BA334FAF2F53D74060BFDDDAF9D643E116D50DA7FDF2EB96CBC5D074602FDEDBD88E2706E0DED9324CEC6AD702016547E300748D6E5685C123CBB93744176B340B7DA6C1E478A685C774D554AAE5335C1FEBADD07A382A33BE1CE95075F756DD7BEB", "fft-length":6144, "shift-count":97673, "error-code":"00000000", "security-code":"F580BEFA", "program":{"name":"Prime95", "version":"29.8", "build":4, "port":10}, "timestamp":"2019-10-24 19:44:06", "errors":{"gerbicz":0}, "user":"gw_2", "computer":"Macbook_Pro"}
*/
/* v20: Added support for p-1 factoring results. Examples (these were actually found using gpuowl on GPU):
Factor found in stage 1:
	{"exponent":"102973951", "worktype":"PM1", "status":"F", "program":{"name":"Mlucas", "version":"20.0"}, "timestamp":"2020-02-25 03:35:38 UTC", "computer":"gfx906+sram-ecc-0", "aid":"341B9C13D982425C9C24DD5AA3AF96E7", "fft-length":5767168, "B1":1000000, "factors":["470377562071431809697977"]}
Factor found in stage 2:
	{"status":"F", "exponent":"107373143", "worktype":"PM1", "B1":"5500000", "fft-length":"6291456", "factors":["262356824147950958931679"], "program":{"name":"gpuowl", "version":"v6.11-520-g28dbf88"}, "computer":"gfx906+sram-ecc-0", "aid":"0A7F328173A3434EF690D1E7FF785484", "timestamp":"2021-02-25 14:12:05 UTC"}
No factor found:
	{"exponent":"103984877", "worktype":"PM1", "status":"NF", "program":{"name":"gpuowl", "version":"v6.11-142-gf54af2e"}, "timestamp":"2020-02-04 22:44:16 UTC", "user":"ewmayer", "computer":"gfx906+sram-ecc-0", "aid":"2927B92CB20B120F1353AC2F6FFB1C88", "fft-length":5767168, "B1":1000000, "B2":30000000}
2. B2 <= B1 means no stage 2 was run.
*/
/* v21:
Need to differentiate between PRP-CF results and the preceding PRP; set the otherwise-unused s2_partial flag to indicate PRP-CF.
*/
void generate_JSON_report(
	const uint32 isprime, const uint64 p, const uint32 n, const uint64 Res64, const char * Res2048, const char *timebuffer,
	const uint32 B1, const uint64 B2, const char *factor, const uint32 s2_partial,	// Quartet of p-1 fields
	char *p_cstr)	// p_cstr, takes the formatted output line; the preceding const-ones are inputs for that:
{
	int i,j,k;
	char ttype[16] = "\0", aid[33] = "\0";	// [test-type "PRP-4294967295" needs 15th | aid needs 33rd] char for \0
	const char prp_status[2] = {'C','P'};
	const char *pm1_status[2] = {"NF","F"};
	const char *false_or_true[2] = {"false","true"};
	// Attempt to read the 32-hex-char Primenet assignment ID for the just-completed assignment from WORKFILE.
	// v21: The completed assignment need not be the FIRST line of the workfile - the user may have
	// inserted other assignments above it while the (possibly months-long) run was in progress - so scan for the
	// line matching ESTRING rather than assuming line 1. If the workfile, or a matching line, is absent (e.g. the
	// user edited it away mid-run), proceed with an empty AID rather than aborting: the result MUST be reported
	// to the results file regardless of the workfile's state, else a months-long computation would be lost.
	char_addr = 0x0;
	const int curr_line_present = curr_workline_in_workfile();	// Prefer the exact line the run was started from
	if((fp = mlucas_fopen(WORKFILE, "r")) != 0x0) {
		// v20.1.1: consider only lines whose leading non-WS char is alphabetic; find the one matching the exponent:
		while(fgets(g_in_line, sizeof(g_in_line), fp) != 0x0) {
			char_addr = g_in_line; while(isspace((unsigned char)*char_addr)) { ++char_addr; }
			if(workline_is_completed_assignment(g_in_line, TEST_TYPE, curr_line_present))
				break;	// Found the just-completed assignment
			char_addr = 0x0;	// Not a match - keep looking (char_addr stays 0x0 if we exit the loop empty-handed)
		}
		fclose(fp); fp = 0x0;
	}
	if(!char_addr) {
		snprintf(cbuf,sizeof(cbuf), "WARNING: Just-completed exponent %s not found in %s file (edited away mid-run?) - reporting result without an assignment ID.\n",ESTRING,WORKFILE);
		mlucas_fprint(cbuf,1);
	} else {
		// Is there a Primenet-server 32-hexit assignment ID in the matching assignment line? If so, include it in the JSON output:
		char_addr = strstr(g_in_line, "=");
		if(char_addr) {
			char_addr++;
			while(isspace((unsigned char)*char_addr)) { ++char_addr; }	// Skip any whitespace following the equals sign
			if(is_hex_string(char_addr, 32) && STRNEQN(char_addr,"00000000000000000000000000000000",32))
				strncpy(aid,char_addr,32);
		}
	}
	// Bit layout follows the GIMPS server's convention: Jacobi-check failures in bits 4-7, roundoff in 8-13, Gerbicz in 20-23:
	const uint32 error_code = (MIN(NERR_JACOBI, 0xF) << 4) | (MIN(NERR_ROE, 0x3F) << 8) | (MIN(NERR_GCHECK, 0xF) << 20);
	// Write the result line. The 2 nested conditionals here are LL-or-PRP and has-AID-or-not:
	if(TEST_TYPE == TEST_TYPE_PRIMALITY) {
		snprintf(ttype,10,"LL");
		if(*aid) {
			snprintf(p_cstr,STR_MAX_LEN,"{\"status\":\"%c\", \"exponent\":%" PRIu64 ", \"worktype\":\"%s\", \"res64\":\"%016" PRIX64 "\", \"fft-length\":%u, \"shift-count\":%" PRIu64 ", \"error-code\":\"%08X\", \"errors\":{\"Roundoff\":%u, \"jacobi\":%u}, \"program\":{\"name\":\"Mlucas\", \"version\":\"%s\"}, \"timestamp\":\"%s\", \"aid\":\"%s\"}\n",prp_status[isprime],p,ttype,Res64,n,RES_SHIFT,error_code,NERR_ROE,NERR_JACOBI,VERSION,timebuffer,aid);
		} else {
			snprintf(p_cstr,STR_MAX_LEN,"{\"status\":\"%c\", \"exponent\":%" PRIu64 ", \"worktype\":\"%s\", \"res64\":\"%016" PRIX64 "\", \"fft-length\":%u, \"shift-count\":%" PRIu64 ", \"error-code\":\"%08X\", \"errors\":{\"Roundoff\":%u, \"jacobi\":%u}, \"program\":{\"name\":\"Mlucas\", \"version\":\"%s\"}, \"timestamp\":\"%s\"}\n",prp_status[isprime],p,ttype,Res64,n,RES_SHIFT,error_code,NERR_ROE,NERR_JACOBI,VERSION,timebuffer);
		}
	} else if(TEST_TYPE == TEST_TYPE_PRP && KNOWN_FACTORS[0]) {	// PRP-CF result
		// Print list of known factors used for CF test. Unlike the Primenet assignment formtting on the input side,
		// where all known factors are wrapped in a single bookending "" pair, the JSON needs ["factor1","factor2",..."].
		// We print that into cbuf, then include in full JSON result in p_cstr below:
		strcpy(cbuf, "[");	// Use cbuf as accumulator for loop below
		for(i = 0; KNOWN_FACTORS[i] != 0ull; i += 4) {
			k = mi64_getlen(KNOWN_FACTORS+i,4);	// k = number of nonzero limbs in curr_fac (alloc 4 limbs per in KNOWN_FACTORS[])
			// j = index of leading nonzero digit of decimal-string-printed factor:
			strcat( cbuf, "\"" );
			j = convert_mi64_base10_char(p_cstr, KNOWN_FACTORS+i, k, 0); strcat(cbuf, p_cstr+j);
			strcat( cbuf, "\"" );
			if(i < 36 && KNOWN_FACTORS[i+4])	// KNOWN_FACTORS alloc'ed for at most 10 factors of at most 4 limbs each
				strcat( cbuf, "," );
		}
		strcat( cbuf, "]");
		snprintf(ttype,sizeof(ttype),"PRP-%u",PRP_BASE);
		if(*aid) {
			snprintf(p_cstr,STR_MAX_LEN,"{\"status\":\"%c\", \"exponent\":%" PRIu64 ", \"known-factors\":%s, \"worktype\":\"%s\", \"res64\":\"%016" PRIX64 "\", \"residue-type\":5, \"res2048\":\"%s\", \"fft-length\":%u, \"shift-count\":%" PRIu64 ", \"error-code\":\"%08X\", \"errors\":{\"Roundoff\":%u, \"gerbicz\":%u}, \"program\":{\"name\":\"Mlucas\", \"version\":\"%s\"}, \"timestamp\":\"%s\", \"aid\":\"%s\"}\n",prp_status[isprime],p,cbuf,ttype,Res64,Res2048,n,RES_SHIFT,error_code,NERR_ROE,NERR_GCHECK,VERSION,timebuffer,aid);
		} else {
			snprintf(p_cstr,STR_MAX_LEN,"{\"status\":\"%c\", \"exponent\":%" PRIu64 ", \"known-factors\":%s, \"worktype\":\"%s\", \"res64\":\"%016" PRIX64 "\", \"residue-type\":5, \"res2048\":\"%s\", \"fft-length\":%u, \"shift-count\":%" PRIu64 ", \"error-code\":\"%08X\", \"errors\":{\"Roundoff\":%u, \"gerbicz\":%u}, \"program\":{\"name\":\"Mlucas\", \"version\":\"%s\"}, \"timestamp\":\"%s\"}\n",prp_status[isprime],p,cbuf,ttype,Res64,Res2048,n,RES_SHIFT,error_code,NERR_ROE,NERR_GCHECK,VERSION,timebuffer);
		}
	} else if(TEST_TYPE == TEST_TYPE_PRP) {	// Only support type-1 PRP tests, so hardcode that subfield:
		snprintf(ttype,sizeof(ttype),"PRP-%u",PRP_BASE);
		if(*aid) {
			snprintf(p_cstr,STR_MAX_LEN,"{\"status\":\"%c\", \"exponent\":%" PRIu64 ", \"worktype\":\"%s\", \"res64\":\"%016" PRIX64 "\", \"residue-type\":1, \"res2048\":\"%s\", \"fft-length\":%u, \"shift-count\":%" PRIu64 ", \"error-code\":\"%08X\", \"errors\":{\"Roundoff\":%u, \"gerbicz\":%u}, \"program\":{\"name\":\"Mlucas\", \"version\":\"%s\"}, \"timestamp\":\"%s\", \"aid\":\"%s\"}\n",prp_status[isprime],p,ttype,Res64,Res2048,n,RES_SHIFT,error_code,NERR_ROE,NERR_GCHECK,VERSION,timebuffer,aid);
		} else {
			snprintf(p_cstr,STR_MAX_LEN,"{\"status\":\"%c\", \"exponent\":%" PRIu64 ", \"worktype\":\"%s\", \"res64\":\"%016" PRIX64 "\", \"residue-type\":1, \"res2048\":\"%s\", \"fft-length\":%u, \"shift-count\":%" PRIu64 ", \"error-code\":\"%08X\", \"errors\":{\"Roundoff\":%u, \"gerbicz\":%u}, \"program\":{\"name\":\"Mlucas\", \"version\":\"%s\"}, \"timestamp\":\"%s\"}\n",prp_status[isprime],p,ttype,Res64,Res2048,n,RES_SHIFT,error_code,NERR_ROE,NERR_GCHECK,VERSION,timebuffer);
		}
	} else if(TEST_TYPE == TEST_TYPE_PM1) {	// For p-1 assume there was an AID in the assignment, even if an all-0s one:
		snprintf(ttype,10,"P-1");
		if(!strlen(factor)) {	// No factor was found:
		  if(*aid) {
			snprintf(p_cstr,STR_MAX_LEN,"{\"status\":\"%s\", \"exponent\":%" PRIu64 ", \"worktype\":\"%s\", \"fft-length\":%u, \"B1\":%u, \"B2\":%" PRIu64 ", \"error-code\":\"%08X\", \"errors\":{\"Roundoff\":%u, \"gerbicz\":%u, \"jacobi\":%u}, \"program\":{\"name\":\"Mlucas\", \"version\":\"%s\"}, \"timestamp\":\"%s\", \"aid\":\"%s\"}\n",pm1_status[0],p,ttype,n,B1,B2,error_code,NERR_ROE,NERR_GCHECK,NERR_JACOBI,VERSION,timebuffer,aid);
		  } else {
			snprintf(p_cstr,STR_MAX_LEN,"{\"status\":\"%s\", \"exponent\":%" PRIu64 ", \"worktype\":\"%s\", \"fft-length\":%u, \"B1\":%u, \"B2\":%" PRIu64 ", \"error-code\":\"%08X\", \"errors\":{\"Roundoff\":%u, \"gerbicz\":%u, \"jacobi\":%u}, \"program\":{\"name\":\"Mlucas\", \"version\":\"%s\"}, \"timestamp\":\"%s\"}\n",pm1_status[0],p,ttype,n,B1,B2,error_code,NERR_ROE,NERR_GCHECK,NERR_JACOBI,VERSION,timebuffer);
		  }
		} else {	// The factor in the eponymous arglist field was found:
		  if(B2 <= B1) {	// No stage 2 was run
		   if(*aid) {
			snprintf(p_cstr,STR_MAX_LEN,"{\"status\":\"%s\", \"exponent\":%" PRIu64 ", \"worktype\":\"%s\", \"fft-length\":%u, \"B1\":%u, \"factors\":[\"%s\"], \"program\":{\"name\":\"Mlucas\", \"version\":\"%s\"}, \"timestamp\":\"%s\", \"aid\":\"%s\"}\n",pm1_status[1],p,ttype,n,B1,factor,VERSION,timebuffer,aid);
		   } else {
			snprintf(p_cstr,STR_MAX_LEN,"{\"status\":\"%s\", \"exponent\":%" PRIu64 ", \"worktype\":\"%s\", \"fft-length\":%u, \"B1\":%u, \"factors\":[\"%s\"], \"program\":{\"name\":\"Mlucas\", \"version\":\"%s\"}, \"timestamp\":\"%s\"}\n",pm1_status[1],p,ttype,n,B1,factor,VERSION,timebuffer);
		   }
		  } else {	// Include B2 and flag indicating whether the s2 interval was completely covered or not. Factor must be in "" due to possibility of > 64-bit, which overflows a JSON int:
		   if(*aid) {
			snprintf(p_cstr,STR_MAX_LEN,"{\"status\":\"%s\", \"exponent\":%" PRIu64 ", \"worktype\":\"%s\", \"fft-length\":%u, \"B1\":%u, \"B2\":%" PRIu64 ", \"partial-stage-2\":%s, \"factors\":[\"%s\"], \"program\":{\"name\":\"Mlucas\", \"version\":\"%s\"}, \"timestamp\":\"%s\", \"aid\":\"%s\"}\n",pm1_status[1],p,ttype,n,B1,B2,false_or_true[s2_partial],factor,VERSION,timebuffer,aid);
		   } else {
			snprintf(p_cstr,STR_MAX_LEN,"{\"status\":\"%s\", \"exponent\":%" PRIu64 ", \"worktype\":\"%s\", \"fft-length\":%u, \"B1\":%u, \"B2\":%" PRIu64 ", \"partial-stage-2\":%s, \"factors\":[\"%s\"], \"program\":{\"name\":\"Mlucas\", \"version\":\"%s\"}, \"timestamp\":\"%s\"}\n",pm1_status[1],p,ttype,n,B1,B2,false_or_true[s2_partial],factor,VERSION,timebuffer);
		   }
		  }
	}
	} else
		ASSERT(0, "Unsupported test type!");
}

/*********************/

// Sets function pointers for DIF|DIT pass1 based on value of radix0:
void dif1_dit1_func_name(
	const int radix0,
	void (**func_dif_pass1)(double [], int),
	void (**func_dit_pass1)(double [], int)
) {
  switch(radix0) {
	case  5:	*func_dif_pass1 =  radix5_dif_pass1;	*func_dit_pass1 =  radix5_dit_pass1;	break;
	case  6:	*func_dif_pass1 =  radix6_dif_pass1;	*func_dit_pass1 =  radix6_dit_pass1;	break;
	case  7:	*func_dif_pass1 =  radix7_dif_pass1;	*func_dit_pass1 =  radix7_dit_pass1;	break;
	case  8:	*func_dif_pass1 =  radix8_dif_pass1;	*func_dit_pass1 =  radix8_dit_pass1;	break;
	case  9:	*func_dif_pass1 =  radix9_dif_pass1;	*func_dit_pass1 =  radix9_dit_pass1;	break;
	case 10:	*func_dif_pass1 = radix10_dif_pass1;	*func_dit_pass1 = radix10_dit_pass1;	break;
	case 11:	*func_dif_pass1 = radix11_dif_pass1;	*func_dit_pass1 = radix11_dit_pass1;	break;
	case 12:	*func_dif_pass1 = radix12_dif_pass1;	*func_dit_pass1 = radix12_dit_pass1;	break;
	case 13:	*func_dif_pass1 = radix13_dif_pass1;	*func_dit_pass1 = radix13_dit_pass1;	break;
	case 14:	*func_dif_pass1 = radix14_dif_pass1;	*func_dit_pass1 = radix14_dit_pass1;	break;
	case 15:	*func_dif_pass1 = radix15_dif_pass1;	*func_dit_pass1 = radix15_dit_pass1;	break;
	case 16:	*func_dif_pass1 = radix16_dif_pass1;	*func_dit_pass1 = radix16_dit_pass1;	break;
	case 18:	*func_dif_pass1 = radix18_dif_pass1;	*func_dit_pass1 = radix18_dit_pass1;	break;
	case 20:	*func_dif_pass1 = radix20_dif_pass1;	*func_dit_pass1 = radix20_dit_pass1;	break;
	case 22:	*func_dif_pass1 = radix22_dif_pass1;	*func_dit_pass1 = radix22_dit_pass1;	break;
	case 24:	*func_dif_pass1 = radix24_dif_pass1;	*func_dit_pass1 = radix24_dit_pass1;	break;
	case 26:	*func_dif_pass1 = radix26_dif_pass1;	*func_dit_pass1 = radix26_dit_pass1;	break;
	case 28:	*func_dif_pass1 = radix28_dif_pass1;	*func_dit_pass1 = radix28_dit_pass1;	break;
	case 30:	*func_dif_pass1 = radix30_dif_pass1;	*func_dit_pass1 = radix30_dit_pass1;	break;
	case 32:	*func_dif_pass1 = radix32_dif_pass1;	*func_dit_pass1 = radix32_dit_pass1;	break;
	case 36:	*func_dif_pass1 = radix36_dif_pass1;	*func_dit_pass1 = radix36_dit_pass1;	break;
	case 40:	*func_dif_pass1 = radix40_dif_pass1;	*func_dit_pass1 = radix40_dit_pass1;	break;
	case 44:	*func_dif_pass1 = radix44_dif_pass1;	*func_dit_pass1 = radix44_dit_pass1;	break;
	case 48:	*func_dif_pass1 = radix48_dif_pass1;	*func_dit_pass1 = radix48_dit_pass1;	break;
	case 52:	*func_dif_pass1 = radix52_dif_pass1;	*func_dit_pass1 = radix52_dit_pass1;	break;
	case 56:	*func_dif_pass1 = radix56_dif_pass1;	*func_dit_pass1 = radix56_dit_pass1;	break;
	case 60:	*func_dif_pass1 = radix60_dif_pass1;	*func_dit_pass1 = radix60_dit_pass1;	break;
	case 63:	*func_dif_pass1 = radix63_dif_pass1;	*func_dit_pass1 = radix63_dit_pass1;	break;
	case 64:	*func_dif_pass1 = radix64_dif_pass1;	*func_dit_pass1 = radix64_dit_pass1;	break;
//	case 112:	*func_dif_pass1 = radix112_dif_pass1;	*func_dit_pass1 = radix112_dit_pass1;	break;
//	case 120:	*func_dif_pass1 = radix120_dif_pass1;	*func_dit_pass1 = radix120_dit_pass1;	break;
	case 128:	*func_dif_pass1 = radix128_dif_pass1;	*func_dit_pass1 = radix128_dit_pass1;	break;
	case 144:	*func_dif_pass1 = radix144_dif_pass1;	*func_dit_pass1 = radix144_dit_pass1;	break;
	case 160:	*func_dif_pass1 = radix160_dif_pass1;	*func_dit_pass1 = radix160_dit_pass1;	break;
	case 176:	*func_dif_pass1 = radix176_dif_pass1;	*func_dit_pass1 = radix176_dit_pass1;	break;
	case 192:	*func_dif_pass1 = radix192_dif_pass1;	*func_dit_pass1 = radix192_dit_pass1;	break;
	case 208:	*func_dif_pass1 = radix208_dif_pass1;	*func_dit_pass1 = radix208_dit_pass1;	break;
	case 224:	*func_dif_pass1 = radix224_dif_pass1;	*func_dit_pass1 = radix224_dit_pass1;	break;
	case 240:	*func_dif_pass1 = radix240_dif_pass1;	*func_dit_pass1 = radix240_dit_pass1;	break;
	case 256:	*func_dif_pass1 = radix256_dif_pass1;	*func_dit_pass1 = radix256_dit_pass1;	break;
	case 288:	*func_dif_pass1 = radix288_dif_pass1;	*func_dit_pass1 = radix288_dit_pass1;	break;
	case 320:	*func_dif_pass1 = radix320_dif_pass1;	*func_dit_pass1 = radix320_dit_pass1;	break;
	case 352:	*func_dif_pass1 = radix352_dif_pass1;	*func_dit_pass1 = radix352_dit_pass1;	break;
	case 384:	*func_dif_pass1 = radix384_dif_pass1;	*func_dit_pass1 = radix384_dit_pass1;	break;
	case 512:	*func_dif_pass1 = radix512_dif_pass1;	*func_dit_pass1 = radix512_dit_pass1;	break;
	case 768:	*func_dif_pass1 = radix768_dif_pass1;	*func_dit_pass1 = radix768_dit_pass1;	break;
	case 960:	*func_dif_pass1 = radix960_dif_pass1;	*func_dit_pass1 = radix960_dit_pass1;	break;
	case 992:	*func_dif_pass1 = radix992_dif_pass1;	*func_dit_pass1 = radix992_dit_pass1;	break;
	case 1008:	*func_dif_pass1 = radix1008_dif_pass1;	*func_dit_pass1 = radix1008_dit_pass1;	break;
	case 1024:	*func_dif_pass1 = radix1024_dif_pass1;	*func_dit_pass1 = radix1024_dit_pass1;	break;
	case 4032:	*func_dif_pass1 = radix4032_dif_pass1;	*func_dit_pass1 = radix4032_dit_pass1;	break;
//	case 4096:	*func_dif_pass1 = radix4096_dif_pass1;	*func_dit_pass1 = radix4096_dit_pass1;	break;
	default:
		sprintf(cbuf,"ERROR: radix %d not available for [dif,dit] pass1. Halting...\n",radix0); fprintf(stderr,"%s", cbuf);	ASSERT(0,cbuf);
  }
}

/*********************/

/* Read known factors starting from a char-ptr corr. to a line of worktodo file or substring of such, in
double-quote-and comma-delimited "factor1,factor2,...,factorN" format. Each alleged known-factor is checked for
correctness (in both the is-base-2-Fermat-PRP and divides-the-modulus senses), with factors limited to < 2^256;
the factors are stored in the global KNOWN_FACTORS[], with a limit of 10 known factors per household.
Assumes: Modulus type and binary exponent have been set prior to function call;
Returns: The number of factors read in.
*/
uint32 extract_known_factors(uint64 p, char *fac_start) {
	uint32 i, findex, lenf, nchar, nfac = 0;
	uint64 *fac = 0x0, *kfac = 0x0, twop[4], quo[4],rem[4];	// fac = ptr to each mi64-converted factor input string;
											// kfac = ptr to the KNOWN_FACTORS[] slot that factor was just stored in;
	uint256 p256,q256,res256;
	char *cptr = fac_start+1;
	ASSERT(fac_start[0] == '\"',"Known-factors line of worktodo must consist of a comma-separated list of such enclosed in double-quotes!");
	/* If it's a Fermat number, need to check size of 2^ESTRING: */
	if(MODULUS_TYPE == MODULUS_TYPE_FERMAT) {
		findex = (uint32)p;
		if(findex <= MAX_PRIMALITY_TEST_BITS)
			p = (uint64)1 << findex;
		else
			ASSERT(0,"nbits_in_p <= MAX_PRIMALITY_TEST_BITS");
	}
	// Factors separated by commas (first clause of while()); list terminated with " (2nd clause):
	while((char_addr = strstr(cptr,",")) != 0x0 || (char_addr = strstr(cptr,"\"")) != 0x0) {
		nchar = char_addr - cptr;
		strncpy(cbuf,cptr,nchar);	cbuf[nchar] = '\0';	// Extract current-factor-as-string into cbuf
		// Convert stringified factor f to mi64 form:
		lenf = 0; fac = convert_base10_char_mi64(cbuf, &lenf);	// This does the mem-alloc for us
		ASSERT(lenf > 0, "Error converting known-factor string!");
		ASSERT(lenf < 5, "known-factor out of range, must be < 2^256!");
		// Make sure the alleged factor is of the proper form:
		// For Mersenne M(p), q = 2.k.p + 1, with p prime; For Fermat F_n = 2^2^n+1, q = k.2^(n+2) + 1
		// and we store the binary exponent 2^n in p, and 2^(n+2) in twop (yes, a misnomer in this case):
		if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE) {
			mi64_set_eq_scalar(twop,p<<1,lenf);	ASSERT(p < 0x8000000000000000ull, "Mersenne exponent limited to 63 bits!");
		} else {
			mi64_set_eq_scalar(twop,p<<2,lenf);	ASSERT(p < 0x4000000000000000ull, "Fermat-number index must be < 62!");
		}
		mi64_div(fac,twop, lenf,lenf, quo,rem);
		i = mi64_cmp_eq_scalar(rem,1ull,lenf);	ASSERT(i,"Factor not of required form!");
		// Alloc 4 limbs per factor in KNOWN_FACTORS; if current factor needs just 1 there's no uninited
		// problem with the high limbs since KNOWN_FACTORS is zeroed at start of each new assignment:
		ASSERT(nfac < 10, "Limit of 10 known factors!");
		mi64_set_eq(KNOWN_FACTORS + 4*nfac++,fac,lenf);
		// Verify that F is a base-3 Fermat-PRP via binary modpow, 3^(q-1) == 1 (mod q):
		ASSERT(mi64_pprimeF(fac,3ull,lenf),"Factor-is-base-3-PRP check fails!");
		// Verify that it's a factor via binary modpow. Must test the factor we just parsed, which the above
		// mi64_set_eq stored - zero-padded to 4 limbs - in slot (nfac-1), *not* KNOWN_FACTORS[0..3]: using the
		// latter made the check a no-op for every factor after the first, so a non-dividing 2nd..10th factor
		// was only caught much later, by the C = N/F remainder ASSERT in Suyama_CF_PRP:
		kfac = KNOWN_FACTORS + 4*(nfac-1);
		p256.d0 = p; p256.d1 = p256.d2 = p256.d3 = 0ull;
		q256.d0 = kfac[0];	q256.d1 = kfac[1];	q256.d2 = kfac[2];	q256.d3 = kfac[3];
		res256 = twopmmodq256(p256,q256);
		if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE) {
			i = CMPEQ256(res256,ONE256);
		} else {
			res256.d0 += 1ull;	// Fermat case: check that 2^p == -1 == q - 1 (mod q):
			i = CMPEQ256(res256,q256);
		}
		if(!i) {
			// %.*s, not %s, on cbuf: it holds the factor token as it appeared in the worktodo line,
			// whose length is bounded only by cbuf itself (STR_MAX_LEN*3), while g_cstr is STR_MAX_LEN -
			// so the compiler cannot rule out truncation, and a truncated factor would leave the user
			// unable to tell which entry the message is asking them to correct. A 256-bit factor needs
			// at most 78 digits, so a quarter of g_cstr is ample and makes the bound provable:
			snprintf(g_cstr,sizeof(g_cstr),"%s: known-factor #%u [%.*s] of this assignment does not divide the modulus ... please correct or remove that entry.",WORKFILE,nfac,(int)(sizeof(g_cstr)/4),cbuf);
			ASSERT(0,g_cstr);
		}
		// If find any duplicate-entries in input list, warn & remove:
		if(nfac > 1) {
			for(i = 0; i < nfac-1; i++) {
				// Incremented nfac already, so just-added entry in slot (nfac-1):
				if(mi64_cmp_eq(KNOWN_FACTORS + 4*i, KNOWN_FACTORS + 4*(nfac-1), 4)) {
					mi64_clear(KNOWN_FACTORS + 4*(--nfac), 4);
					fprintf(stderr, "WARNING: p = %" PRIu64 ", known-factor list entry %s is a duplicate ... removing.\n",p,cbuf);
				}
			}
		}
		// v21: convert_base10_char_mi64() allocs the fac[] vector and hands ownership to us, so release it
		// before converting the next factor - otherwise each factor of each PRP-CF/p-1 assignment leaks:
		free((void *)fac);	fac = 0x0;
		cptr = char_addr+1;	// Advance 1-char past the current , or "
	}
	if(char_addr != 0x0) {
		snprintf(cbuf, sizeof(cbuf), "%s: Unrecognized token sequence in parsing known-factors portion of assignment: \"%s\".",WORKFILE,fac_start);	ASSERT(0,cbuf);
	}
	ASSERT(nfac != 0,"Must specify at least one known factor!");
// A bit of just-for-fun code: For smaller moduli N, use mi64 utils to see if cofactor C is a base-3 PRP:
#if 0
	const char mod_type[2] = {'-','+'}, *is_prp[] = {"is not","is"}, exclam[2] = {'.','!'};
	int j,k;
	uint64 *mvec = 0x0, *qvec = 0x0, itmp64;
	j = (p+63+(MODULUS_TYPE == MODULUS_TYPE_FERMAT))>>6;	// # of 64-bit limbs
	mvec = ALLOC_UINT64(mvec,j);	// Modulus N
	qvec = ALLOC_UINT64(qvec,j);	// Quotient stores cofactor C = N/F
	if(!mvec || !qvec) {
		sprintf(cbuf, "ERROR: unable to allocate arrays mvec,qvec in extract_known_factors.\n"); fprintf(stderr,"%s", cbuf);
		ASSERT(0,cbuf);
	}

	// Compute Modulus N ... note mi64-vecs have no cache-oriented element padding:
	mvec[j-1] = 0ull;
	if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE) {
		itmp64 = -1ull;
		// Loop rather than call to mi64_set_eq_scalar here, since need to set all elts = -1:
		for(i = 0; i < j; i++) { mvec[i] = itmp64; }
		mvec[j-1] >>= 64-(p&63);	// Leading word needs >> to leave just low p%64 bits set
	} else {
		// j = uint64 vector length; init sans the leading '1' word, then increment prior to mi64_div
		mi64_clear(mvec,j);
		mvec[j++] = mvec[0] = 1ull;	// Post-increment here
	}

	// Multiply each known-factor with current partial product of factors.
	// Use BASE_MULTIPLIER_BITS to store factor product here, but need curr_fac[] for intermediate partial products:
	BASE_MULTIPLIER_BITS[0] = 1ull;	lenf = 1;
	// Same three defects as the factor-product loop in Suyama_CF_PRP(), in the same shape - see the comments
	// there. KNOWN_FACTORS[] holds up to 10 factors of up to 4 limbs each, so their product needs up to 40
	// limbs, not 20; the loop needs an explicit i-bound because KNOWN_FACTORS[] has exactly that many elts
	// and so carries no 0-sentinel past the last one; and the size check has to precede the write it guards:
	const uint32 nlimb_kf = sizeof(KNOWN_FACTORS)/sizeof(KNOWN_FACTORS[0]);	// = 40
	uint64 curr_fac[sizeof(KNOWN_FACTORS)/sizeof(KNOWN_FACTORS[0])];
	for(i = 0; i < nlimb_kf && KNOWN_FACTORS[i] != 0ull; i += 4) {
		k = mi64_getlen(KNOWN_FACTORS+i,4);	// k = number of nonzero limbs in curr_fac (alloc 4 limbs per in KNOWN_FACTORS[])
		// mi64_mul_vector writes (lenf + k) limbs of curr_fac[], so bounds-check the write *before* it happens:
		ASSERT(lenf+k <= nlimb_kf, "Product of factors too large to fit into curr_fac[]!");
		// Multiply factor into current partial product of factors; use curr_fac[] array to store product to work around none-of-3-input-pointers-may-coincide restriction in mi64_mul_vector:
		mi64_mul_vector(BASE_MULTIPLIER_BITS,lenf, KNOWN_FACTORS+i,k, curr_fac,&lenf);
		mi64_set_eq(BASE_MULTIPLIER_BITS,curr_fac,lenf);
	}
	ASSERT(lenf <= nlimb_kf, "Product of factors too large to fit into curr_fac[]!");

	// Since F << N, use Mont-mul-div for C - quotient overwrites N, no rem-vec needed, just verify that F is in fact a divisor:
	ASSERT(1 == mi64_div(mvec,BASE_MULTIPLIER_BITS, j,lenf, qvec,0x0), "C = N/F should have 0 remainder!");
	k = mi64_getlen(qvec,j);	// j = number of nonzero limbs in cofactor C
	i = mi64_pprimeF(qvec,3,k);
	printf("2^%" PRIu64 " %c 1 %s a base-3 Fermat-PRP%c\n",p,mod_type[MODULUS_TYPE == MODULUS_TYPE_FERMAT],is_prp[i],exclam[i]);
	free((void *)mvec);	mvec = 0x0;
	exit(0);
#endif
	return nfac;
}

/*********************/

/*
If p != 0 (this requires vec2 == 0x0):
	For (MODULUS_TYPE == MODULUS_TYPE_[FERMAT|MERSENNE]), take GCD of 2^p[+|-]1 and nlimb resarr[],
	with nlimb := ceiling(p/64). A nonzero return value indicates a nontrivial GCD, after dividing
	out any known factors stored in the extern KNOWN_FACTORS array.
If p == 0 (this requires vec2 != 0x0):
	Take GCD of the 2 nlimb-inputs vec1[] and vec2[].
	A nonzero return value indicates a nontrivial GCD.
The decimal value of the GCD is returned in gcd_str, presumed to be dimensioned >= 1024 chars:
*/
uint32 gcd(uint32 stage, uint64 p, uint64 *vec1, uint64 *vec2, uint32 nlimb, char *const gcd_str) {
#if !INCLUDE_GMP
	#warning INCLUDE_GMP defined == 0 at compile time ... No GCDs will be done on p-1 outputs.
	snprintf(cbuf,sizeof(cbuf),"INCLUDE_GMP defined == 0 at compile time ... No GCD will be done.\n");
	mlucas_fprint(cbuf,1);
	return 0;	// If user turns off p-1 support, keep the decl of gcd() to allow pm1.c to build
#else
	// Unlike standard types and Mlucas internal structs, GMP objects must be declared before any expressions,
	// else GCC emits "error: a label can only be part of a statement and a declaration is not a statement":
	mpz_t gmp_arr1, gmp_arr2, gmp_one, gmp_d, gmp_r, gmp_q;
	mp_bitcnt_t gmp_exp;
	size_t gmp_size, sz1,sz2;
	uint32 i, retval = 0;
	double tdiff = 0.0, clock1, clock2;
	clock1 = getRealTime();
	ASSERT(vec1 != 0x0, "Null-pointer vec1 input to GCD()!");
	ASSERT(!(p && vec2), "One and only one of p and vec2 args to GCD() must be non-null!");
	mpz_init(gmp_arr1); mpz_init(gmp_arr2);
	// Init divisor, remainder, quotient, in case of nontrivial raw GCD and >= 1 known factors:
	mpz_init(gmp_d); mpz_init(gmp_r); mpz_init(gmp_q);
	mpz_init_set_ui(gmp_one,1ull); gmp_exp = p;
	// Import vec1 into GMP array1, least-sign. element first, host byte order within each word, at 64-bit width:
	mpz_import(gmp_arr1, nlimb, -1, sizeof(uint64), 0, 0, vec1);
	if(p != 0) {
		ASSERT(nlimb == (p + 63 + (MODULUS_TYPE == MODULUS_TYPE_FERMAT))>>6, "Bad inputs to GCD()!");
		mpz_mul_2exp(gmp_arr2, gmp_one,gmp_exp);
		if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE)	// 2^p-1:
			mpz_sub(gmp_arr2, gmp_arr2,gmp_one);
		else if(MODULUS_TYPE == MODULUS_TYPE_FERMAT)// F(m): p holds 2^m, so F(m) = 2^p+1:
			mpz_add(gmp_arr2, gmp_arr2,gmp_one);
	} else {
		mpz_import(gmp_arr2, nlimb, -1, sizeof(uint64), 0, 0, vec2);
	}
	sz1 = mpz_sizeinbase(gmp_arr1,2);// gmp_printf("Input1 has %" PRIu64 " bits\n",sz1);
	sz2 = mpz_sizeinbase(gmp_arr2,2);// gmp_printf("Input2 has %" PRIu64 " bits\n",sz2);
	// Take gcd and return in gmp_arr1:
	mpz_gcd(gmp_arr1, gmp_arr1,gmp_arr2);
	gmp_size = mpz_sizeinbase(gmp_arr1,2);
	if(gmp_size < 2) {
		goto gcd_return;	// GCD = 0 or 1
	} else {
		if(KNOWN_FACTORS[0]) fprintf(stderr,"Raw GCD has %" PRIu64 " bits ... dividing out any known factors...\n",(uint64)gmp_size);
		for(i = 0; i < 40; i += 4) {	// Current limit = 10 factors, each stored in a 4-limb field, i.e. < 2^256
			if(!KNOWN_FACTORS[i])
				break;
			mpz_import(gmp_d, 4, -1, sizeof(uint64), 0, 0, KNOWN_FACTORS+i);
			mpz_tdiv_qr(gmp_q,gmp_r, gmp_arr1,gmp_d);
			if(!mpz_size(gmp_r))	// This known factor divides the GCD; replace the latter with the quotient:
				mpz_set(gmp_arr1, gmp_q);
		}
	}
	// Recompute bitlength of GCD
	gmp_size = mpz_sizeinbase(gmp_arr1,2);
	if(gmp_size < 2)
		goto gcd_return;	// GCD = 0 or 1
	// Now the base-10 digit count:
	gmp_size = mpz_sizeinbase(gmp_arr1,10);
	// Anything >= 900 digits (~90% the value of our STR_MAX_LEN dimensioning of I/O strings) treated as suspect:
	if(gmp_size >= 900) {
		snprintf(cbuf,sizeof(cbuf), "GCD has %u digits -- possible data corruption, aborting.\n",(uint32)gmp_size);
		mlucas_fprint(cbuf,0); ASSERT(0,cbuf);
	}
	retval = 1;
gcd_return:
	if(!p) {
		// gcd_str is a char*-typed parameter here (caller's actual array is dimensioned
		// STR_MAX_LEN, see this function's header comment) - sizeof(gcd_str) would just be
		// the pointer size, silently truncating the printed value, so use STR_MAX_LEN directly:
		gmp_snprintf(gcd_str,STR_MAX_LEN,"%Zd",gmp_arr1);
		gmp_snprintf(cbuf,sizeof(cbuf),"GCD(A[%" PRIu64 " bits], B[%" PRIu64 " bits]) = %s\n",sz1,sz2,gcd_str);
	} else if(retval) {
		gmp_snprintf(gcd_str,STR_MAX_LEN,"%Zd",gmp_arr1);
		gmp_snprintf(cbuf,sizeof(cbuf),"Found %u-digit factor in Stage %u: %s\n",gmp_size,stage,gcd_str);
	} else {	// Caller can use either return value or empty gcd_str as proxy for "no factor found"
		gcd_str[0] = '\0';
		gmp_snprintf(cbuf,sizeof(cbuf),"Stage %u: No factor found.\n",stage);
	}
	mlucas_fprint(cbuf,1);
	clock2 = getRealTime(); tdiff = clock2 - clock1;
	snprintf(cbuf,sizeof(cbuf),"Time for GCD =%s\n",get_time_str(tdiff));
	mlucas_fprint(cbuf,1);
	// Done with the GMP arrays ... note gmp_one is inited via mpz_init_set_ui(), which unlike mpz_init()
	// does allocate limb storage, thus needs clearing just like the rest:
	mpz_clear(gmp_arr1); mpz_clear(gmp_arr2); mpz_clear(gmp_one); mpz_clear(gmp_d); mpz_clear(gmp_r); mpz_clear(gmp_q);
	return retval;
#endif	// INCLUDE_GMP ?
}

/*********************/

/*
For (MODULUS_TYPE == MODULUS_TYPE_[FERMAT|MERSENNE]), computes inverse (mod 2^p[+|-]1)
of vec1[] and returns it in vec2[].
GMP mod-inverse; arglist as for mpz_gcd but also returns int:

		int mpz_invert (mpz t rop, const mpz t op1, const mpz t op2)

	Compute the inverse of op1 modulo op2 and put the result in rop. If the inverse exists, the
	return value is non-zero and rop will satisfy 0 ≤ rop < |op2| (with rop = 0 possible only when
	|op2| = 1, i.e., in the somewhat degenerate zero ring). If an inverse doesn’t exist the return
	value is zero and rop is undefined. The behaviour of this function is undefined when op2 = 0.
*/
void modinv(uint64 p, uint64 *vec1, uint64 *vec2, uint32 nlimb) {
#if !INCLUDE_GMP
	#warning INCLUDE_GMP defined == 0 at compile time ... No MODINV support.
	// If user turns off p-1 support, keep the decl of modinv() to allow pm1.c to build
	mi64_clear(vec2,nlimb);	// Return 0
#else
	// Unlike standard types and Mlucas internal structs, GMP objects must be declared before any expressions,
	// else GCC emits "error: a label can only be part of a statement and a declaration is not a statement":
	mpz_t gmp_arr1, gmp_arr2, gmp_one;
	mp_bitcnt_t gmp_exp;
	uint32 i, retval = 0;
	size_t inv_limbs;
	uint64 *export_result_addr;
	ASSERT(vec1 != 0x0 && vec2 != 0x0, "Null-pointer input to MODINV()!");
	mpz_init(gmp_arr1); mpz_init(gmp_arr2);
	mpz_init_set_ui(gmp_one,1ull); gmp_exp = p;
	// Import vec1 into GMP array1, least-sign. element first, host byte order within each word, at 64-bit width:
	// void mpz_import (mpz_t rop, size_t count, int order, size_t size, int	[Function] endian, size_t nails, const void *op)
	mpz_import(gmp_arr1, nlimb, -1, sizeof(uint64), 0, 0, vec1);
	ASSERT((p != 0) && (nlimb == (p + 63 + (MODULUS_TYPE == MODULUS_TYPE_FERMAT))>>6), "Bad inputs to MODINV()!");
	mpz_mul_2exp(gmp_arr2, gmp_one,gmp_exp);
	if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE)	// 2^p-1:
		mpz_sub(gmp_arr2, gmp_arr2,gmp_one);
	else if(MODULUS_TYPE == MODULUS_TYPE_FERMAT)// F(m): p holds 2^m, so F(m) = 2^p+1:
		mpz_add(gmp_arr2, gmp_arr2,gmp_one);
//	gmp_printf("Input1 has %" PRIu64 " bits\n",mpz_sizeinbase(gmp_arr1,2));
//	gmp_printf("Input2 has %" PRIu64 " bits\n",mpz_sizeinbase(gmp_arr2,2));
	/*
	GMP mod-inverse; arglist as for mpz_gcd but also returns int:

		int mpz_invert (mpz t rop, const mpz t op1, const mpz t op2)

	"Compute the inverse of op1 modulo op2 and put the result in rop. If the inverse exists, the
	return value is non-zero and rop will satisfy 0 ≤ rop < |op2| (with rop = 0 possible only when
	|op2| = 1, i.e., in the somewhat degenerate zero ring). If an inverse doesn’t exist the return
	value is zero and rop is undefined. The behaviour of this function is undefined when op2 = 0."
	*/
	// Return inverse in gmp_arr1:
	retval = mpz_invert(gmp_arr1, gmp_arr1,gmp_arr2);
	if(!retval) {
		snprintf(cbuf,sizeof(cbuf),"MODINV: Fatal error: inverse does not exist.\n");
		mlucas_fprint(cbuf,0); ASSERT(0,cbuf);
	}
	// Export the result from gmp_arr1 to destination array vec2:
	// void * mpz_export (void *rop, size_t *countp, int order, size_t size, int	[Function] endian, size_t nails, const mpz_t op)
	export_result_addr = mpz_export(vec2, &inv_limbs, -1, sizeof(uint64), 0, 0, gmp_arr1);
	ASSERT(inv_limbs <= nlimb && export_result_addr == vec2, "GMP was unable to export result to the specified target array!");
	// Explicitly zero any excess limbs left at top of vec2:
	for(i = inv_limbs; i < nlimb; i++) {
		vec2[i] = 0ull;
	}
	// Done with the GMP arrays ... gmp_one needs clearing as well, cf. the comment in gcd():
	mpz_clear(gmp_arr1); mpz_clear(gmp_arr2); mpz_clear(gmp_one);
#endif	// INCLUDE_GMP ?
}

/*********************/

/* v21: Jacobi-symbol residue check.

For an LL test of M(p) = 2^p - 1, p an odd prime, the iterates s_n satisfy J(s_n - 2 | M(p)) = -1 for every
n >= 1 whatever M(p)'s primality: s_n - 2 = (s_{n-1} - 2)(s_{n-1} + 2) with s_{n-1} + 2 = s_{n-2}^2 a square,
so the symbol telescopes to J(s_1 - 2 | M(p)) = J(12 | M(p)) = J(3 | M(p)) = -1 (M(p) = 1 mod 3, 3 mod 4).
A corrupted residue satisfies it with probability 1/2 - and the symbol is *invariant* under the recurrence from
one iteration after a corruption on (J(s_{n+1} - 2) = J(s_n - 2) J(s_{n-1}^2) = J(s_n - 2) once s_{n-1} is itself
an iterate of the corrupted value). So the checks see at most two independent values per corruption: the symbol
at the corrupted iteration itself, only if a check happens to run exactly there, and one further value shared
by every later check. A corruption mid-interval - the realistic case - gets one coin: caught with probability
1/2 by the first check after it, or never. This is therefore a cheap, weak check; the check cadence sets how
much work is lost when a corruption is caught, not the odds of catching it. It does not certify the result.
The circular residue shift is irrelevant to the symbol (J(2 | M(p)) = +1), but the -2 must be applied to the
unshifted value, i.e. the form convert_res_FP_bytewise() leaves in arrtmp[] and the savefiles hold.

Computes J(res - sub | N), N = 2^p -+ 1 per MODULUS_TYPE, res[] the shift-removed residue in little-endian
bytewise form. Only the low ceil(p/8) bytes are read, so stale high bytes in the top limb are harmless.
nlimb == 0 means res[0] is a small scalar (used for J(3|N) in the p-1 checks).
Returns +1, -1 or 0 and sets *tsec to the wall time taken. GMP's mpz_jacobi became subquadratic in 5.1.0;
the older quadratic version would take hours at 100M bits, so a build against an older GMP (or without GMP)
reports the check unavailable rather than run it. Measured (i9-10885H, GMP 6.3): 0.08 s at 1M bits, 28 s at
100M, 146 s at 332M, 259 s at 595M.
*/
int jacobi_check_available(void) {
#if INCLUDE_GMP && defined(__GNU_MP_RELEASE) && (__GNU_MP_RELEASE >= 50100)
	return 1;
#else
	return 0;
#endif
}

int jacobi_check(uint64 p, const uint64 *res, uint32 nlimb, uint32 sub, double *tsec) {
#if !(INCLUDE_GMP && defined(__GNU_MP_RELEASE) && (__GNU_MP_RELEASE >= 50100))
	(void)p; (void)res; (void)nlimb; (void)sub;
	if(tsec) *tsec = 0.0;
	return JACOBI_UNAVAILABLE;
#else
	// Unlike standard types and Mlucas internal structs, GMP objects must be declared before any expressions:
	mpz_t gmp_a, gmp_n;
	int jsym;
	double clock1, clock2;
	size_t nbytes;
	ASSERT(res != 0x0, "Null residue pointer input to jacobi_check()!");
	ASSERT(MODULUS_TYPE == MODULUS_TYPE_MERSENNE || MODULUS_TYPE == MODULUS_TYPE_FERMAT, "jacobi_check(): unsupported modulus type!");
	ASSERT(nlimb == 0 || nlimb >= (uint32)((p+63+(MODULUS_TYPE == MODULUS_TYPE_FERMAT))>>6), "jacobi_check(): nlimb too small for the exponent!");
	nbytes = (size_t)((p + (MODULUS_TYPE == MODULUS_TYPE_FERMAT) + 7)>>3);	// Fermat-mod residue may need the extra bit
	clock1 = getRealTime();
	mpz_init(gmp_a); mpz_init(gmp_n);
	if(nlimb == 0)	// nlimb == 0: res[0] is a small scalar, e.g. the p-1 base 3 when computing J(3|N)
		mpz_set_ui(gmp_a, (unsigned long)res[0]);
	else
		mpz_import(gmp_a, nbytes, -1, 1, 0, 0, res);	// least-significant byte first, host byte order within each byte
	mpz_ui_pow_ui(gmp_n, 2ul, (unsigned long)p);
	if(MODULUS_TYPE == MODULUS_TYPE_MERSENNE)
		mpz_sub_ui(gmp_n, gmp_n, 1ul);
	else
		mpz_add_ui(gmp_n, gmp_n, 1ul);
	mpz_sub_ui(gmp_a, gmp_a, (unsigned long)sub);
	if(mpz_sgn(gmp_a) < 0)
		mpz_add(gmp_a, gmp_a, gmp_n);
	jsym = mpz_jacobi(gmp_a, gmp_n);
	mpz_clear(gmp_a); mpz_clear(gmp_n);
	clock2 = getRealTime();
	if(tsec) *tsec = clock2 - clock1;
	return jsym;
#endif
}

/*********************/

/* v21: p-1 stage 1 Gerbicz check - the correction factor. See the "Gerbicz check for p-1 stage 1" comment in
ernstMain(): b == u0 * d^(2^L) * 3^C, C = sum over the blocks of the current epoch of the L-bit exponent chunk
consumed in each. Split C = H * 2^L + Lo:

  pm1_gcheck_prepare(): computes C from PM1_S1_PRODUCT and fills the private bit array so that the L verification
      squarings of d[] - which read multiply-by-base bit (iter-1) % ITERS_BETWEEN_CHECKPOINTS for iterations
      gchk_iter+1 .. gchk_iter+L - apply exactly Lo, i.e. yield d^(2^L) * 3^Lo for free. Returns H (< #blocks).
  pm1_gcheck_g3():      g3 = FFT(3^(2^L)), computed once per run (L squarings against a zeroed bit array).
  pm1_gcheck_apply():   d <- d * u0 * g3^H, with g3^H by left-to-right powering from 1 (~2 log2 H modmuls), every
      modmul against the zeroed private array. On exit d[] is pure-int.

Every one of these runs with BASE_MULTIPLIER_BITS pointed at bits[] and restores it before returning.
*/
/* y[0..ylen) = bits [bitoff, bitoff + 64*ylen) of the xlen-limb vector x[], zero-filled past its end: */
static void get_bit_window(const uint64 x[], uint32 xlen, uint64 bitoff, uint64 y[], uint32 ylen)
{
	uint32 i, w = (uint32)(bitoff >> 6), r = (uint32)(bitoff & 63);
	for(i = 0; i < ylen; i++) {
		uint64 lo = (i+w   < xlen) ? x[i+w  ] : 0ull;
		uint64 hi = (i+w+1 < xlen) ? x[i+w+1] : 0ull;
		y[i] = r ? ((lo >> r) | (hi << (64-r))) : lo;
	}
}

uint64 pm1_gcheck_prepare(uint32 gchk_iter, uint64 bits[], uint32 nbits)
{
	const uint32 L = ITERS_BETWEEN_GCHECK_UPDATES, CI = ITERS_BETWEEN_CHECKPOINTS;
	const uint32 clen = ((L + 64 + 63) >> 6) + 2;	// limbs for C: C < (#blocks) * 2^L, #blocks < 2^32
	uint64 *C, *chunk, H;
	uint32 i,k,k0,k1,plen,off;
	ASSERT(RES_SHIFT == 0ull, "pm1_gcheck_prepare(): p-1 stage 1 runs unshifted!");
	ASSERT(gchk_iter % L == 0 && PM1_GCHECK_EPOCH_START % L == 0 && gchk_iter > PM1_GCHECK_EPOCH_START, "pm1_gcheck_prepare(): check iteration and epoch start must be block-aligned!");
	ASSERT(nbits*64 >= CI + 64, "pm1_gcheck_prepare(): bit array too small!");
	C = (uint64 *)calloc(clen, sizeof(uint64));	chunk = (uint64 *)calloc(clen, sizeof(uint64));
	ASSERT(C && chunk, "pm1_gcheck_prepare(): calloc failed!");
	// C = sum of the chunks: block k consumed bits [kL, (k+1)L) of the bit-reversed product, first-consumed bit most
	// significant, so each chunk is the L-bit window read out and bit-reversed:
	plen = (PM1_S1_PROD_BITS + 63) >> 6;
	k0 = PM1_GCHECK_EPOCH_START / L;	k1 = gchk_iter / L;
	for(k = k0; k < k1; k++) {
		get_bit_window(PM1_S1_PRODUCT, plen, (uint64)k*L, chunk, clen);	// chunk = product >> kL
		if(L & 63) chunk[L>>6] &= ~(-1ull << (L & 63));	// keep the low L bits
		for(i = (L+63)>>6; i < clen; i++) chunk[i] = 0ull;
		mi64_brev(chunk, L);
		mi64_add(C, chunk, C, clen);	// cannot overflow: clen has 64+ spare bits
	}
	// Lo = C mod 2^L goes into the bit array: squaring t (1-based) reads index off + t-1 and must apply bit (L-t) of Lo,
	// i.e. index off+i gets bit L-1-i - the low L bits of C, bit-reversed, at offset off = gchk_iter % CI (nonzero only
	// for the end-of-run check at a block boundary that is not a checkpoint boundary):
	off = gchk_iter % CI;	ASSERT(off + L <= CI, "pm1_gcheck_prepare(): Lo window overruns the bit array!");
	mi64_clear(bits, nbits);
	for(i = 0; i < L; i++) {
		uint32 sb = L-1-i;
		if((C[sb>>6] >> (sb&63)) & 1ull) bits[(off+i)>>6] |= 1ull << ((off+i)&63);
	}
	// H = C >> L, as a uint64 (C < #blocks * 2^L with #blocks < 2^32):
	get_bit_window(C, clen, L, chunk, 2);	H = chunk[0];
	ASSERT(chunk[1] == 0ull, "pm1_gcheck_prepare(): C >> L does not fit in 64 bits!");
	free(C); free(chunk);
	return H;
}

/* v21: the end-of-stage-1 Jacobi check runs on its own thread while the main thread does the GCD - both are GMP
work on independent objects, and at 332M bits the check (~150 s) hides behind the GCD (~130 s) plus the ensuing
modular inverse. The verdict is joined before the GCD result is acted on: */
void *jacobi_thread_main(void *arg) {
	struct jacobi_thread_args *a = (struct jacobi_thread_args *)arg;
	a->jsym = jacobi_check(a->p, a->res, a->nlimb, 0, &a->tsec);
	return 0x0;
}

int pm1_gcheck_g3(double g3[], uint64 bits[], uint32 nbits, int n, uint32 npad, uint64 p,
	int (*func_mod_square)(double [], int [], int, int, int, uint64, uint64, int, double *, int, double *), int scrnFlag, double *tdiff)
{
	const uint32 L = ITERS_BETWEEN_GCHECK_UPDATES;
	uint64 *bmb_save = BASE_MULTIPLIER_BITS;
	int ierr;
	ASSERT(L <= (uint32)ITERS_BETWEEN_CHECKPOINTS, "pm1_gcheck_g3(): L exceeds CheckInterval!");
	memset(g3, 0, (size_t)npad*sizeof(double));	g3[0] = 3.0;	// npad, not n: the residue arrays use the padded layout
	mi64_clear(bits, nbits);	BASE_MULTIPLIER_BITS = bits;
	ierr = func_mod_square(g3, 0x0, n, 0, (int)L, 0ull, p, scrnFlag, tdiff, FALSE, 0x0);	// g3 = 3^(2^L), pure-int (iterations 1..L read zeroed bits 0..L-1)
	if(!ierr) ierr = func_mod_square(g3, 0x0, n, 0,1, 4ull, p, scrnFlag, tdiff, FALSE, 0x0);	// g3 <- FFT(g3)
	BASE_MULTIPLIER_BITS = bmb_save;
	return ierr;
}

int pm1_gcheck_apply(double d[], double c[], double g2[], double u0[], double g3[], uint64 H, uint64 bits[], uint32 nbits, int n, uint32 npad, uint64 p,
	int (*func_mod_square)(double [], int [], int, int, int, uint64, uint64, int, double *, int, double *), int scrnFlag, double *tdiff)
{
	uint64 *bmb_save = BASE_MULTIPLIER_BITS;
	const size_t nbytes_dbl = (size_t)npad*sizeof(double);	// npad, not n: the residue arrays use the padded layout
	int ierr = 0, b;
	mi64_clear(bits, nbits);	BASE_MULTIPLIER_BITS = bits;	// no multiply-by-base in any of the modmuls below
	if(H) {
		// g2 = g3^H by LR powering from 1 over all bits of H: g2 = g2^2, then g2 *= g3 where the bit is set:
		memset(g2, 0, nbytes_dbl);	g2[0] = 1.0;
		for(b = 63 - (int)leadz64(H); b >= 0 && !ierr; b--) {
			ierr = func_mod_square(g2, 0x0, n, 0,1, 0ull, p, scrnFlag, tdiff, FALSE, 0x0);
			if(!ierr && ((H >> b) & 1ull)) ierr = func_mod_square(g2, 0x0, n, 0,1, (uint64)(uintptr_t)g3, p, scrnFlag, tdiff, FALSE, 0x0);
		}
		if(ierr) goto RESTORE;
		ierr = func_mod_square(g2, 0x0, n, 0,1, 4ull, p, scrnFlag, tdiff, FALSE, 0x0);	if(ierr) goto RESTORE;	// g2 <- FFT(g2)
		memcpy(c, u0, nbytes_dbl);
		ierr = func_mod_square(c,  0x0, n, 0,1, (uint64)(uintptr_t)g2, p, scrnFlag, tdiff, FALSE, 0x0);	if(ierr) goto RESTORE;	// c = u0 * g3^H, pure-int
	} else {
		memcpy(c, u0, nbytes_dbl);	// H == 0: the correction is just u0
	}
	ierr = func_mod_square(c,  0x0, n, 0,1, 4ull, p, scrnFlag, tdiff, FALSE, 0x0);	if(ierr) goto RESTORE;	// c <- FFT(c)
	ierr = func_mod_square(d,  0x0, n, 0,1, (uint64)(uintptr_t)c, p, scrnFlag, tdiff, FALSE, 0x0);	// d = d * c, pure-int
RESTORE:
	BASE_MULTIPLIER_BITS = bmb_save;
	ASSERT(BASE_MULTIPLIER_BITS == bmb_save, "pm1_gcheck_apply(): BASE_MULTIPLIER_BITS not restored!");
	return ierr;
}

/*********************/
// Tries to read restartfile with name [fname], allegedly containing restart data for Mersenne or Fermat
// modulus with binary exponent [expo]. Returns 1 on successful read and checksum validation, 0 otherwise.
// Assumes the globals TEST_TYPE and MODULUS_TYPE have been properly set in main.
// Requires pointers arr1 (and arr2 if a PRP-test residue) to scratch arrays with sufficient allocation
// to hold the bytewise residue(s) stored in the file to be passed in.
int restart_file_valid(const char *fname, const uint64 p, uint8 *arr1, uint8 *arr2)
{
	int retval = 0;
	uint32 j;
	uint64 Res64,Res35m1,Res36m1, i1,i2,i3, itmp64;
	// v21: "rb", not "r": read_ppm1_savefiles()'s contract requires binary mode, and on Windows text mode
	// mangles \r\n pairs and treats an embedded 0x1A as EOF, both of which occur in a bytewise residue:
	FILE *fptr = mlucas_fopen(fname,"rb");
	if(fptr) {
		retval = read_ppm1_savefiles(fname, p, &j, fptr, &itmp64,
										arr1, &Res64,&Res35m1,&Res36m1,	// Primality-test residue
										arr2, &i1   ,&i2     ,&i3     );// [PRP-test] G-check residues
		fclose(fptr);
	}
	if(!retval && strstr(cbuf, "read_ppm1_savefiles"))
		mlucas_fprint(cbuf,1);
	return retval;
}

/*********************/
// Returns line number of substring find_string found in file named fname. Assumes file exists in run directory - if not, hard-ASSERT.
// Depending on whether the associated integer arg find_before_line_number = 0 or not, the mandatory p_cstr arg will contain a copy of
// either the first or last-line-before-line-number matching find_str, respectively. If no matches, 0 is returned and p_cstr = '\0'.
// To find the line number and content of the last occurrence of find_str, period, set find_before_line_number = -1:
/* Copy a JSON result line to dst (size dlen), leaving out its "timestamp" field and any trailing newline,
so two reports of the same result compare equal however far apart they were written: */
static void result_line_sans_timestamp(const char *src, char *dst, size_t dlen)
{
	const char *ts = strstr(src, "\"timestamp\":\""), *end = 0x0;
	size_t k = 0;
	if(ts) end = strchr(ts + 13, '"');	// closing quote of the timestamp value
	for( ; *src && k+1 < dlen; src++) {
		if(ts && src == ts) { src = end ? end : src + strlen(src) - 1; continue; }
		if(*src == '\n' || *src == '\r') continue;
		dst[k++] = *src;
	}
	dst[k] = '\0';
}

/* Append a JSON result line to the results file unless that file already holds the same result.
The line is appended before the assignment is removed from the worktodo file, and a Mersenne LL or PRP
test does not save its final residue, so a run killed between the two redoes its last checkpoint
interval on relaunch and reaches the identical result again. Without this check that result went into
the results file twice. Two lines count as the same result when they are equal apart from the
timestamp: same exponent, test type, residue, shift count, FFT length, error counts and assignment ID.
Returns 1 if the line was appended, 0 if it was already present or the file could not be opened or written. */
int append_result_line(const char *fname, const char *line)
{
	static char want[STR_MAX_LEN*4], have[STR_MAX_LEN*4], in[STR_MAX_LEN*4];
	char msg[STR_MAX_LEN];	// not cbuf: callers format their own message there before calling this and print it after
	FILE *fptr;
	result_line_sans_timestamp(line, want, sizeof(want));
	// A line which fills its STR_MAX_LEN buffer may have been cut short by the writer, e.g. a cofactor-PRP result with long
	// known factors, losing its trailing "aid" field: two such lines for different assignments could then compare equal.
	// Do not deduplicate those - append them as before:
	const int maybe_truncated = (strlen(line) >= STR_MAX_LEN-1);
	if(*want && !maybe_truncated && (fptr = mlucas_fopen(fname,"r")) != 0x0) {
		while(fgets(in, sizeof(in), fptr)) {
			result_line_sans_timestamp(in, have, sizeof(have));
			if(!strcmp(have, want)) {
				fclose(fptr);
				snprintf(msg,sizeof(msg), "INFO: %s already holds this result (a relaunch after the run was stopped before it could update its worktodo file) ... not adding it again.\n",fname);
				mlucas_fprint(msg,1);
				return 0;
			}
		}
		fclose(fptr);
	}
	fptr = mlucas_fopen(fname,"a");
	if(!fptr) return 0;
	int ok = (fprintf(fptr,"\n%s",line) >= 0);
	ok &= (fclose(fptr) == 0);	// A buffered write can first fail here, e.g. on a full disk
	return ok;
}

uint32 filegrep(const char *fname, const char *find_str, char *p_cstr, uint32 find_before_line_number)
{
	uint32 curr_line = 0, found_line = 0;
	ASSERT(p_cstr != 0x0, "filegrep(): p_cstr pointer argument must be non-null!");
	p_cstr[0] = '\0';
	if(strlen(find_str) == 0)	// Nothing to find
		return 0;
	FILE *fptr = mlucas_fopen(fname,"r");
	if(fptr){
		while(fgets(g_in_line, sizeof(g_in_line), fptr)) {
			++curr_line;
			if(find_before_line_number && curr_line >= find_before_line_number)
				break;
			if(strstr(g_in_line,find_str) != 0x0) {
				found_line = curr_line;
				strcpy(p_cstr,g_in_line);
				if(!find_before_line_number)	// if find_before_line_number == 0, return first occurrence:
					break;
			}
		}
		fclose(fptr);
	} else {
		snprintf(cbuf, sizeof(cbuf), "filegrep error: file %s not found.\n",fname);
		ASSERT(0, cbuf);
	}
	if(strlen(p_cstr) != 0)
		return found_line;
	else return 0;
}

/*********************/

void write_fft_debug_data(double a[], int jlo, int jhi)
{
	int j,j1;
	const char dbg_fname[] = "FFT_DEBUG.txt";
	ASSERT(dbg_file == 0x0, "dbg_file != 0x0 prior to mlucas_fopen");
	dbg_file = mlucas_fopen(dbg_fname, "a");
	ASSERT(dbg_file != 0x0, "Unable to open dbg_file!");
	fprintf(dbg_file, "RE_IM_STRIDE = %d\n", RE_IM_STRIDE);
	fprintf(dbg_file, "%s\n", cbuf);

    for(j=jlo; j < jhi; j += 2)
    {
	#ifdef USE_AVX512
		j1 = (j & mask03) + br16[j&15];
	#elif defined(USE_AVX)
		j1 = (j & mask02) + br8[j&7];
	#elif defined(USE_SSE2)
		j1 = (j & mask01) + br4[j&3];
	#else
		j1 = j;
	#endif
		j1 = j1 + ( (j1>> DAT_BITS) << PAD_BITS );	/* padded-array fetch index is here */

		fprintf(dbg_file, "j = %8u : %20.5f  %20.5f\n", j, a[j1], a[j1+RE_IM_STRIDE]);
	}

	fclose(dbg_file);	dbg_file = 0x0;
}

/*********************/

/*********************/
