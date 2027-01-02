[![Actions Status](https://github.com/primesearch/Mlucas/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/primesearch/Mlucas/actions/workflows/ci.yml)

# Mlucas
Ernst Mayer's Mlucas and Mfactor programs for GIMPS

[Ernst Mayer passed away unexpectedly](https://www.mersenneforum.org/showthread.php?t=28890) on September 10, 2023. This repository contains his posthumously released Mlucas v21 code, which is now maintained by the Great Internet Mersenne Prime Search (GIMPS) community. AutoPrimeNet (the Python PrimeNet program) previously bundled with Mlucas is now maintained in a [separate repository](https://github.com/tdulcet/AutoPrimeNet).

Mlucas and Mfactor are 100% open source programs. Mlucas is for [primality](https://en.wikipedia.org/wiki/Primality_test) and [P-1](https://en.wikipedia.org/wiki/Pollard%27s_p_%E2%88%92_1_algorithm) testing of [Mersenne](https://en.wikipedia.org/wiki/Mersenne_prime) and [Fermat](https://en.wikipedia.org/wiki/Fermat_number) numbers, including support for the [Lucas-Lehmer](https://en.wikipedia.org/wiki/Lucas%E2%80%93Lehmer_primality_test), [Probable prime](https://en.wikipedia.org/wiki/Probable_prime) (PRP) and [Pépin](https://en.wikipedia.org/wiki/P%C3%A9pin%27s_test) tests. Mfactor is for trial factoring. They support x86 Intel and AMD, ARM and other CPUs.

Feature | | Mlucas | Prime95/MPrime
--- | --- | ---: | ---:
**Architectures** | x86 - SSE2 | ✔️ | ✔️
\- | x86 - AVX | ✔️ | ✔️
\- | x86 - AVX2 | ✔️ | ✔️
\- | x86 - FMA3 | ✔️ | ✔️
\- | x86 - IMCI512 | ✔️ | 
\- | x86 - AVX512 | ✔️ (F, CD<br>KNL: F, CD, ER) | ✔️ (F, optional DQ)
\- | ARM - ASIMD | ✔️ | 
\- | Other | ✔️ | 
**Worktypes** | LL | ✔️ | ✔️
\- | PRP | ✔️ | ✔️
\- | TF | Mfactor | ✔️
\- | P-1 | ✔️ | ✔️
\- | P+1 | | ✔️
\- | ECM | | ✔️
\- | Pépin | ✔️ | PRP
\- | Suyama | ✔️ | 
**PRP** | Proof generation | | ✔️
\- | Proof certification | | ✔️
**Error Checking** | Jacobi (LL/P-1) | | LL only
\- | Gerbicz (PRP/Pépin) | ✔️ | ✔️
**Random Shifts** | | ✔️ | ✔️
**Interface** | CLI | ✔️ | MPrime only
\- | GUI | | Prime95 only
**Multithreaded** | | ✔️ | ✔️
**Multiple Workers** | | Separate runs/processes | ✔️
**PrimeNet Support** | | AutoPrimeNet | ✔️
**Max FFT Length** | | **512M** | 32M (AVX)<br>50M (FMA3)<br>64M (AVX512)
**Largest Exponent** | | **8,937,021,911** | 595,700,000 (AVX)<br>922,668,300 (FMA3)<br>1,169,000,000 (AVX512)
**Relative Performance** | | ~50-90% | **100%**
**Free** 🆓 | | **Yes**, GPLv2 | No, EULA
**100% Open Source** | | ✔️ | Mostly
**Claim Full EFF Awards** | | ✔️ | 

The original [Mlucas README](https://mersenneforum.org/mayer/README.html) is available for posterity and contains a lot of information, but note that it is no longer up to date. For more information about Mlucas, please see the [Mlucas subforum](https://www.mersenneforum.org/node/91) on the Mersenne Forum. The source code for and information about historical versions of Mlucas can be found on:

* [mersenneforum.org](https://mersenneforum.org/mayer/README.html)
* [hogranch.com](https://web.archive.org/web/20170606082351/http://hogranch.com/mayer/README.html)
* [mersenne.org](https://web.archive.org/web/20100612202354/http://mersenne.org:80/freesoft/mlucas.html)
* [SourceForge](https://sourceforge.net/p/mlucas/code/)

## Usage

### Automatic method

Linux users can use the [Mlucas install script](https://github.com/tdulcet/Distributed-Computing-Scripts#mlucas) to automatically download, build, setup and run Mlucas, including downloading, setting up and running the [AutoPrimeNet](https://github.com/tdulcet/AutoPrimeNet) for automated PrimeNet assignments.

### Manual method

Dependencies:
* Make
* GNU C or Clang compiler
* \*GNU Multiple Precision (GMP) library
* \*Portable Hardware Locality (hwloc) library
* \*Python 3

\* Optional

#### Download

##### Linux

1. Verify that the dependencies above are installed. On Debian and Ubuntu, run: `sudo apt update` and `sudo apt install build-essential libgmp-dev libhwloc-dev`.
2. If one has git installed, just run: `git clone https://github.com/primesearch/Mlucas.git`. Otherwise, download the latest archive: `wget https://github.com/primesearch/Mlucas/archive/main.tar.gz` and then decompress the files: `tar -xzvf main.tar.gz`.
3. To download AutoPrimeNet, run: `wget -nv https://raw.github.com/tdulcet/AutoPrimeNet/main/autoprimenet.py`.

##### macOS

1. Verify that the dependencies above are installed. Run: `brew install gmp hwloc`.
2. If one has git installed, just run: `git clone https://github.com/primesearch/Mlucas.git`. Otherwise, download the latest archive: `curl -fLO https://github.com/primesearch/Mlucas/archive/main.tar.gz` and then decompress the files: `tar -xzvf main.tar.gz`.
3. To download AutoPrimeNet, run: `curl -sSfLO https://raw.github.com/tdulcet/AutoPrimeNet/main/autoprimenet.py`.

##### Windows

Native Windows builds are experimental. For now, Windows users should use the [Windows Subsystem for Linux](https://en.wikipedia.org/wiki/Windows_Subsystem_for_Linux) (WSL) and follow the [Linux](#linux) instructions above instead.

1. Download and install [MSYS2](https://www.msys2.org/).
2. Verify that the dependencies above are installed. With the MINGW64 environment, run: `pacman -S mingw-w64-x86_64-gmp mingw-w64-x86_64-hwloc`.
3. If one has git installed, just run: `git clone https://github.com/primesearch/Mlucas.git`. Otherwise, download the latest archive: `wget https://github.com/primesearch/Mlucas/archive/main.tar.gz` and then decompress the files: `tar -xzvf main.tar.gz`.
4. To download AutoPrimeNet, run: `wget -nv https://raw.github.com/tdulcet/AutoPrimeNet/main/autoprimenet.py`.

#### Build

1. Change into the `Mlucas` directory. Run: `cd Mlucas` or `cd Mlucas-main` depending on which method one used to download it.
2. Run:
	* To build Mlucas: `bash makemake.sh [use_hwloc]`.
	* To build Mfactor: `bash makemake.sh mfac [word]`, where  `word` is optionally one of `1word`, `2word`, `3word`, `4word` or `nword`.

To build with Clang or another compiler instead of GCC, run: `export CC=<compiler>`, for example: `export CC=clang`.

To build for Knights Landing or Knights Mill (Xeon Phi x200 and 72x5 series) on a different computer, add `avx512_knl`, for example: `bash makemake.sh avx512_knl` or `bash makemake.sh mfac avx512_knl`. On those CPUs themselves, the script selects this mode automatically. It needs Clang, or one of these GCC versions: 13 or earlier, 14.5 or later 14.x, 15.4 or later 15.x, or 16.3 or later. The GCC 14, 15 and 16 releases before those generate instructions that these CPUs do not have ([GCC bug 127459](https://gcc.gnu.org/bugzilla/show_bug.cgi?id=127459)), so the script checks for this and stops with an error.

To build with your own compiler flags instead of the default ones (`-Wall -Wextra -g -O3`, plus link-time optimization where it works), set `CFLAGS`, for example: `CFLAGS='-g -Og -fsanitize=address,undefined' bash makemake.sh`. The flags for the SIMD build mode are still added, so you only need to give the optimization and debug flags. `CPPFLAGS` and `LDFLAGS` are added to the defaults rather than replacing them.

#### Setup and Run

1. Change into the `obj` directory. Run: `cd obj` or `cd obj_mfac` depending on if one built Mlucas or Mfactor respectively.

This README is still in progress. For now, see the original [Mlucas README](https://mersenneforum.org/mayer/README.html), which has more information about how to setup and run Mlucas. Also see [Help](#help) below. Note that with Mlucas v21, if built with the hwloc library, one would want to use the new `-core` option instead of `-cpu`.

## Help

The [help.txt](help.txt) file includes a variety of usage information not covered in the original [README](https://mersenneforum.org/mayer/README.html), concentrating largely on the Mlucas command line options. A separate documentation page covers [Fermat numbers](docs/Fermat-testing.md).

## Contributing

Pull requests welcome!
