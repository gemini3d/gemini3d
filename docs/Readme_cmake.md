# CMake options

CMake 3.26 or newer is required. For Ninja builds, use CMake 3.28 or newer
to avoid known Fortran module dependency bugs; use Unix Makefiles with older
supported CMake versions.

Note: a common convention is to compile (build) project in the "build/" directory.
That is, the Gemini.bin executable and other libraries and test executables will be created under gemini3d/build.
Feel free to use any directory name you like.

---

When using a meta-build system like CMake, building a program takes two steps.

1. configure: "cmake -B build": user specifies options (if any) and CMake determines what compiler options and finds libraries.
2. build: "cmake --build build": CMake uses a low-level build system, typically Ninja or Make, to orchestrate the C, C++, and Fortran compiler commands in parallel.

If a user makes changes to source code, they need only rerun the `cmake --build build` command.
If a user wishes to change a CMake option, run both commands again.

## Gemini3D build

Many Gemini3D users don't need any custom options to get started.
In that case, build Gemini3D from the gemini3d/ directory by:

```sh
cmake -B build

cmake --build build
```

## CMake configure

CMake build-time options in general are enabled or disabled at *configure time* like

```sh
cmake -B build -Doption=true

cmake -B build -Doption=false
```

If you've already built Gemini but wish to change a CMake configuration option, you can reconfigure as above, then rebuild:

```sh
cmake --build build
```

Those adding or modifying Gemini3D code itself may be interested in
[Debug builds](./Readme_debug.md).

### macOS

macOS can use the default AppleClang compilers with Gfortran.
The GCC / Gfortran compilers are available from Homebrew, Macports, etc.

```sh
# install GCC, G++, GFortran
brew install gcc
```

Get Homebrew GCC version by symbolic links under

```sh
ls $(brew --prefix gcc)/bin

gfortran --version
```

When specifying GCC, macOS itself provides a `gcc` symbolic link to Clang, which is surprising at first.
To specify GNU GCC, set environment variables adjusted for the current version of GCC on your Mac:

```sh
export FC=gfortran-15 CC=gcc-15 CXX=g++-15
```

### GLOW

NCAR GLOW is optional.
Auroral emissions use GLOW.

GEMINI selects GLOW `KCHEM=4`, which calculates electron density below
200 km while calculating the ion and excited-species chemistry. Lower
`KCHEM` modes impose different supplied-species assumptions, so changing
the mode is a physical-model change rather than a performance-only option.

When GLOW runs, nonzero electron-transport status, nonfinite energy
imbalance, or an absolute energy imbalance above 0.2 is reported on standard
error with the time and location. The imbalance is `(energy out - energy
in) / energy in`; 0.2 is a warning threshold, not a scientific acceptance
criterion. A warning is emitted for each affected column and GLOW call.
Warnings do not change the computed outputs or stop a simulation.

Disable GLOW by:

```sh
cmake -B build -Dgemini3d_glow=off
```

### MSIS 2.x

The neutral atmosphere model MSISE00 is used by default.
To use the newer MSIS 2.x, the simulation config.nml must specify the following to actually use MSIS 2.x:

```ini
&neutral_BG
msis_version = 21  ! MSIS version multiplied by 10 e.g. 21 is MSIS 2.1
/
```

Omitting this namelist variable or specifying `msis_version=0` uses MSISE00.
When MSIS 2.1 is selected, GEMINI uses its native nitric-oxide density
output; MSIS 2.0 and MSISE00 retain the existing empirical NO calculation.

### HWM14

Gemini3D may use the HWM14 horizontal wind model by:

```sh
cmake -B build -Dgemini3d_hwm14=on
```
