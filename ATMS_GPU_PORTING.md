# ATMS GPU porting notes for CRTMv3

This note summarizes where ATMS-related processing lives in the current code base, what is actually expensive, and the most practical path to NVIDIA GPU acceleration.

## What I found in the source

### 1. ATMS-specific logic is only a small part of the forward path

ATMS-specific branches appear primarily in the microwave surface emissivity wrappers:

- `src/SfcOptics/CRTM_MW_Snow_SfcOptics.f90`
  - `CASE( WMO_ATMS )` calls `NESDIS_ATMS_SNOWEM`
- `src/SfcOptics/CRTM_MW_Ice_SfcOptics.f90`
  - `CASE( WMO_ATMS )` calls `NESDIS_ATMS_SeaICE`
- `src/SfcOptics/NESDIS_Emissivity/NESDIS_ATMS_SnowEM_Module.f90`
- `src/SfcOptics/NESDIS_Emissivity/NESDIS_ATMS_SeaICE_Module.f90`

These routines are important for ATMS snow/sea-ice emissivity, but they are scalar-style helper routines with relatively small loops over a handful of channels/angles.

### 2. The major compute cost is in the common CRTM forward loop

The dominant work for ATMS forward calculations is in `src/CRTM_Forward_Module.f90`, not the ATMS emissivity wrappers themselves.

The key structure is:

1. loop over profiles
2. loop over sensors
3. loop over channels
4. for each channel, compute
   - predictors
   - atmospheric absorption
   - scattering / transmittance
   - surface optics
   - radiative transfer solution

Important call sites inside the per-channel work are:

- `CRTM_Compute_Predictors`
- `CRTM_Compute_AtmAbsorption`
- `CRTM_Compute_CloudScatter`
- `CRTM_Compute_AerosolScatter`
- `CRTM_Compute_Transmittance`
- `CRTM_Compute_RTSolution`

### 3. The likely GPU hotspots are atmospheric absorption and RT solution

From the code structure, the most GPU-relevant kernels are:

- `src/AtmAbsorption/ODPS/ODPS_AtmAbsorption.f90`
- `src/AtmAbsorption/ODAS/ODAS_AtmAbsorption.f90`
- `src/RTSolution/CRTM_RTSolution.f90`

Examples:

- `ODPS_Compute_AtmAbsorption` repeatedly accumulates optical depth over
  - components
  - predictors
  - layers
- `ODAS_Compute_AtmAbsorption` repeatedly accumulates polynomial/regression terms over
  - absorbers
  - predictors
  - polynomial order
  - layers
- `CRTM_Compute_RTSolution` dispatches the radiative transfer solve and is called once per processed channel per profile

For ATMS workloads, accelerating only `NESDIS_ATMS_SNOWEM` or `NESDIS_ATMS_SeaICE` will help less than accelerating the common channel/profile kernels.

## Why a direct CUDA port is not trivial

Several aspects of the current implementation are not GPU-friendly yet:

1. **The main work is buried inside a contained procedure**
   - `profile_solution()` is a contained function inside `CRTM_Forward`.
   - This makes device annotation and separate compilation harder.

2. **Heavy use of derived types with dynamic allocation**
   - `CRTM_Atmosphere_type`
   - `CRTM_AtmOptics_type`
   - `CRTM_SfcOptics_type`
   - `RTV_type`
   - various internal `iVar` types
   
   These are convenient on CPU, but awkward for a first CUDA port.

3. **Frequent small allocations and per-profile setup**
   - local `Create` / `Destroy` style object setup happens inside the execution path.
   - GPUs favor batched, preallocated data structures.

4. **Current parallelism is CPU OpenMP, not device offload**
   - `src/CRTM_Forward_Module.f90` uses nested OpenMP parallel loops.
   - There is no existing CUDA, OpenACC, or OpenMP target offload code in the tree.

## Recommended NVIDIA GPU strategy

For this code base, the lowest-risk path is:

### Phase 0: enable NVHPC builds

This repository now includes:

- `cmake/compiler_flags_NVHPC_Fortran.cmake`
- `CRTM_ENABLE_NVIDIA_GPU` CMake option

These changes do **not** make the model GPU-fast by themselves. They only establish a clean NVIDIA compiler/toolchain path for experimentation.

### Phase 1: refactor the forward model into batched kernels

Before writing CUDA kernels, refactor the per-channel work in `CRTM_Forward_Module.f90` into an external subroutine with a batched interface, for example conceptually:

- batch over `profile`
- batch over `channel`
- flatten frequently used inputs into contiguous arrays

A good first extraction target is the inner channel body that currently performs:

- `CRTM_Compute_AtmAbsorption`
- `CRTM_Compute_Transmittance`
- `CRTM_Compute_SfcOptics`
- `CRTM_Compute_RTSolution`

### Phase 2: port the absorption kernels first

Start with:

- `ODPS_Compute_AtmAbsorption`
- `ODAS_Compute_AtmAbsorption`

Why first:

- mostly dense arithmetic loops
- relatively little branching compared with cloud/aerosol scattering
- easier to validate numerically against CPU

Implementation options:

1. **OpenACC with NVHPC**
   - best first step for this Fortran code base
   - can target NVIDIA GPUs without rewriting everything in CUDA C++

2. **OpenMP target offload**
   - possible longer-term if compiler support is good enough
   - likely more invasive for this project today

3. **CUDA Fortran / CUDA C bindings**
   - highest control
   - also highest porting cost
   - probably worth it only after the data layout has been flattened

### Phase 3: batch the ATMS emissivity helpers

After the common kernels are accelerated, consider adding batched versions of:

- `NESDIS_ATMS_SNOWEM`
- `NESDIS_ATMS_SeaICE`

These should not be the first GPU target unless profiling proves otherwise.

## Practical first experiment

A realistic first GPU experiment is:

1. Build with `nvfortran`
2. Keep the public CRTM API unchanged
3. Extract a batched absorption driver for ATMS channels
4. Add OpenACC directives to the extracted absorption loop nest
5. Compare GPU and CPU optical depth profiles channel-by-channel

## Suggested configure command

If NVHPC is installed, a starting configuration looks like:

```bash
cmake -S /path/to/CRTMv3 -B /path/to/CRTMv3/build-nvhpc \
  -DCMAKE_Fortran_COMPILER=nvfortran \
  -DCRTM_ENABLE_NVIDIA_GPU=ON \
  -DCRTM_NVIDIA_GPU_ARCH=ccall
```

Replace `ccall` with a specific target such as `cc80` or `cc90` if you want architecture-specific code generation.

## Bottom line

If the goal is to accelerate **ATMS forward processing**, the best GPU target is **not** just the ATMS snow/ice emissivity modules.

The highest-value path is to:

1. keep the current ATMS-specific surface models intact,
2. refactor the common profile/channel execution path,
3. port `ODPS` / `ODAS` absorption and then RT solution kernels to NVIDIA GPU execution.

That will benefit ATMS and other CRTM microwave sensors at the same time.

