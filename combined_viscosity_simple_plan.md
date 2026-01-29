# Plan: Combined Harmonic + Biharmonic Viscosity for FESOM2

## Problem

Pure biharmonic viscosity can cause spurious oscillations near sharp gradients.  
Pure harmonic viscosity kills variability (too diffusive at all scales).  
**Proposed Solution:** Combine both — harmonic controls large-scale noise, biharmonic provides scale-selective small-scale damping.

---

## Literature Cross-Check

| Model | Implementation | Reference |
|-------|---------------|-----------|
| **ROMS** | `UV_VIS_C2S4` option calls both `uv3dmix2` (harmonic) AND `uv3dmix4` (biharmonic) sequentially | Chassignet & Garraffo (2001) |
| **NEMO** | Separate switches `ln_dynldf_lap` + `ln_dynldf_bilap` with coefficients `rn_ahm_0_lap` [m²/s] and `rn_ahm_0_blp` [m^4/s] | NEMO v4 documentation |
| **MOM6** | Combined Laplacian + biharmonic with Smagorinsky/Leith scaling; biharmonic computed by applying Laplacian twice | Griffies & Hallberg (2000) |

**Confirmed:** Sequential application of harmonic then biharmonic is the standard approach.

---


## Implementation Steps

### Step 1: Add Harmonic Viscosity Subroutine

**File:** `src/oce_dyn.F90`

Add interface module `visc_filt_harmonic_interface` and subroutine `visc_filt_harmonic()` — single-pass Laplacian operator (simpler than biharmonic which applies twice):

```fortran
SUBROUTINE visc_filt_harmonic(dynamics, partit, mesh)
    ! Harmonic viscosity: single-pass Laplacian operator
    ! Apply: du/dt = nu * nabla^2(u)
    
    ! 1. Loop over edges
    ! 2. Compute velocity difference across edge
    ! 3. Multiply by viscosity coefficient and dt
    ! 4. Accumulate to UV_rhs
    
    DO ed=1, myDim_edge2D
        if(myList_edge2D(ed)>edge2D_in) cycle
        el = edge_tri(:,ed)
        len = sqrt(sum(elem_area(el)))
        
        DO nz=nzmin, nzmax-1
            u1 = UV(1,nz,el(1)) - UV(1,nz,el(2))
            v1 = UV(2,nz,el(1)) - UV(2,nz,el(2))
            
            ! Harmonic viscosity coefficient (flow-aware)
            vi = u1*u1 + v1*v1
            nu = max(visc_gamma0_h, visc_gamma1_h*sqrt(vi)) * len * dt
            
            update_u(nz) = -u1 * nu
            update_v(nz) = -v1 * nu
        END DO
        
        ! Accumulate to UV_rhs (with proper locking)
        UV_rhs(:,nzmin:nzmax-1,el(1)) = UV_rhs(:,...) - update/elem_area(el(1))
        UV_rhs(:,nzmin:nzmax-1,el(2)) = UV_rhs(:,...) + update/elem_area(el(2))
    END DO
END SUBROUTINE
```

### Step 2: Add New Viscosity Options

**File:** `src/oce_dyn.F90`

Modify `viscosity_filter()` to add options 9 and 10:

```fortran
subroutine viscosity_filter(option, dynamics, partit, mesh)
    SELECT CASE (option)
        ! ... existing cases 5, 6, 7, 8 ...
        
        CASE (9)   ! Harmonic only
            call visc_filt_harmonic(dynamics, partit, mesh)
            
        CASE (10)  ! Combined: harmonic + biharmonic
            call visc_filt_harmonic(dynamics, partit, mesh)
            call visc_filt_bidiff(dynamics, partit, mesh)
            
        CASE DEFAULT
            ! error handling
    END SELECT
end subroutine
```

### Step 3: Add Namelist Parameters

**File:** `src/MOD_DYN.F90`

Add to `t_dyn` type definition:

```fortran
! harmonic viscosity coefficients for opt_visc=9 (harmonic only) and
! opt_visc=10 (combined harmonic + biharmonic)
real(kind=WP) :: visc_gamma0_h = 0.005   ! background [m/s]
real(kind=WP) :: visc_gamma1_h = 0.05    ! flow-aware [dimensionless]
```

**File:** `src/oce_setup_step.F90`

Add to `dynamics_visc` namelist and assignment to dynamics type.

**File:** `config/namelist.dyn`

```fortran
&dynamics_visc
opt_visc = 10         ! 10 = combined harmonic + biharmonic

! Biharmonic coefficients (existing)
visc_gamma0      = 0.003      ! [m/s]
visc_gamma1      = 0.1        ! [dimensionless]
visc_gamma2      = 0.285      ! [s/m]

! Harmonic coefficients (NEW)
visc_gamma0_h    = 0.005      ! [m/s] - background harmonic viscosity
visc_gamma1_h    = 0.05       ! [dimensionless] - flow-aware scaling
/
```

---

## Summary of Changes

| File | Change | Lines |
|------|--------|-------|
| `src/oce_dyn.F90` | Add `visc_filt_harmonic_interface` module | ~15 |
| `src/oce_dyn.F90` | Add `visc_filt_harmonic()` subroutine | ~85 |
| `src/oce_dyn.F90` | Add cases 9, 10 to `viscosity_filter()` | ~10 |
| `src/MOD_DYN.F90` | Add `visc_gamma0_h`, `visc_gamma1_h` to type | ~6 |
| `src/oce_setup_step.F90` | Add namelist reading and assignment | ~6 |
| `config/namelist.dyn` | Add new parameters with documentation | ~10 |

**Total: ~130 lines of code**

---

## Usage

```fortran
! In namelist.dyn:

! Option 9: Harmonic viscosity only (less diffusive than old implementations)
opt_visc = 9
visc_gamma0_h = 0.005
visc_gamma1_h = 0.05

! Option 10: Combined (recommended for eddy-resolving)
opt_visc = 10
visc_gamma0   = 0.003   ! biharmonic background
visc_gamma1   = 0.1     ! biharmonic flow-aware
visc_gamma0_h = 0.005   ! harmonic background  
visc_gamma1_h = 0.05    ! harmonic flow-aware
```

---

## Tuning Guidelines

| Resolution | visc_gamma0_h | visc_gamma1_h | visc_gamma0 | visc_gamma1 |
|------------|---------------|---------------|-------------|-------------|
| 1/4° | 0.01 | 0.1 | 0.005 | 0.05 |
| 1/10° | 0.005 | 0.05 | 0.01 | 0.1 |
| 1/20° | 0.002 | 0.02 | 0.01 | 0.1 |

**Rule of thumb:** Harmonic coefficients ~50% of biharmonic to suppress oscillations without over-damping.

---

## Testing

1. Run existing test case with `opt_visc = 7` (current biharmonic)
2. Run same case with `opt_visc = 10` (combined)
3. Compare:
   - Eddy kinetic energy (should be preserved)
   - Velocity spectra (small scales damped, large scales preserved)
   - Check for spurious oscillations near fronts
