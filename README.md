# Aero MATLAB Tools – Rocket Project

MATLAB scripts for aerodynamic, thermal and structural sizing of a high-power rocket nose cone with a blunt aerospike.

## Layout

```
src/
  drag/        viscous (skin-friction) drag over a flight
  cfd/         CFD mesh sizing, choosing Mach points to simulate, CFD post-processing
  thermal/     aerodynamic heating of the spike and nose-cone tip (ANSYS heat-flux tables)
  structures/  spike anchor sizing, bearing margin of safety, nose-cone weight
data/examples/ example OpenRocket exports and CFD results the scripts read
results/       outputs written by the scripts (not committed)
```

## Scripts

| Script | What it does | Input (data/examples) |
|---|---|---|
| `drag/viscous_drag_calcs.m` | Skin-friction drag, drag impulse and energy loss vs. Mach range | `ork_time_temp_rho_mach_re.csv` |
| `drag/viscous_drag_calcs_minimal.m` | Shorter version of the above | `ork_time_temp_rho_mach.csv` |
| `cfd/boundarylayer.m` | First-cell height and inflation layers for a target y+ | inputs in script |
| `cfd/fixed_height_bl_calcs.m` | Boundary-layer mesh numbers for a fixed first-cell height | inputs in script |
| `cfd/mahc_sims_selection.m` | Picks which Mach numbers to run in CFD (drag/time weighted) | `ork_time_vel_rho_mach_10ms.csv` |
| `cfd/cfd_spikenc_postprocessing.m` | Fits CFD Cd(Mach) and integrates drag over a flight | `cfd_results_9.csv`, `ork_time_vel_rho_mach.csv` |
| `cfd/cfd_spikenc_postprocessing_transonic_interp.m` | Same, with transonic interpolation | `cfd_results_0.csv`, `ork_time_vel_rho_mach.csv` |
| `thermal/spike_thermo.m` | Aerodynamic heating of the blunt spike → ANSYS convection tables | `ork_time_temp_rho_mach.csv` |
| `thermal/tip_thermo.m` | Stagnation-point heating of the nose-cone tip → ANSYS heat flux | `ork_full_export.csv` |
| `structures/anchor_sizing.m` | Sizes the spike anchor (bending, shear, bearing) | inputs in script |
| `structures/bearing_mos.m` | Function: bearing MOS used by `anchor_sizing.m` | — |
| `structures/nc_weight_calcs.m` | Nose-cone mass estimate | inputs in script |

## Usage

Open a script and press **Run**. Paths are resolved from the repo root, so it works from any folder.
Edit the `USER INPUT` section at the top to change geometry or point to your own OpenRocket export.
Outputs go to `results/`.

### OpenRocket exports

Export flight data as CSV (imperial defaults). Column order for each example file:

- `ork_time_vel_rho_mach*.csv`: time [s], total velocity [ft/s], air density [oz/in³], Mach
- `ork_time_temp_rho_mach.csv`: time, air temperature [°F], air density, Mach
- `ork_time_temp_rho_mach_re.csv`: same plus Reynolds number
- `ork_full_export.csv`: time, altitude, velocity, temperature, pressure, density, speed of sound, Mach
- `cfd_results_*.csv`: Mach, Cd (no header)
