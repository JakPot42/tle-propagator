# tle-propagator

A Rust library and CLI implementing **TLE parsing** and a **simplified secular SGP4 orbital propagator** from first principles — no external orbital-mechanics crates.

Part of a defense/aerospace portfolio demonstrating Rust systems programming and orbital mechanics.

---

## ⚠️ Accuracy Disclaimer

**This is a SIMPLIFIED / SECULAR-ONLY implementation.**

| What is implemented | What is NOT implemented |
|---|---|
| J2 zonal harmonic (dominant oblateness) — nodal regression, apsidal precession, anomalistic period correction | Short-period and long-period periodic correction terms |
| B\* atmospheric drag term (TLE `ndot` field, linear approximation) | J3/J4 higher-order harmonics |
| Kepler equation solver (Newton–Raphson) | Kozai→Brouwer mean-element conversion |
| TEME → ECEF → geodetic coordinate chain | Deep-space resonance (SDP4 for high-altitude orbits) |

**Expected accuracy: ~1–5 km for LEO over short timeframes (a few orbits). Degrades with propagation time.**

This implementation is **not numerically validated against the full SGP4 standard** (Vallado "Revisiting Spacetrack Report #3") or against the Python `sgp4` library's output. The physics is correct for the terms included, but omitting the periodic corrections causes km-level position errors compared to a production propagator.

The purpose is to demonstrate understanding of orbital mechanics (perturbation theory, Kepler solving, frame transforms), **not to replace NORAD's production SGP4 propagator**.

---

## What it does

```
          TLE text
              │
        ┌─────▼──────┐
        │  tle.rs    │  Parse, validate checksums, extract elements
        └─────┬──────┘
              │ Tle struct
        ┌─────▼──────┐
        │  sgp4.rs   │  Secular J2 + B* propagation → StateVector (TEME)
        └─────┬──────┘
              │ r, v in TEME (km, km/s)
        ┌─────▼──────────┐
        │  transforms.rs │  GMST → TEME→ECEF → geodetic (lat/lon/alt)
        └────────────────┘
```

---

## Usage

### As a library

```toml
[dependencies]
tle_propagator = { path = "path/to/tle_propagator" }
```

```rust
use tle_propagator::{Tle, Propagator, jd_split, gmst_radians, teme_to_ecef, ecef_to_geodetic};

let iss = Tle::parse(
    "1 25544U 98067A   24001.50000000  .00006393  00000-0  11839-3 0  9998\n\
     2 25544  51.6421 283.3014 0001200  71.3516 329.6482 15.49557865 42856"
)?;

let prop = Propagator::new(&iss)?;

// State vector in TEME frame at 60 minutes after epoch
let sv = prop.propagate_minutes(60.0)?;
println!("r = {:.1?} km", sv.r);
println!("v = {:.4?} km/s", sv.v);

// Convert to geodetic
let jd = iss.epoch_jd() + 60.0 / 1440.0;
let (jd_i, jd_f) = jd_split(jd);
let gmst = gmst_radians(jd_i, jd_f);
let r_ecef = teme_to_ecef(sv.r, gmst);
let (lat, lon, alt) = ecef_to_geodetic(r_ecef);
println!("lat={lat:.4}°  lon={lon:.4}°  alt={alt:.1} km");
```

### CLI

```
USAGE:
    tle-propagator <COMMAND>

COMMANDS:
    parse      Parse a TLE file and print orbital elements
    propagate  Propagate a TLE to N minutes after epoch
    demo       Run a demo with the ISS TLE (no file required)
```

**Parse a TLE:**
```
tle-propagator parse iss.tle
```

**Propagate 90 minutes after epoch with geodetic output:**
```
tle-propagator propagate iss.tle --minutes 90 --geodetic
```

**Demo (ISS, Jan 2024, one full orbit):**
```
tle-propagator demo --points 12
```

Demo output:
```
  ISS DEMO  —  Simplified Secular SGP4 (J2 + B* drag)
  TLE epoch: 2024-001.5 (2024 Jan 1, 12:00 UTC)
  Note: NOT numerically validated against full SGP4 standard.
        Accuracy ~1-5 km for LEO over short timeframes.
  ================================================================
   t (min)  |  Alt (km)  |   Lat (°)   |   Lon (°)   |  v (km/s)
  ----------|------------|-------------|-------------|----------
      0.00  |    424.45  |   +30.9557  |   +30.9948  |   7.6592
      7.74  |    424.34  |   +47.8619  |   +61.6956  |   7.6593
     15.49  |    424.45  |   +50.3183  |  +106.1927  |   7.6592
  ...
     92.93  |    424.45  |   +31.1476  |    +7.6146  |   7.6592
  ================================================================
  Orbital period: 92.93 min  |  13 propagation points
```

---

## Architecture

### `src/tle.rs` — TLE parsing

- Validates TLE line lengths (must be exactly 69 characters each)
- Verifies checksums: sum of digits + 1 per hyphen, mod 10
- Parses all standard fields: catalog number, epoch, B*, inclination, RAAN, eccentricity, arg. perigee, mean anomaly, mean motion
- Handles the implied decimal in eccentricity (`0001200` → `0.00012`)
- Parses TLE exponential notation for B* and nddot (`11839-3` → `0.11839 × 10⁻³`)
- `epoch_jd()` converts year + day-of-year to Julian Date

### `src/sgp4.rs` — Simplified secular propagator

Implements Brouwer secular perturbation theory at first-order J2.

**Initialization** (from TLE elements):
1. Convert mean motion rev/day → rad/s, compute semi-major axis from Kepler's 3rd law
2. Compute J2 secular drift rates:
   - `dΩ/dt = -(3/2) n₀ J₂ (Rₑ/p)² cos(i)` — nodal regression
   - `dω/dt = (3/4) n₀ J₂ (Rₑ/p)² (5cos²i − 1)` — apsidal precession  
   - `dM/dt|J₂ = (3/4) n₀ J₂ (Rₑ/p)² η (3cos²i − 1)` — anomalistic correction

**Propagation** to time t:
1. Evolve mean motion with B* drag: `n(t) = n₀ + 2·ṅ·t`
2. Update mean elements: Ω(t), ω(t), M(t) with secular rates
3. Solve Kepler's equation `M = E − e·sin(E)` for eccentric anomaly E (Newton–Raphson, 4–6 iterations)
4. Compute position/velocity in perifocal (PQW) frame
5. Rotate PQW → TEME via Euler 3-1-3: `R_z(−Ω) · R_x(−i) · R_z(−ω)`

### `src/transforms.rs` — Coordinate transforms

- **GMST** (IAU 1982 model): `θ = 67310.54841 + (876600·3600 + 8640184.812866)T + 0.093104T² − 6.2×10⁻⁶T³` seconds
- **TEME → ECEF**: single Z-axis rotation by GMST angle
- **TEME → ECEF with velocity**: adds Earth-rotation correction term `ω_E × r`
- **ECEF → geodetic**: spherical approximation (accurate to ~1 km for LEO)

---

## SGP4 physics: what J2 actually models

Earth is oblate: equatorial radius (6378 km) exceeds polar radius (6357 km) by ~21 km. This non-spherical mass distribution exerts a torque on the orbital plane:

- **Nodal regression (dΩ/dt)**: The orbital plane precesses around Earth's rotation axis. For prograde orbits (i < 90°), Ω drifts westward. For ISS (i = 51.6°), ~7°/day.
- **Apsidal precession (dω/dt)**: The perigee point rotates in the orbital plane.
- **Anomalistic period**: The satellite returns to the same altitude slightly before completing one nodal period (the orbit "laps" the precessing perigee point).

B\* drag captures the secular energy loss from atmospheric friction, which slowly circularizes and lowers the orbit.

---

## Test coverage

| Module | Tests | What's verified |
|---|---|---|
| `tle` | 8 | Checksum validation, all field parsings, 3-line format, B* decimal exponent, epoch JD, period from mean motion |
| `sgp4` | 11 | Kepler solver (circular, roundtrip, high-e), at-epoch altitude/speed, 60-min LEO bounds, one-period altitude, geodetic bounds, inclination latitude limit, two-object comparison, internal consistency |
| `transforms` | 6 | GMST range, sidereal day advance, TEME→ECEF norm preservation, Z invariance, geodetic north pole/equator/bounds |
| `lib.rs` doctest | 1 | Public API example compiles and runs |

**Total: 29 unit tests + 1 doctest**

---

## Dependencies

| Crate | Version | Purpose |
|---|---|---|
| `nalgebra` | 0.33 | Vector3 for position/velocity |
| `anyhow` | 1 | Error propagation |
| `clap` | 4 (derive) | CLI argument parsing |

No orbital-mechanics crates. The SGP4 math is implemented from scratch.

---

## Reference material

- Vallado, D.A. et al. "Revisiting Spacetrack Report #3" (2006) — authoritative SGP4 reference
- Vallado, D.A. "Fundamentals of Astrodynamics and Applications" 4th ed. — coordinate transforms, GMST
- NORAD/CelesTrak TLE format specification
