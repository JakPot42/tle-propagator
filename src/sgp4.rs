//! Simplified secular SGP4 propagator.
//!
//! ## What this implements
//!
//! Secular perturbations from Earth oblateness (J2 zonal harmonic) applied
//! to the classic Keplerian two-body problem:
//!
//! - **dΩ/dt** — nodal regression (RAAN drift) from J2
//! - **dω/dt** — apsidal precession from J2
//! - **dM/dt** — anomalistic correction from J2 (orbit period differs from
//!   nodal period due to oblateness)
//! - **B\* drag** — TLE-supplied `ndot` propagates mean motion linearly,
//!   causing a slow orbital decay in semi-major axis
//!
//! ## What this does NOT implement
//!
//! - Short-period and long-period periodic perturbation terms
//! - J3/J4 higher-order zonal harmonics
//! - Deep-space resonance (SDP4) for high-altitude objects
//! - The Kozai→Brouwer mean-element conversion done in production SGP4
//!
//! Expected accuracy: **1–5 km for LEO over one or two orbits**, degrading
//! with time. This is a physics demonstration, not a NORAD-compatible
//! propagator. See README for full accuracy disclaimer.

use anyhow::{bail, Result};
use nalgebra::Vector3;
use std::f64::consts::{PI, TAU};

use crate::tle::Tle;

// ── Physical constants ────────────────────────────────────────────────────────

/// GM (Earth's gravitational parameter), km³/s².
const GM: f64 = 3.986_004_418e5;

/// Earth equatorial radius, km (WGS-84).
const R_EARTH: f64 = 6_378.137;

/// J2 zonal harmonic — dominant oblateness term.
const J2: f64 = 1.082_629_989_05e-3;

// ── Public types ──────────────────────────────────────────────────────────────

/// Position and velocity in the TEME frame.
#[derive(Debug, Clone)]
pub struct StateVector {
    /// Position (km), TEME frame.
    pub r: Vector3<f64>,
    /// Velocity (km/s), TEME frame.
    pub v: Vector3<f64>,
}

/// Precomputed propagator for a single TLE epoch.
///
/// Create with [`Propagator::new`], then call [`propagate_minutes`] or
/// [`propagate_seconds`] for each output time.
pub struct Propagator {
    // Epoch orbital elements (rad / km / rad·s⁻¹)
    e0:     f64, // eccentricity
    i0:     f64, // inclination (rad)
    omega0: f64, // RAAN Ω at epoch (rad)
    w0:     f64, // argument of perigee ω at epoch (rad)
    m0:     f64, // mean anomaly M at epoch (rad)
    n0:     f64, // Keplerian mean motion at epoch (rad/s)

    /// Mean motion half-derivative from TLE (rad/s²).
    /// TLE `ndot` field is (1/2) × dn/dt, so dn/dt = 2 × ndot.
    ndot:   f64,

    // Precomputed J2 secular drift rates (rad/s)
    d_omega: f64, // dΩ/dt
    d_w:     f64, // dω/dt
    d_m_j2:  f64, // J2 anomalistic correction to dM/dt (beyond n₀)
}

impl Propagator {
    /// Initialise from a parsed TLE.
    ///
    /// Returns an error if the TLE elements are physically invalid (e ≥ 1,
    /// negative mean motion, orbit below Earth's surface at epoch).
    pub fn new(tle: &Tle) -> Result<Self> {
        let e0 = tle.eccentricity;
        if !(0.0..1.0).contains(&e0) {
            bail!("eccentricity {e0} out of range [0, 1)");
        }
        if tle.mean_motion_rev_day <= 0.0 {
            bail!("mean motion must be positive, got {}", tle.mean_motion_rev_day);
        }

        let i0     = tle.inclination_deg.to_radians();
        let omega0 = tle.raan_deg.to_radians();
        let w0     = tle.arg_perigee_deg.to_radians();
        let m0     = tle.mean_anomaly_deg.to_radians();

        // Mean motion: rev/day → rad/s
        let n0 = tle.mean_motion_rev_day * TAU / 86_400.0;

        // TLE ndot: rev/day² → rad/s².  TLE stores (1/2)·dn/dt.
        let ndot = tle.mean_motion_dot * TAU / (86_400.0_f64.powi(2));

        // Keplerian semi-major axis from n₀ — used for validation and J2 rates
        let a0 = (GM / (n0 * n0)).powf(1.0 / 3.0);

        // Sanity: perigee must be above Earth surface
        let r_perigee = a0 * (1.0 - e0);
        if r_perigee < R_EARTH {
            bail!(
                "TLE perigee ({:.1} km) is below Earth's surface ({:.1} km)",
                r_perigee, R_EARTH
            );
        }

        // J2 secular drift rates — Brouwer secular theory, first-order J2
        let p0  = a0 * (1.0 - e0 * e0);          // semi-latus rectum (km)
        let eta = (1.0 - e0 * e0).sqrt();          // √(1 − e²)
        let b   = R_EARTH / p0;                    // (Rₑ/p) ratio

        // dΩ/dt = −(3/2) n₀ J₂ (Rₑ/p)² cos(i)
        let d_omega = -1.5 * n0 * J2 * b * b * i0.cos();
        // dω/dt = (3/4) n₀ J₂ (Rₑ/p)² (5cos²i − 1)
        let d_w     = 0.75  * n0 * J2 * b * b * (5.0 * i0.cos().powi(2) - 1.0);
        // anomalistic correction to dM/dt = (3/4) n₀ J₂ (Rₑ/p)² η (3cos²i − 1)
        let d_m_j2  = 0.75  * n0 * J2 * b * b * eta * (3.0 * i0.cos().powi(2) - 1.0);

        Ok(Self { e0, i0, omega0, w0, m0, n0, ndot, d_omega, d_w, d_m_j2 })
    }

    /// Propagate `dt_min` minutes after epoch and return TEME state vector.
    pub fn propagate_minutes(&self, dt_min: f64) -> Result<StateVector> {
        self.propagate_seconds(dt_min * 60.0)
    }

    /// Propagate `dt_sec` seconds after epoch and return TEME state vector.
    ///
    /// Negative values propagate backward in time.
    pub fn propagate_seconds(&self, dt_sec: f64) -> Result<StateVector> {
        let e = self.e0;

        // Evolved mean motion including B* drag (linear approximation):
        //   n(t) ≈ n₀ + (dn/dt)·t = n₀ + 2·ndot·t
        let n_t = (self.n0 + 2.0 * self.ndot * dt_sec).max(1e-10);

        // Semi-major axis from evolved mean motion (drag causes slow decay)
        let a_t = (GM / (n_t * n_t)).powf(1.0 / 3.0);

        // Secular mean elements at time t
        let omega_t = self.omega0 + self.d_omega * dt_sec;
        let w_t     = self.w0     + self.d_w     * dt_sec;

        // Mean anomaly: base Keplerian propagation + J2 anomalistic correction
        // + TLE ndot contribution: M(t) = M₀ + (n₀ + ΔnJ2)·t + ndot·t²
        let m_t = (self.m0
            + (self.n0 + self.d_m_j2) * dt_sec
            + self.ndot * dt_sec * dt_sec)
            .rem_euclid(TAU);

        // Solve Kepler's equation M = E − e·sin(E) for eccentric anomaly E
        let ecc_anom = solve_kepler(m_t, e)?;
        let cos_e = ecc_anom.cos();
        let sin_e = ecc_anom.sin();

        // Radius magnitude (km)
        let r_mag = a_t * (1.0 - e * cos_e);
        if r_mag < R_EARTH {
            bail!("orbit decayed below Earth's surface (r = {r_mag:.1} km)");
        }

        // Perifocal (PQW) position components
        let eta_t = (1.0 - e * e).sqrt(); // ≈ constant for simplified model
        let r_p   = a_t * (cos_e - e);
        let r_q   = a_t * eta_t * sin_e;

        // Perifocal velocity components (vis-viva, eccentric anomaly form)
        let sqrt_gma = (GM * a_t).sqrt();
        let v_p = sqrt_gma / r_mag * (-sin_e);
        let v_q = sqrt_gma / r_mag * (eta_t * cos_e);

        // Rotate PQW → TEME via Euler 3-1-3: R_z(−Ω) · R_x(−i) · R_z(−ω)
        // P̂ and Q̂ are the first two columns of the combined rotation matrix.
        let (si, ci) = self.i0.sin_cos();
        let (so, co) = omega_t.sin_cos();
        let (sw, cw) = w_t.sin_cos();

        let p_hat = Vector3::new(
             co * cw - so * sw * ci,
             so * cw + co * sw * ci,
             sw * si,
        );
        let q_hat = Vector3::new(
            -co * sw - so * cw * ci,
            -so * sw + co * cw * ci,
             cw * si,
        );

        Ok(StateVector {
            r: p_hat * r_p + q_hat * r_q,
            v: p_hat * v_p + q_hat * v_q,
        })
    }
}

// ── Kepler equation solver ────────────────────────────────────────────────────

/// Solve Kepler's equation M = E − e·sin(E) for eccentric anomaly E.
///
/// Uses Newton–Raphson iteration. Converges to f64 precision in 4–6 steps
/// for any eccentricity 0 ≤ e < 1.
fn solve_kepler(m: f64, e: f64) -> Result<f64> {
    // Starting guess: Vallado's starter, good for all e < 1
    let mut ea = if m < PI { m + e * 0.5 } else { m - e * 0.5 };

    for _ in 0..50 {
        let f  = ea - e * ea.sin() - m;   // residual
        let fp = 1.0 - e * ea.cos();       // derivative
        let step = f / fp;
        ea -= step;
        if step.abs() < 1e-12 {
            return Ok(ea);
        }
    }
    bail!("Kepler solver did not converge (M = {m:.6}, e = {e:.8})")
}

// ── Tests ─────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tle::Tle;
    use crate::transforms::{ecef_to_geodetic, gmst_radians, jd_split, teme_to_ecef,
                             EARTH_RADIUS_KM};

    const ISS_L1: &str = "1 25544U 98067A   24001.50000000  .00006393  00000-0  11839-3 0  9998";
    const ISS_L2: &str = "2 25544  51.6421 283.3014 0001200  71.3516 329.6482 15.49557865 42856";
    const DEB_L1: &str = "1 22285U 92093B   24001.50000000  .00000213  00000-0  48900-4 0  9995";
    const DEB_L2: &str = "2 22285  51.6150 281.1240 0012340  85.2120 274.9810 15.49124231 16724";

    fn iss() -> (Tle, Propagator) {
        let tle = Tle::parse(&format!("{ISS_L1}\n{ISS_L2}")).unwrap();
        let prop = Propagator::new(&tle).unwrap();
        (tle, prop)
    }

    // ── Kepler solver ──────────────────────────────────────────────────────────

    #[test]
    fn test_kepler_circular_orbit() {
        // For e=0, E must equal M exactly
        for &m in &[0.0, 0.5, 1.0, PI, 5.5] {
            let ea = solve_kepler(m, 0.0).unwrap();
            assert!((ea - m).abs() < 1e-12, "circular: E={ea} vs M={m}");
        }
    }

    #[test]
    fn test_kepler_roundtrip() {
        // M = E − e·sin(E) must recover the input M
        let e = 0.00012; // ISS-like
        for &m in &[0.1, 1.0, 2.0, 4.0, 5.5] {
            let ea = solve_kepler(m, e).unwrap();
            let m_check = ea - e * ea.sin();
            assert!((m_check - m).abs() < 1e-11, "roundtrip error at M={m:.3}");
        }
    }

    #[test]
    fn test_kepler_high_eccentricity() {
        // Still converges for higher eccentricities (Molniya-like, e≈0.7)
        let e = 0.7;
        let ea = solve_kepler(1.2, e).unwrap();
        let m_check = ea - e * ea.sin();
        assert!((m_check - 1.2).abs() < 1e-10);
    }

    // ── Propagator basics ──────────────────────────────────────────────────────

    #[test]
    fn test_propagator_new_ok() {
        let (_tle, _prop) = iss();
    }

    #[test]
    fn test_epoch_position_above_earth() {
        let (_tle, prop) = iss();
        let sv = prop.propagate_minutes(0.0).unwrap();
        assert!(sv.r.norm() > EARTH_RADIUS_KM, "at-epoch position below surface");
    }

    #[test]
    fn test_iss_epoch_altitude_380_to_450_km() {
        let (_tle, prop) = iss();
        let sv = prop.propagate_minutes(0.0).unwrap();
        let alt = sv.r.norm() - EARTH_RADIUS_KM;
        assert!(alt > 380.0 && alt < 450.0, "ISS altitude {alt:.1} km out of 380-450 range");
    }

    #[test]
    fn test_velocity_7_to_8_km_s() {
        let (_tle, prop) = iss();
        let sv = prop.propagate_minutes(0.0).unwrap();
        let speed = sv.v.norm();
        assert!(speed > 7.0 && speed < 8.0, "ISS speed {speed:.3} km/s outside 7-8 range");
    }

    #[test]
    fn test_position_after_60min_still_in_leo() {
        let (_tle, prop) = iss();
        let sv = prop.propagate_minutes(60.0).unwrap();
        let alt = sv.r.norm() - EARTH_RADIUS_KM;
        assert!(alt > 350.0 && alt < 500.0, "altitude after 60 min: {alt:.1} km");
    }

    #[test]
    fn test_position_after_one_period_plausible() {
        let (tle, prop) = iss();
        let period = 1440.0 / tle.mean_motion_rev_day;
        let sv = prop.propagate_minutes(period).unwrap();
        let alt = sv.r.norm() - EARTH_RADIUS_KM;
        assert!(alt > 350.0 && alt < 500.0, "altitude after 1 period: {alt:.1} km");
    }

    #[test]
    fn test_internal_consistency_same_state() {
        // Two propagators from the same TLE must give identical results
        let tle = Tle::parse(&format!("{ISS_L1}\n{ISS_L2}")).unwrap();
        let p1 = Propagator::new(&tle).unwrap();
        let p2 = Propagator::new(&tle).unwrap();
        let s1 = p1.propagate_minutes(45.0).unwrap();
        let s2 = p2.propagate_minutes(45.0).unwrap();
        assert!((s1.r - s2.r).norm() < 1e-9, "identical TLEs gave different positions");
    }

    // ── TEME → geodetic pipeline ───────────────────────────────────────────────

    #[test]
    fn test_geodetic_lat_lon_bounds() {
        let (tle, prop) = iss();
        let jd = tle.epoch_jd() + 60.0 / 1440.0;
        let (jd_i, jd_f) = jd_split(jd);
        let sv = prop.propagate_minutes(60.0).unwrap();
        let gmst = gmst_radians(jd_i, jd_f);
        let r_ecef = teme_to_ecef(sv.r, gmst);
        let (lat, lon, alt) = ecef_to_geodetic(r_ecef);
        assert!((-90.0..=90.0).contains(&lat),  "lat out of bounds: {lat}");
        assert!((-180.0..=180.0).contains(&lon), "lon out of bounds: {lon}");
        assert!(alt > 350.0 && alt < 500.0, "ECEF altitude {alt:.1} km");
    }

    #[test]
    fn test_iss_inclination_limits_latitude() {
        // ISS inclination = 51.64°, so ground track should never exceed ±52°
        let (tle, prop) = iss();
        let jd_epoch = tle.epoch_jd();
        for step in 0..20 {
            let dt = step as f64 * 5.0;
            let jd = jd_epoch + dt / 1440.0;
            let (jd_i, jd_f) = jd_split(jd);
            let sv = prop.propagate_minutes(dt).unwrap();
            let gmst = gmst_radians(jd_i, jd_f);
            let r_ecef = teme_to_ecef(sv.r, gmst);
            let (lat, _lon, _alt) = ecef_to_geodetic(r_ecef);
            assert!(lat.abs() <= 55.0, "lat {lat:.2}° exceeds ISS inclination limit");
        }
    }

    // ── Two-object comparison ──────────────────────────────────────────────────

    #[test]
    fn test_different_objects_different_positions() {
        let iss_tle = Tle::parse(&format!("{ISS_L1}\n{ISS_L2}")).unwrap();
        let deb_tle = Tle::parse(&format!("{DEB_L1}\n{DEB_L2}")).unwrap();
        let p_iss = Propagator::new(&iss_tle).unwrap();
        let p_deb = Propagator::new(&deb_tle).unwrap();
        let s_iss = p_iss.propagate_minutes(60.0).unwrap();
        let s_deb = p_deb.propagate_minutes(60.0).unwrap();
        let dist = (s_iss.r - s_deb.r).norm();
        assert!(dist > 10.0, "different satellites at same time should differ by >10 km, got {dist:.1}");
    }

    #[test]
    fn test_miss_distance_same_tle_same_time() {
        // Two propagators from identical TLE propagated to the same time → ≈0 km
        let tle = Tle::parse(&format!("{ISS_L1}\n{ISS_L2}")).unwrap();
        let p1 = Propagator::new(&tle).unwrap();
        let p2 = Propagator::new(&tle).unwrap();
        let sv1 = p1.propagate_minutes(90.0).unwrap();
        let sv2 = p2.propagate_minutes(90.0).unwrap();
        let dist = (sv1.r - sv2.r).norm();
        assert!(dist < 1e-6, "same TLE same time miss distance: {dist} km");
    }
}
