//! Coordinate frame transformations.
//!
//! Chain: TEME → ECEF → Geodetic (spherical approx)
//!
//! Reference: Vallado, "Fundamentals of Astrodynamics and Applications", 4th ed.
//! GMST formula: IAU 1982 model (same as sgp4 library convention).

use nalgebra::Vector3;
use std::f64::consts::TAU; // 2π

/// Earth's mean radius in km.
pub const EARTH_RADIUS_KM: f64 = 6371.0;

/// Compute Greenwich Mean Sidereal Time (radians) from a Julian Date.
///
/// Uses the IAU 1982 model, split into integer + fractional JD parts for
/// numerical precision. Matches the Python `sgp4` library's convention.
///
/// # Arguments
/// * `jd`  — integer part of Julian Date (e.g. 2451545)
/// * `jd_frac` — fractional part (0.0 to 1.0)
pub fn gmst_radians(jd: f64, jd_frac: f64) -> f64 {
    // Julian centuries from J2000.0 (JD 2451545.0)
    let t = ((jd - 2_451_545.0) + jd_frac) / 36525.0;

    // IAU 1982 GMST polynomial (seconds of time)
    let gmst_s = 67310.54841
        + (876_600.0 * 3600.0 + 8_640_184.812_866) * t
        + 0.093_104 * t * t
        - 6.2e-6 * t * t * t;

    // Convert seconds → radians, wrap to [0, 2π)
    let gmst_rad = (gmst_s / 86400.0) * TAU;
    gmst_rad.rem_euclid(TAU)
}

/// Rotate a position vector from TEME to ECEF frame.
///
/// The TEME→ECEF transform is a single Z-axis rotation by the GMST angle.
/// Velocity in ECEF requires an additional Earth-rotation correction term,
/// handled separately in [`teme_to_ecef_rv`].
pub fn teme_to_ecef(r_teme: Vector3<f64>, gmst: f64) -> Vector3<f64> {
    let (s, c) = gmst.sin_cos();
    Vector3::new(
        c * r_teme.x + s * r_teme.y,
        -s * r_teme.x + c * r_teme.y,
        r_teme.z,
    )
}

/// Earth's rotation rate (rad/s), WGS-84.
const OMEGA_EARTH: f64 = 7.292_115_0e-5;

/// Rotate position and velocity from TEME to ECEF.
///
/// Velocity in ECEF = R·v_teme − ω×r_ecef
/// where ω = [0, 0, Ω_earth] and R is the Z-rotation matrix.
pub fn teme_to_ecef_rv(
    r_teme: Vector3<f64>,
    v_teme: Vector3<f64>,
    gmst: f64,
) -> (Vector3<f64>, Vector3<f64>) {
    let r_ecef = teme_to_ecef(r_teme, gmst);
    let (s, c) = gmst.sin_cos();
    // Rotated velocity
    let v_rot = Vector3::new(
        c * v_teme.x + s * v_teme.y,
        -s * v_teme.x + c * v_teme.y,
        v_teme.z,
    );
    // Earth-rotation correction: −ω × r_ecef = [Ω·y, −Ω·x, 0]
    let v_ecef = Vector3::new(
        v_rot.x + OMEGA_EARTH * r_ecef.y,
        v_rot.y - OMEGA_EARTH * r_ecef.x,
        v_rot.z,
    );
    (r_ecef, v_ecef)
}

/// Convert ECEF position (km) to geodetic coordinates.
///
/// Uses the spherical approximation: accurate to ~1 km for LEO.
/// Returns `(latitude_deg, longitude_deg, altitude_km)`.
pub fn ecef_to_geodetic(r_ecef: Vector3<f64>) -> (f64, f64, f64) {
    let r_mag = r_ecef.norm();
    let lat = (r_ecef.z / r_mag).asin().to_degrees();
    let lon = r_ecef.y.atan2(r_ecef.x).to_degrees();
    let alt = r_mag - EARTH_RADIUS_KM;
    (lat, lon, alt)
}

/// Convert a Julian Date to (integer JD, fractional JD) for GMST precision.
pub fn jd_split(jd: f64) -> (f64, f64) {
    let jd_int = jd.floor();
    (jd_int, jd - jd_int)
}

// ── Tests ─────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    const TOL: f64 = 1e-9;
    const DEG_TOL: f64 = 0.1; // degrees

    #[test]
    fn test_gmst_returns_in_0_2pi() {
        // Any time should give a result in [0, 2π)
        let g = gmst_radians(2_460_310.5, 0.0); // 2024 Jan 1 midnight
        assert!(g >= 0.0 && g < TAU, "GMST out of range: {g}");
    }

    #[test]
    fn test_gmst_advances_one_sidereal_day() {
        // After 86164.1 seconds (one sidereal day), GMST should advance by 2π
        let jd1 = 2_460_310.5;
        let jd2 = jd1 + 86164.1 / 86400.0;
        let g1 = gmst_radians(jd1, 0.0);
        let g2 = gmst_radians(jd2, 0.0);
        let diff = (g2 - g1).rem_euclid(TAU);
        assert!(diff < 0.01, "GMST sidereal-day advance error: {diff:.6} rad");
    }

    #[test]
    fn test_teme_to_ecef_preserves_norm() {
        let r = Vector3::new(5000.0, 3000.0, 2000.0);
        let gmst = gmst_radians(2_460_400.0, 0.25);
        let r_ecef = teme_to_ecef(r, gmst);
        let delta = (r.norm() - r_ecef.norm()).abs();
        assert!(delta < TOL, "norm changed by {delta}");
    }

    #[test]
    fn test_teme_to_ecef_z_unchanged() {
        // Z-rotation leaves z coordinate invariant
        let r = Vector3::new(5000.0, 2000.0, 4000.0);
        let gmst = gmst_radians(2_460_500.0, 0.5);
        let r_ecef = teme_to_ecef(r, gmst);
        assert!((r.z - r_ecef.z).abs() < TOL);
    }

    #[test]
    fn test_ecef_to_geodetic_north_pole() {
        // [0, 0, R+500] should give lat ≈ 90°
        let r = Vector3::new(0.0, 0.0, EARTH_RADIUS_KM + 500.0);
        let (lat, _lon, alt) = ecef_to_geodetic(r);
        assert!((lat - 90.0).abs() < DEG_TOL, "lat {lat}");
        assert!((alt - 500.0).abs() < 1.0, "alt {alt}");
    }

    #[test]
    fn test_ecef_to_geodetic_equator_prime_meridian() {
        let r = Vector3::new(EARTH_RADIUS_KM + 400.0, 0.0, 0.0);
        let (lat, lon, alt) = ecef_to_geodetic(r);
        assert!(lat.abs() < DEG_TOL);
        assert!(lon.abs() < DEG_TOL);
        assert!((alt - 400.0).abs() < 1.0);
    }

    #[test]
    fn test_ecef_to_geodetic_bounds() {
        for (x, y, z) in [(6871.0, 0.0, 0.0), (0.0, 6871.0, 0.0), (4000.0, 4000.0, 3000.0)] {
            let (lat, lon, _alt) = ecef_to_geodetic(Vector3::new(x, y, z));
            assert!((-90.0..=90.0).contains(&lat));
            assert!((-180.0..=180.0).contains(&lon));
        }
    }

    #[test]
    fn test_teme_ecef_rv_z_same_as_position_only() {
        // Position component of rv should match the position-only function
        let r = Vector3::new(6800.0, 1000.0, -500.0);
        let v = Vector3::new(-0.5, 7.5, 0.1);
        let gmst = 1.23456;
        let r_pos = teme_to_ecef(r, gmst);
        let (r_rv, _v_rv) = teme_to_ecef_rv(r, v, gmst);
        assert!((r_pos - r_rv).norm() < TOL);
    }
}
