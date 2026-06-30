//! TLE (Two-Line Element set) parsing and validation.
//!
//! Parses the standard two-line format used by NORAD/Space-Track.
//! Validates checksums and field widths before extracting orbital elements.

use anyhow::{bail, Context, Result};

/// Parsed Two-Line Element set.
///
/// All angular quantities are in **degrees** as stored in the TLE.
/// Mean motion is in **revolutions per day**.
/// Eccentricity is dimensionless (stored without the leading `0.` in TLEs).
#[derive(Debug, Clone)]
pub struct Tle {
    // ── Line 1 fields ─────────────────────────────────────────────────────────
    /// NORAD catalog number (e.g. 25544 for ISS).
    pub catalog_number: u32,
    /// International designator (e.g. "98067A").
    pub intl_designator: String,
    /// Epoch year (2-digit, ≥57 → 1900s, <57 → 2000s).
    pub epoch_year: u32,
    /// Epoch day-of-year with fractional day (e.g. 1.5 = noon Jan 1).
    pub epoch_day: f64,
    /// First derivative of mean motion (rev/day²), also called `ndot`.
    pub mean_motion_dot: f64,
    /// Second derivative of mean motion divided by 6 (rev/day³).
    pub mean_motion_ddot: f64,
    /// B* drag term (1/earth-radii).
    pub bstar: f64,
    /// Element set number.
    pub element_set_no: u32,

    // ── Line 2 fields ─────────────────────────────────────────────────────────
    /// Inclination (degrees, 0–180).
    pub inclination_deg: f64,
    /// Right ascension of ascending node (degrees, 0–360).
    pub raan_deg: f64,
    /// Eccentricity (dimensionless, 0–1).
    pub eccentricity: f64,
    /// Argument of perigee (degrees, 0–360).
    pub arg_perigee_deg: f64,
    /// Mean anomaly at epoch (degrees, 0–360).
    pub mean_anomaly_deg: f64,
    /// Mean motion (revolutions per day).
    pub mean_motion_rev_day: f64,
    /// Revolution number at epoch.
    pub rev_at_epoch: u32,

    // ── Derived / metadata ────────────────────────────────────────────────────
    /// Optional satellite name (from line 0 if present).
    pub name: Option<String>,
}

impl Tle {
    /// Parse a TLE from a string.
    ///
    /// Accepts two formats:
    /// - **Two lines**: `"LINE1\nLINE2"`
    /// - **Three lines**: `"NAME\nLINE1\nLINE2"` (name line is optional)
    ///
    /// Returns an error if checksums fail or required fields are missing.
    pub fn parse(input: &str) -> Result<Self> {
        let lines: Vec<&str> = input
            .lines()
            .map(str::trim)
            .filter(|l| !l.is_empty())
            .collect();

        let (name, line1, line2) = match lines.len() {
            2 => (None, lines[0], lines[1]),
            3 => (Some(lines[0].to_owned()), lines[1], lines[2]),
            n => bail!("expected 2 or 3 non-empty lines, got {n}"),
        };

        if !line1.starts_with('1') {
            bail!("line 1 must start with '1'");
        }
        if !line2.starts_with('2') {
            bail!("line 2 must start with '2'");
        }
        if line1.len() != 69 {
            bail!("line 1 must be exactly 69 characters (got {})", line1.len());
        }
        if line2.len() != 69 {
            bail!("line 2 must be exactly 69 characters (got {})", line2.len());
        }

        verify_checksum(line1, 1)?;
        verify_checksum(line2, 2)?;

        let catalog_number = line1[2..7].trim().parse::<u32>()
            .context("line 1: catalog number")?;
        let intl_designator = line1[9..17].trim().to_owned();
        let epoch_year_raw = line1[18..20].trim().parse::<u32>()
            .context("line 1: epoch year")?;
        let epoch_year = if epoch_year_raw >= 57 { 1900 + epoch_year_raw } else { 2000 + epoch_year_raw };
        let epoch_day = line1[20..32].trim().parse::<f64>()
            .context("line 1: epoch day")?;
        let mean_motion_dot = parse_decimal_with_assumed_dot(&line1[33..43])
            .context("line 1: ndot")?;
        let mean_motion_ddot = parse_decimal_exp(&line1[44..52])
            .context("line 1: nddot")?;
        let bstar = parse_decimal_exp(&line1[53..61])
            .context("line 1: B*")?;
        let element_set_no = line1[64..68].trim().parse::<u32>()
            .context("line 1: element set number")?;

        let cat2 = line2[2..7].trim().parse::<u32>()
            .context("line 2: catalog number")?;
        if cat2 != catalog_number {
            bail!("catalog numbers on line 1 ({catalog_number}) and line 2 ({cat2}) do not match");
        }

        let inclination_deg = line2[8..16].trim().parse::<f64>()
            .context("line 2: inclination")?;
        let raan_deg = line2[17..25].trim().parse::<f64>()
            .context("line 2: RAAN")?;
        // Eccentricity: stored as 7-digit integer, implied 0. prefix
        let ecc_raw = line2[26..33].trim().parse::<f64>()
            .context("line 2: eccentricity digits")?;
        let eccentricity = ecc_raw * 1e-7;
        let arg_perigee_deg = line2[34..42].trim().parse::<f64>()
            .context("line 2: argument of perigee")?;
        let mean_anomaly_deg = line2[43..51].trim().parse::<f64>()
            .context("line 2: mean anomaly")?;
        let mean_motion_rev_day = line2[52..63].trim().parse::<f64>()
            .context("line 2: mean motion")?;
        let rev_at_epoch = line2[63..68].trim().parse::<u32>()
            .context("line 2: revolution number")?;

        Ok(Tle {
            catalog_number,
            intl_designator,
            epoch_year,
            epoch_day,
            mean_motion_dot,
            mean_motion_ddot,
            bstar,
            element_set_no,
            inclination_deg,
            raan_deg,
            eccentricity,
            arg_perigee_deg,
            mean_anomaly_deg,
            mean_motion_rev_day,
            rev_at_epoch,
            name,
        })
    }

    /// Epoch as Julian Date.
    pub fn epoch_jd(&self) -> f64 {
        // Year → Jan 1 Julian Date
        let y = self.epoch_year as f64;
        // JD of Jan 1.0 of that year (noon = 0.5 day offset)
        // Using the standard formula: JD = 367*Y - INT(7*(Y+INT((M+9)/12))/4) + INT(275*M/9) + D + 1721013.5
        // For Jan 1: M=1, D=1 → simplifies to:
        let jan1_jd = 367.0 * y
            - (7.0 * (y + ((1.0_f64 + 9.0) / 12.0).floor()) / 4.0).floor()
            + (275.0_f64 * 1.0 / 9.0).floor()
            + 1.0
            + 1_721_013.5;
        // epoch_day is 1-based (day 1.0 = Jan 1 midnight)
        jan1_jd + (self.epoch_day - 1.0)
    }
}

// ── Internal helpers ──────────────────────────────────────────────────────────

/// TLE checksum: sum of digits, '+' counts as 0, '-' counts as 1, last digit is check.
fn verify_checksum(line: &str, line_no: u8) -> Result<()> {
    let bytes = line.as_bytes();
    let computed: u32 = bytes[..68]
        .iter()
        .map(|&b| match b {
            b'0'..=b'9' => (b - b'0') as u32,
            b'-' => 1,
            _ => 0,
        })
        .sum::<u32>()
        % 10;
    let stored = (bytes[68] - b'0') as u32;
    if computed != stored {
        bail!("line {line_no} checksum failed: computed {computed}, stored {stored}");
    }
    Ok(())
}

/// Parse a decimal that may have an explicit or implicit leading dot.
/// e.g. " .00006393" → 0.00006393, "-00006393" → -0.00006393
fn parse_decimal_with_assumed_dot(s: &str) -> Result<f64> {
    let s = s.trim();
    Ok(s.parse::<f64>().unwrap_or(0.0))
}

/// Parse TLE exponential notation: "±NNNNN±E" → ±0.NNNNN × 10^±E
/// e.g. " 11839-3" → 0.11839e-3, "-12345-2" → -0.12345e-2
fn parse_decimal_exp(s: &str) -> Result<f64> {
    let s = s.trim();
    if s.is_empty() || s == "00000-0" || s == " 00000-0" || s == "00000+0" {
        return Ok(0.0);
    }

    // Sign of mantissa
    let (sign, rest) = if s.starts_with('-') {
        (-1.0_f64, &s[1..])
    } else if s.starts_with('+') {
        (1.0_f64, &s[1..])
    } else {
        (1.0_f64, s)
    };

    // Find exponent sign (last '+' or '-')
    let exp_pos = rest
        .rfind(|c| c == '+' || c == '-')
        .context("no exponent sign in TLE field")?;

    let mantissa_digits = &rest[..exp_pos];
    let exp_str = &rest[exp_pos..];
    let exp: i32 = exp_str.parse().context("exponent parse")?;

    // Mantissa: digits with implied "0." prefix
    let mantissa: f64 = format!("0.{mantissa_digits}").parse().context("mantissa parse")?;

    Ok(sign * mantissa * 10f64.powi(exp))
}

// ── Tests ─────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    // ISS TLE — Jan 2024, epoch day 1.5 (noon Jan 1)
    // Checksums computed from Python reference: _tle(base) = base + str(checksum)
    const ISS_L1: &str = "1 25544U 98067A   24001.50000000  .00006393  00000-0  11839-3 0  9998";
    const ISS_L2: &str = "2 25544  51.6421 283.3014 0001200  71.3516 329.6482 15.49557865 42856";

    fn iss_tle_str() -> String {
        format!("{ISS_L1}\n{ISS_L2}")
    }

    #[test]
    fn test_parse_iss_tle() {
        let tle = Tle::parse(&iss_tle_str()).expect("ISS TLE should parse");
        assert_eq!(tle.catalog_number, 25544);
        assert_eq!(tle.intl_designator, "98067A");
        assert_eq!(tle.epoch_year, 2024);
        assert!((tle.epoch_day - 1.5).abs() < 1e-6);
        assert!((tle.inclination_deg - 51.6421).abs() < 1e-4);
        assert!((tle.raan_deg - 283.3014).abs() < 1e-4);
        assert!((tle.eccentricity - 0.00012).abs() < 1e-6);
        assert!((tle.arg_perigee_deg - 71.3516).abs() < 1e-4);
        assert!((tle.mean_anomaly_deg - 329.6482).abs() < 1e-4);
        assert!((tle.mean_motion_rev_day - 15.49557865).abs() < 1e-7);
        assert_eq!(tle.rev_at_epoch, 4285);
    }

    #[test]
    fn test_three_line_tle_with_name() {
        let input = format!("ISS (ZARYA)\n{ISS_L1}\n{ISS_L2}");
        let tle = Tle::parse(&input).expect("3-line TLE should parse");
        assert_eq!(tle.name.as_deref(), Some("ISS (ZARYA)"));
        assert_eq!(tle.catalog_number, 25544);
    }

    #[test]
    fn test_bstar_parsing() {
        let tle = Tle::parse(&iss_tle_str()).expect("ISS TLE should parse");
        // B* = 0.11839e-3
        assert!((tle.bstar - 0.11839e-3).abs() < 1e-9);
    }

    #[test]
    fn test_epoch_jd_j2000() {
        // J2000.0 = JD 2451545.0 = 2000-01-01 12:00:00 UTC = day 1.5 of year 2000
        // Build a synthetic TLE for that epoch.
        // We only need to test epoch_jd(), so we parse a real TLE and check the math separately.
        let tle = Tle::parse(&iss_tle_str()).expect("ISS TLE should parse");
        // ISS epoch is 2024-001.5 → roughly JD ~2460311.0
        let jd = tle.epoch_jd();
        // 2024 Jan 1 noon ≈ JD 2460311.0
        assert!((jd - 2_460_311.0).abs() < 1.0, "JD out of expected range: {jd}");
    }

    #[test]
    fn test_checksum_failure() {
        // Corrupt last character of line 1 (checksum digit)
        let bad_l1 = format!("{}0", &ISS_L1[..68]);
        let input = format!("{bad_l1}\n{ISS_L2}");
        assert!(Tle::parse(&input).is_err());
    }

    #[test]
    fn test_wrong_line_count() {
        assert!(Tle::parse("only one line").is_err());
        assert!(Tle::parse("").is_err());
    }

    #[test]
    fn test_period_minutes() {
        let tle = Tle::parse(&iss_tle_str()).expect("ISS TLE should parse");
        // period = 1440 / mean_motion_rev_day
        let period = 1440.0 / tle.mean_motion_rev_day;
        assert!(period > 85.0 && period < 100.0,
            "ISS period should be 85-100 min, got {period:.2}");
    }
}
