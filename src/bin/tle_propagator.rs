use std::path::PathBuf;

use anyhow::{Context, Result};
use clap::{Parser, Subcommand};

use tle_propagator::{
    ecef_to_geodetic, gmst_radians, jd_split, teme_to_ecef, teme_to_ecef_rv, Propagator, Tle,
    EARTH_RADIUS_KM,
};

// ── Demo TLE: ISS, Jan 2024 ───────────────────────────────────────────────────
const DEMO_L1: &str = "1 25544U 98067A   24001.50000000  .00006393  00000-0  11839-3 0  9998";
const DEMO_L2: &str = "2 25544  51.6421 283.3014 0001200  71.3516 329.6482 15.49557865 42856";

// ── CLI ───────────────────────────────────────────────────────────────────────

#[derive(Parser)]
#[command(
    name = "tle-propagator",
    about = "TLE parser and simplified secular SGP4 propagator (J2 perturbations, B* drag)",
    long_about = "\
Propagates satellite positions from TLE data using a simplified secular SGP4\n\
model (J2 zonal harmonic + B* drag). Accuracy: 1-5 km for LEO over short\n\
timeframes. NOT a full SGP4 implementation — periodic correction terms are\n\
omitted. See README for details.\n\
\n\
Output frames: TEME (propagator native), ECEF (after GMST rotation), geodetic."
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Parse a TLE file and print orbital elements.
    Parse {
        /// Path to a text file containing a TLE (2 or 3 lines).
        file: PathBuf,
    },

    /// Propagate a TLE to N minutes after epoch and print position.
    Propagate {
        /// Path to a text file containing a TLE (2 or 3 lines).
        file: PathBuf,
        /// Minutes after epoch to propagate (negative = before epoch).
        #[arg(long, short, default_value_t = 0.0)]
        minutes: f64,
        /// Show geodetic coordinates (requires Julian date at epoch).
        #[arg(long)]
        geodetic: bool,
    },

    /// Run a demo with the ISS TLE (Jan 2024) — no file required.
    Demo {
        /// Number of sample points over one orbital period.
        #[arg(long, default_value_t = 10)]
        points: usize,
    },
}

// ── Entry point ───────────────────────────────────────────────────────────────

fn main() {
    let cli = Cli::parse();
    if let Err(e) = run(cli) {
        eprintln!("error: {e:#}");
        std::process::exit(1);
    }
}

fn run(cli: Cli) -> Result<()> {
    match cli.cmd {
        Cmd::Parse { file } => cmd_parse(&file),
        Cmd::Propagate { file, minutes, geodetic } => cmd_propagate(&file, minutes, geodetic),
        Cmd::Demo { points } => cmd_demo(points),
    }
}

// ── Subcommand handlers ───────────────────────────────────────────────────────

fn cmd_parse(path: &std::path::Path) -> Result<()> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("cannot read {}", path.display()))?;
    let tle = Tle::parse(&text)?;

    let period = 1440.0 / tle.mean_motion_rev_day;
    let a = (3.986_004_418e5_f64 / (tle.mean_motion_rev_day * std::f64::consts::TAU / 86400.0).powi(2))
        .powf(1.0 / 3.0);
    let perigee_alt = a * (1.0 - tle.eccentricity) - EARTH_RADIUS_KM;
    let apogee_alt  = a * (1.0 + tle.eccentricity) - EARTH_RADIUS_KM;

    println!();
    println!("  TLE PARSE RESULT");
    println!("  ================================================================");
    if let Some(name) = &tle.name {
        println!("  Name:         {name}");
    }
    println!("  Catalog #:    {}", tle.catalog_number);
    println!("  Intl. Des.:   {}", tle.intl_designator);
    println!("  Epoch:        {}-{:08.5} (JD {:.4})", tle.epoch_year, tle.epoch_day, tle.epoch_jd());
    println!("  ----------------------------------------------------------------");
    println!("  Inclination:  {:.4}°", tle.inclination_deg);
    println!("  RAAN:         {:.4}°", tle.raan_deg);
    println!("  Eccentricity: {:.7}", tle.eccentricity);
    println!("  Arg. Perigee: {:.4}°", tle.arg_perigee_deg);
    println!("  Mean Anomaly: {:.4}°", tle.mean_anomaly_deg);
    println!("  Mean Motion:  {:.8} rev/day", tle.mean_motion_rev_day);
    println!("  B* drag:      {:.4e} km⁻¹", tle.bstar);
    println!("  ----------------------------------------------------------------");
    println!("  Semi-major a: {a:.2} km");
    println!("  Perigee alt:  {perigee_alt:.1} km");
    println!("  Apogee alt:   {apogee_alt:.1} km");
    println!("  Period:       {period:.2} min");
    println!("  ================================================================");
    println!();
    Ok(())
}

fn cmd_propagate(path: &std::path::Path, minutes: f64, geodetic: bool) -> Result<()> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("cannot read {}", path.display()))?;
    let tle = Tle::parse(&text)?;
    let prop = Propagator::new(&tle)?;
    let sv = prop.propagate_minutes(minutes)?;

    println!();
    println!("  PROPAGATED STATE  (t = {minutes:+.2} min from epoch)");
    println!("  ================================================================");
    println!("  Frame: TEME");
    println!("  r = [{:>12.3}, {:>12.3}, {:>12.3}] km", sv.r.x, sv.r.y, sv.r.z);
    println!("  v = [{:>12.6}, {:>12.6}, {:>12.6}] km/s", sv.v.x, sv.v.y, sv.v.z);
    println!("  |r| = {:.3} km   |v| = {:.4} km/s", sv.r.norm(), sv.v.norm());

    if geodetic {
        let jd = tle.epoch_jd() + minutes / 1440.0;
        let (jd_i, jd_f) = jd_split(jd);
        let gmst = gmst_radians(jd_i, jd_f);
        let (r_ecef, v_ecef) = teme_to_ecef_rv(sv.r, sv.v, gmst);
        let (lat, lon, alt) = ecef_to_geodetic(r_ecef);
        println!("  ----------------------------------------------------------------");
        println!("  Frame: ECEF (after GMST rotation, GMST = {:.4}°)", gmst.to_degrees());
        println!("  r = [{:>12.3}, {:>12.3}, {:>12.3}] km", r_ecef.x, r_ecef.y, r_ecef.z);
        println!("  v = [{:>12.6}, {:>12.6}, {:>12.6}] km/s", v_ecef.x, v_ecef.y, v_ecef.z);
        println!("  ----------------------------------------------------------------");
        println!("  Geodetic (spherical approx, ±1 km):");
        println!("    Latitude:  {lat:>+9.4}°");
        println!("    Longitude: {lon:>+10.4}°");
        println!("    Altitude:  {alt:>9.2} km");
    }

    println!("  ================================================================");
    println!();
    Ok(())
}

fn cmd_demo(points: usize) -> Result<()> {
    let tle = Tle::parse(&format!("{DEMO_L1}\n{DEMO_L2}")).context("demo TLE parse")?;
    let prop = Propagator::new(&tle)?;
    let period = 1440.0 / tle.mean_motion_rev_day;
    let jd_epoch = tle.epoch_jd();

    println!();
    println!("  ISS DEMO  —  Simplified Secular SGP4 (J2 + B* drag)");
    println!("  TLE epoch: 2024-001.5 (2024 Jan 1, 12:00 UTC)");
    println!("  Note: NOT numerically validated against full SGP4 standard.");
    println!("        Accuracy ~1-5 km for LEO over short timeframes.");
    println!("  ================================================================");
    println!("   t (min)  |  Alt (km)  |   Lat (°)   |   Lon (°)   |  v (km/s)");
    println!("  ----------|------------|-------------|-------------|----------");

    let n = points.max(1);
    for i in 0..=n {
        let dt_min = period * (i as f64) / (n as f64);
        let sv = prop.propagate_minutes(dt_min)?;
        let jd = jd_epoch + dt_min / 1440.0;
        let (jd_i, jd_f) = jd_split(jd);
        let gmst = gmst_radians(jd_i, jd_f);
        let r_ecef = teme_to_ecef(sv.r, gmst);
        let (lat, lon, alt) = ecef_to_geodetic(r_ecef);
        let speed = sv.v.norm();
        println!("  {:>8.2}  |  {:>8.2}  |  {:>+9.4}  |  {:>+9.4}  |  {speed:>7.4}",
            dt_min, alt, lat, lon);
    }

    println!("  ================================================================");
    println!("  Orbital period: {period:.2} min  |  {} propagation points", n + 1);
    println!();
    Ok(())
}
