//! # tle_propagator
//!
//! A from-scratch Rust implementation of TLE parsing and SGP4 orbital propagation.
//!
//! ## Quick start
//!
//! ```rust
//! use tle_propagator::{Tle, Propagator};
//!
//! let iss = Tle::parse(
//!     "1 25544U 98067A   24001.50000000  .00006393  00000-0  11839-3 0  9998\n\
//!      2 25544  51.6421 283.3014 0001200  71.3516 329.6482 15.49557865 42856"
//! ).unwrap();
//!
//! let prop = Propagator::new(&iss).unwrap();
//! // Propagate 60 minutes after epoch
//! let state = prop.propagate_minutes(60.0).unwrap();
//! println!("Position (TEME, km): {:?}", state.r);
//! println!("Velocity (TEME, km/s): {:?}", state.v);
//! ```

pub mod sgp4;
pub mod tle;
pub mod transforms;

pub use sgp4::{Propagator, StateVector};
pub use tle::Tle;
pub use transforms::{ecef_to_geodetic, gmst_radians, jd_split, teme_to_ecef, teme_to_ecef_rv, EARTH_RADIUS_KM};
