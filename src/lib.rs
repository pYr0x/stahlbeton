//! Rechenkern für Stahlbetonquerschnitte beliebiger Form: Biegung mit Normalkraft,
//! Querkraft bei Rechteck und Plattenbalken mit einem Steg.
//!
//! [`Beam`] prüft eine Eingabe und bemisst alle Stationen. [`design_beam`] macht
//! dasselbe mit den flachen Ausgabepuffern des Kernprotokolls.

mod beam;
mod code;
mod core;
mod input;
mod output;
mod report;
mod search;
mod section;
mod shear;

pub use crate::beam::{BarResult, Beam, Governing, Station, Status};
pub use crate::code::ec2::CotSource;
pub use crate::core::fiber::Plane;
pub use crate::input::Input;
pub use crate::output::{Output, design_beam};
pub use crate::shear::{LeverSource, Shear, ShearCase, Stirrups};
