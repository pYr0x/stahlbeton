//! Rechenkern für Stahlbetonquerschnitte beliebiger Form: Biegung mit Normalkraft.
//!
//! [`Beam`] prüft eine Eingabe und bemisst alle Stationen. [`design_beam`] macht
//! dasselbe mit den flachen Ausgabepuffern des Kernprotokolls.

mod beam;
mod core;
mod input;
mod output;
mod report;
mod search;
mod section;

pub use crate::beam::{BarResult, Beam, Governing, Station, Status};
pub use crate::core::fiber::Plane;
pub use crate::input::Input;
pub use crate::output::{Output, design_beam};
