//! Mechanik und Numerik ohne Normbegriffe: Kurven, Fasern, Minimumsuche.

pub mod fiber;
pub mod law;
pub mod line;
pub mod qp;

#[cfg(test)]
mod tests {
    /// `core` rechnet Mechanik. Alles Normabhängige kommt als Zahl von außen.
    #[test]
    fn enthaelt_keine_normbegriffe() {
        let files = [
            include_str!("fiber.rs"),
            include_str!("law.rs"),
            include_str!("line.rs"),
            include_str!("qp.rs"),
        ];
        for word in ["eurocode", "en 1992", "ec2", "fcd", "fyd", "fck", "fyk", "gamma", "alpha_cc", "xi_lim"] {
            assert!(files.iter().all(|text| !text.to_lowercase().contains(word)), "„{word}“ gehört nicht in core");
        }
    }
}
