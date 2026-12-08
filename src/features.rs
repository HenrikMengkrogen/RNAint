use crate::types::{Glyco, Residue};
use crate::utils::*;
use crate::Interactions::torsion;



pub struct NucFeatures {
    pub chi: Option<f64>,
    pub delta: Option<f64>,
}

fn t(a: Option<V3>, b: Option<V3>, c: Option<V3>, d: Option<V3>) -> Option<f64> {
    Some(torsion(a?, b?, c?, d?))
}



pub fn compute_features(residues: &[Residue]) -> Vec<NucFeatures> {
    residues.iter().map(|r| {
        let (n, c) = if matches!(r.base, 'A' | 'G') { ("N9", "C4") } else { ("N1", "C2") };
        NucFeatures {
            chi:   t(r.pos("O4'"), r.pos("C1'"), r.pos(n), r.pos(c)),
            delta: t(r.pos("C5'"), r.pos("C4'"), r.pos("C3'"), r.pos("O3'")),
        }
    }).collect()
}

// ---------- chi as a pair-rule constraint ----------

const CHI_TOL: f64 = 40.0; // degrees beyond the allowed window before a rule is rejected

/// None = reject the rule; Some(x) = penalty in [0, 1], where 0 is best.
pub fn chi_penalty(chi: Option<f64>, want: Glyco) -> Option<f64> {
    let Some(x) = chi else { return Some(0.5) };   // unknown: neutral, not a veto
    let (center, half) = match want {
        Glyco::Anti => (-150.0, 60.0),
        Glyco::Syn  => (60.0, 50.0),
    };
    
    let dev = (angle_diff(x, center) - half).max(0.0);
    if dev > CHI_TOL { None } else { Some(dev / CHI_TOL) }
}

pub type V3 = (f64, f64, f64);

pub fn sub(a: V3, b: V3) -> V3 { (a.0 - b.0, a.1 - b.1, a.2 - b.2) }
pub fn dot(a: V3, b: V3) -> f64 { a.0 * b.0 + a.1 * b.1 + a.2 * b.2 }
pub fn cross(a: V3, b: V3) -> V3 {
    (a.1 * b.2 - a.2 * b.1, a.2 * b.0 - a.0 * b.2, a.0 * b.1 - a.1 * b.0)
}
pub fn scale(a: V3, s: f64) -> V3 { (a.0 * s, a.1 * s, a.2 * s) }
pub fn norm(a: V3) -> f64 { dot(a, a).sqrt() }
pub fn normalize(a: V3) -> V3 { scale(a, 1.0 / norm(a)) }

