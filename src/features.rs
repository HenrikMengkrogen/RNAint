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

/// O3'(prev) bonded to P(cur), about 1.6 A; guards against chain breaks and numbering gaps.
fn linked(prev: &Residue, cur: &Residue) -> bool {
    match (prev.pos("O3'"), cur.pos("P")) {
        (Some(o3), Some(p)) => norm(sub(o3, p)) < 2.0,
        _ => false,
    }
}



fn backbone_torsions(prev: Option<&Residue>, cur: &Residue, next: Option<&Residue>) -> [Option<f64>; 6] {
    let o3_prev = prev.and_then(|r| r.pos("O3'"));
    let p       = cur.pos("P");
    let o5      = cur.pos("O5'");
    let c5      = cur.pos("C5'");
    let c4      = cur.pos("C4'");
    let c3      = cur.pos("C3'");
    let o3      = cur.pos("O3'");
    let p_next  = next.and_then(|r| r.pos("P"));
    let o5_next = next.and_then(|r| r.pos("O5'"));

    [
        t(o3_prev, p,  o5, c5),        // alpha
        t(p,  o5, c5, c4),             // beta
        t(o5, c5, c4, c3),             // gamma
        t(c5, c4, c3, o3),             // delta
        t(c4, c3, o3, p_next),         // epsilon
        t(c3, o3, p_next, o5_next),    // zeta
    ]
}

/// Glycosidic torsion: O4'-C1'-N9-C4 (purines) or O4'-C1'-N1-C2 (pyrimidines).
fn chi_angle(r: &Residue) -> Option<f64> {
    let (n, c) = if matches!(r.base, 'A' | 'G') { ("N9", "C4") } else { ("N1", "C2") };
    t(r.pos("O4'"), r.pos("C1'"), r.pos(n), r.pos(c))
}

fn local_frame(r: &Residue) -> Option<[V3; 3]> {
    let c1 = r.pos("C1'")?;
    let c4 = r.pos("C4'")?;
    let n = r.pos(if matches!(r.base, 'A' | 'G') { "N9" } else { "N1" })?;

    let e1 = normalize(sub(n, c1));
    let v2 = sub(c4, c1);
    let e2 = normalize(sub(v2, scale(e1, dot(e1, v2))));
    let e3 = cross(e1, e2);
    Some([e1, e2, e3])
}

pub fn to_local(frame: &[V3; 3], v: V3) -> V3 {
    (dot(frame[0], v), dot(frame[1], v), dot(frame[2], v))
}

/// One entry per residue, in the same order as `residues`.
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

