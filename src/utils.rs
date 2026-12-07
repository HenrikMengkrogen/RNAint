use std::f64::consts::PI;
use crate::types::{*};
use std::collections::HashSet;


pub fn atomic_positional_uncertainty(b1: f64, b2: f64, c: f64) -> f64 {
    
    (((b1 + b2) / (8.0 * PI * PI)).sqrt()) + c
}



pub fn _find_pairs(pd: &PairDistances, ideal: &[f64], k: f64, min_tol: f64) -> Vec<BasePair> {
    let Some(first) = pd.dists.first() else { return Vec::new(); };
    assert_eq!(ideal.len(), pd.dists.len(), "one ideal length per atom-pair slot");
    let (n_a, n_b) = first.dim();

    let mut pairs = Vec::new();
    for i in 0..n_a {
        for j in 0..n_b {
            let distances: Vec<f64> = pd.dists.iter().map(|m| m[[i, j]]).collect();

            let ok = distances.iter().enumerate().all(|(s, &d)| {
                let sigma = pd.sigmas[s][[i, j]];
                let tol = if sigma.is_nan() { min_tol } else { (k * sigma).max(min_tol) };
                (d - ideal[s]).abs() <= tol
            });

            if ok {
                pairs.push(BasePair { index_a: pd.index_a[i], index_b: pd.index_b[j], distances });
            }
        }
    }
    pairs
}


pub fn angle_diff(a: f64, b: f64) -> f64 {
    let d = (a - b).rem_euclid(360.0);
    if d > 180.0 { 360.0 - d } else { d }
}
