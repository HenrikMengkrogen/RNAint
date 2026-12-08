use std::f64::consts::PI;
use crate::types::{*};
use std::collections::HashSet;
use crate::Interactions::{*};


pub fn atomic_positional_uncertainty(b1: f64, b2: f64, c: f64) -> f64 {
    let formula = ((b1 + b2) / (8.0 * PI * PI)).sqrt();
    let result = formula.max(c); 
    //let result = c;
    //println!("Uncertainty: {}", result);

    // This is bypassed at the moment and every uncertainty is set to 0.4
    result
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


pub fn _build_orthogonal(residues : &Vec<Residue>) -> Option<Vec<(f64, f64, f64)>> {
    let mut vec : Vec<(f64, f64, f64)> = Vec::new();
    let purines = ["N9", "C8", "N7", "C5", "C6", "N1", "C2", "N3", "C4"];
    let pyrimidines = ["N1", "C2", "N3", "C4", "C5", "C6"];

    let mut coords : Vec<(Vec<(f64, f64, f64)>, Vec<(f64, f64, f64)>, Vec<(f64, f64, f64)>)> = Vec::new();
    let mut current_base = residues[0].base;


    for residue in residues{
        for atom  in residue.atoms.clone(){
            if residue.base == 'A' || residue.base == 'G'{
                

            }

        }
    }



    Some(vec)

}





type Vec3 = (f64, f64, f64);

fn add(a: Vec3, b: Vec3) -> Vec3 {
    (a.0 + b.0, a.1 + b.1, a.2 + b.2)
}

fn sub(a: Vec3, b: Vec3) -> Vec3 {
    (a.0 - b.0, a.1 - b.1, a.2 - b.2)
}

fn scale(v: Vec3, s: f64) -> Vec3 {
    (v.0 * s, v.1 * s, v.2 * s)
}

fn dot(a: Vec3, b: Vec3) -> f64 {
    a.0 * b.0 + a.1 * b.1 + a.2 * b.2
}

fn cross(a: Vec3, b: Vec3) -> Vec3 {
    (
        a.1 * b.2 - a.2 * b.1,
        a.2 * b.0 - a.0 * b.2,
        a.0 * b.1 - a.1 * b.0,
    )
}

fn normalize(v: Vec3) -> Option<Vec3> {
    let len = dot(v, v).sqrt();

    if !len.is_finite() || len < 1e-10 {
        return None;
    }

    Some(scale(v, 1.0 / len))
}

// Jacobi eigendecomposition of a symmetric 3x3 matrix.
// Eigenvectors are stored in columns.
fn eigenvectors(mut a: [[f64; 3]; 3]) -> ([[f64; 3]; 3], [f64; 3]) {
    let mut v = [
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ];

    for _ in 0..50 {
        let mut p = 0;
        let mut q = 1;

        if a[0][2].abs() > a[p][q].abs() {
            p = 0;
            q = 2;
        }

        if a[1][2].abs() > a[p][q].abs() {
            p = 1;
            q = 2;
        }

        if a[p][q].abs() < 1e-12 {
            break;
        }

        let tau = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);

        let t = if tau >= 0.0 {
            1.0 / (tau + (1.0 + tau * tau).sqrt())
        } else {
            -1.0 / (-tau + (1.0 + tau * tau).sqrt())
        };

        let c = 1.0 / (1.0 + t * t).sqrt();
        let s = t * c;

        let app = a[p][p];
        let aqq = a[q][q];
        let apq = a[p][q];

        a[p][p] = app - t * apq;
        a[q][q] = aqq + t * apq;
        a[p][q] = 0.0;
        a[q][p] = 0.0;

        for k in 0..3 {
            if k != p && k != q {
                let akp = a[k][p];
                let akq = a[k][q];

                a[k][p] = c * akp - s * akq;
                a[p][k] = a[k][p];

                a[k][q] = s * akp + c * akq;
                a[q][k] = a[k][q];
            }

            let vkp = v[k][p];
            let vkq = v[k][q];

            v[k][p] = c * vkp - s * vkq;
            v[k][q] = s * vkp + c * vkq;
        }
    }

    (v, [a[0][0], a[1][1], a[2][2]])
}

// Calculate the centroid and best-fit orthogonal frame.
fn calculate_frame(points: &[Vec3]) -> Option<Vec<Vec3>> {
    if points.len() < 3 {
        return None;
    }

    // 1. Calculate centroid.
    let mut origin = (0.0, 0.0, 0.0);

    for &p in points {
        if !p.0.is_finite() || !p.1.is_finite() || !p.2.is_finite() {
            return None;
        }

        origin = add(origin, p);
    }

    origin = scale(origin, 1.0 / points.len() as f64);

    // 2. Calculate covariance matrix.
    let mut cov: [[f64; 3]; 3] = [[0.0; 3]; 3];

    for &p in points {
        let d = sub(p, origin);
        let values = [d.0, d.1, d.2];

        for i in 0..3 {
            for j in 0..3 {
                cov[i][j] += values[i] * values[j];
            }
        }
    }

    // 3. Find principal directions.
    let (eigenvec, eigenval) = eigenvectors(cov);

    let mut order = [0usize, 1, 2];

    order.sort_by(|&i, &j| {
        eigenval[i]
            .partial_cmp(&eigenval[j])
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    // Smallest eigenvalue = plane normal.
    // Largest eigenvalue = principal direction in the plane.
    if eigenval[order[1]] < 1e-10 {
        return None;
    }

    let column = |i: usize| -> Vec3 {
        (
            eigenvec[0][i],
            eigenvec[1][i],
            eigenvec[2][i],
        )
    };

    let mut z = normalize(column(order[0]))?;
    let mut x = normalize(column(order[2]))?;

    // 4. Orient Z using the order of the input atoms.
    let normal_hint = cross(
        sub(points[1], points[0]),
        sub(points[2], points[0]),
    );

    if dot(z, normal_hint) < 0.0 {
        z = scale(z, -1.0);
    }

    // 5. Orient X using the first atom.
    let anchor = sub(points[0], origin);
    let projected = sub(anchor, scale(z, dot(anchor, z)));

    if let Some(oriented_x) = normalize(projected) {
        x = oriented_x;
    }

    if dot(x, anchor) < 0.0 {
        x = scale(x, -1.0);
    }

    // 6. Construct Y to guarantee orthogonality.
    let y = normalize(cross(z, x))?;

    Some(vec![origin, x, y, z])
}

// Build a local coordinate system for every residue.
pub fn build_orthogonal(mut residues: Vec<Residue>) -> Vec<Residue> {
    let purines = [
        "N9", "C8", "N7", "C5", "C6",
        "N1", "C2", "N3", "C4",
    ];

    let pyrimidines = [
        "N1", "C2", "N3", "C4", "C5", "C6",
    ];

    for residue in &mut residues {
        let atom_names: &[&str] = match residue.base {
            'A' | 'G' => &purines,
            'C' | 'U' => &pyrimidines,
            _ => {
                residue.base_vector = None;
                continue;
            }
        };

        // Extract base atom coordinates.
        let mut points: Vec<Vec3> = Vec::new();

        for &name in atom_names {
            if let Some((coords, _bfactor)) = residue.atoms.get(name) {
                points.push(*coords);
            }
        }

        // Calculate and store the local coordinate system.
        residue.base_vector = calculate_frame(&points);
    }

    residues
}

#[derive(Debug, Clone, Copy)]
pub struct BaseGeometry {
    pub plane_angle: f64,
    pub center_distance: f64,
    pub normal_distance: f64,
    pub lateral_distance: f64,
    pub dx: f64,
    pub dy: f64,
}

pub fn base_geometry(a: &Residue, b: &Residue) -> Option<BaseGeometry> {
    let va = a.base_vector.as_ref()?;
    let vb = b.base_vector.as_ref()?;

    if va.len() < 4 || vb.len() < 4 {
        return None;
    }

    let origin_a = va[0];
    let origin_b = vb[0];

    let x_a = va[1];
    let y_a = va[2];
    let z_a = va[3];

    let z_b = vb[3];

    let displacement = sub(origin_b, origin_a);

    let normal_dot = dot(z_a, z_b).abs().clamp(0.0, 1.0);

    let plane_angle = normal_dot.acos().to_degrees();

    let dx = dot(displacement, x_a);
    let dy = dot(displacement, y_a);
    let normal_distance = dot(displacement, z_a);

    let lateral_distance = (dx * dx + dy * dy).sqrt();

    let center_distance = dist(origin_a, origin_b);

    Some(BaseGeometry {
        plane_angle,
        center_distance,
        normal_distance,
        lateral_distance,
        dx,
        dy,
    })
}