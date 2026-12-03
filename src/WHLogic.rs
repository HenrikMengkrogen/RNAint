
// Everything needed to identify any Watson-Hogsteen interactions


use ndarray::{Array2, ArrayView2, Axis, concatenate, s};
use crate::types::{*};


const WIGGLE_ROOM : f64 = 0.9;



fn make_interface(
    residue: &str,
    index: i32,
    atom_1: Vec<(f64, f64, f64)>,
    atom_2: Vec<(f64, f64, f64)>,
    atom_3: Vec<(f64, f64, f64)>,
    c1p: Option<(f64, f64, f64)>,
    gly_n: Option<(f64, f64, f64)>,
) -> WHInterface {
    WHInterface {
        residue: residue.to_string(),
        index,
        atom_1,
        atom_2,
        atom_3: if atom_3.is_empty() { None } else { Some(atom_3) },
        c1p,
        gly_n,
    }
}

pub fn wh_interactions(lines: &[String]) {
    let Some(interfaces) = identify_wh_interfaces(lines) else {   // was identify_wc_interfaces
        eprintln!("No nucleotides found by identify_wh_interfaces");
        return;
    };

    let pairs = pair_filtering(&interfaces);

    let au_bounds = uncertainty_calc(&[2.95, 2.90]);  // A N7-U N3, A N6-U O4
    let gc_bounds = uncertainty_calc(&[2.85, 2.85]);  // G N7-C N3, G O6-C N4

    let mut found = Vec::new();
    found.extend(find_pairs(&pairs.au, &au_bounds).into_iter().map(|p| ("A(H)-U(WC)", p)));
    found.extend(find_pairs(&pairs.gc, &gc_bounds).into_iter().map(|p| ("G(H)-C(WC)", p)));

    for (kind, p) in &found {
        let a = interfaces.iter().find(|i| i.index == p.index_a);
        let b = interfaces.iter().find(|i| i.index == p.index_b);

        let label = match (a, b) {
            (Some(a), Some(b)) => match orientation(a, b) {
                Some((o, angle)) => format!("{o:?} ({angle:.0}°)"),
                None => "unknown".to_string(),
            },
            _ => "unknown".to_string(),
        };

        println!("{kind}: {} - {}  {}  {:.2?}", p.index_a, p.index_b, label, p.distances);
    }
}



fn uncertainty_calc(bond_lens: &[f64]) -> Vec<(f64, f64)> {
    bond_lens
        .iter()
        .map(|&len| (len - WIGGLE_ROOM, len + WIGGLE_ROOM))
        .collect()
}

fn identify_wh_interfaces(lines: &[String]) -> Option<Vec<WHInterface>> {
    let mut res: Vec<WHInterface> = Vec::new();

    
    let adenine  = ["N7", "N6"];
    let guanine  = ["N7", "O6"];
    
    let uracil   = ["N3", "O4"];
    let cytosine = ["N3", "N4"];
    let allowed_nucleotides = ["A", "U", "G", "C"];

    let mut current_index: Option<i32> = None;
    let mut current_residue = String::new();
    let mut atom_1: Vec<(f64, f64, f64)> = Vec::new();
    let mut atom_2: Vec<(f64, f64, f64)> = Vec::new();
    let mut atom_3: Vec<(f64, f64, f64)> = Vec::new();
    let mut c1p: Option<(f64, f64, f64)> = None;
    let mut gly_n: Option<(f64, f64, f64)> = None;

    for line in lines {
        if !line.starts_with("ATOM") {
            continue;
        }

        let atom = line[12..16].trim();
        let residue = line[17..20].trim();
        let index: i32 = line[22..26].trim().parse().unwrap();
        let x: f64 = line[30..38].trim().parse().unwrap();
        let y: f64 = line[38..46].trim().parse().unwrap();
        let z: f64 = line[46..54].trim().parse().unwrap();

        if current_index != Some(index) {
            if let Some(prev) = current_index {
                if allowed_nucleotides.contains(&current_residue.as_str()) {
                    res.push(make_interface(
                        &current_residue,
                        prev,
                        std::mem::take(&mut atom_1),
                        std::mem::take(&mut atom_2),
                        std::mem::take(&mut atom_3),
                        c1p.take(),     // take() returns the value and leaves None behind
                        gly_n.take(),
                    ));
                } else {
                    atom_1.clear();
                    atom_2.clear();
                    atom_3.clear();
                    c1p = None;
                    gly_n = None;
                }
            }
            current_index = Some(index);
            current_residue = residue.to_string();
        }

        
        if atom == "C1'" {
            c1p = Some((x, y, z));
        }
        let gly_name = if residue == "A" || residue == "G" { "N9" } else { "N1" };
        if atom == gly_name {
            gly_n = Some((x, y, z));
        }

        
        match residue {
            "A" => {
                if atom == adenine[0] { atom_1.push((x, y, z)); }        // N7
                else if atom == adenine[1] { atom_2.push((x, y, z)); }   // N6
            }
            "G" => {
                if atom == guanine[0] { atom_1.push((x, y, z)); }        // N7
                else if atom == guanine[1] { atom_2.push((x, y, z)); }   // O6
            }
            "U" => {
                if atom == uracil[0] { atom_1.push((x, y, z)); }         // N3
                else if atom == uracil[1] { atom_2.push((x, y, z)); }    // O4
            }
            "C" => {
                if atom == cytosine[0] { atom_1.push((x, y, z)); }       // N3
                else if atom == cytosine[1] { atom_2.push((x, y, z)); }  // N4
            }
            _ => {}
        }
    }

    // flush the last residue
    if let Some(last) = current_index {
        if allowed_nucleotides.contains(&current_residue.as_str()) {
            res.push(make_interface(
                &current_residue, last, atom_1, atom_2, atom_3, c1p, gly_n,
            ));
        }
    }

    if res.is_empty() { None } else { Some(res) }
}

pub fn pair_filtering(structure: &[WHInterface]) -> AllWHPairs {
    let mut adenines = Vec::new();
    let mut cytosines = Vec::new();
    let mut guanines = Vec::new();
    let mut uracils = Vec::new();

    for interface in structure {
        match interface.residue.as_str() {
            "A" => adenines.push(interface),
            "C" => cytosines.push(interface),
            "G" => guanines.push(interface),
            "U" => uracils.push(interface),
            _ => {}
        }
    }

    AllWHPairs {
    
    au: pair_distances(&adenines, &uracils, &[(0, 0), (1, 1)]),
    
    gc: pair_distances(&guanines, &cytosines, &[(0, 0), (1, 1)]),
}
}

fn pair_distances(
    a: &[&WHInterface],
    b: &[&WHInterface],
    slot_map: &[(usize, usize)], 
) -> PairDistances {
    
    let a: Vec<&WHInterface> = a
        .iter()
        .copied()
        .filter(|i| slot_map.iter().all(|&(sa, _)| atom(i, sa).is_some()))
        .collect();
    let b: Vec<&WHInterface> = b
        .iter()
        .copied()
        .filter(|i| slot_map.iter().all(|&(_, sb)| atom(i, sb).is_some()))
        .collect();

    let index_a = a.iter().map(|i| i.index).collect();
    let index_b = b.iter().map(|i| i.index).collect();

    if a.is_empty() || b.is_empty() {
        return PairDistances { index_a, index_b, dists: Vec::new() };
    }

    let dists = slot_map
        .iter()
        .map(|&(sa, sb)| pairwise_distance_3d(&slot_array(&a, sa), &slot_array(&b, sb)))
        .collect();

    PairDistances { index_a, index_b, dists }
}

fn pairwise_distance_3d(points_a: &Array2<f64>, points_b: &Array2<f64>) -> Array2<f64> {
    let norm_a = points_a.mapv(|x| x.powi(2)).sum_axis(Axis(1)).insert_axis(Axis(1));
    let norm_b = points_b.mapv(|x| x.powi(2)).sum_axis(Axis(1)).insert_axis(Axis(0));
    let dot_product = points_a.dot(&points_b.t()) * -2.0;

    let mut dist_sq = dot_product + &norm_a + &norm_b;
    dist_sq.mapv_inplace(|x| x.max(0.0).sqrt());
    dist_sq
}









fn atom(iface: &WHInterface, slot: usize) -> Option<(f64, f64, f64)> {
    match slot {
        0 => iface.atom_1.first().copied(),
        1 => iface.atom_2.first().copied(),
        2 => iface.atom_3.as_ref()?.first().copied(),
        _ => None,
    }
}





fn slot_array(group: &[&WHInterface], slot: usize) -> Array2<f64> {
    let flat: Vec<f64> = group
        .iter()
        .flat_map(|i| {
            let (x, y, z) = atom(i, slot).unwrap(); 
            [x, y, z]
        })
        .collect();
    Array2::from_shape_vec((group.len(), 3), flat).unwrap()
}








pub fn find_pairs(pd: &PairDistances, bounds: &[(f64, f64)]) -> Vec<BasePair> {
    let Some(first) = pd.dists.first() else { return Vec::new(); };
    let (n_a, n_b) = first.dim();

    let mut pairs = Vec::new();
    for i in 0..n_a {
        for j in 0..n_b {
            let distances: Vec<f64> = pd.dists.iter().map(|m| m[[i, j]]).collect();
            let ok = distances
                .iter()
                .zip(bounds)
                .all(|(&d, &(lo, hi))| d >= lo && d <= hi);
            if ok {
                pairs.push(BasePair { index_a: pd.index_a[i], index_b: pd.index_b[j], distances });
            }
        }
    }
    pairs
}

pub fn orientation(a: &WHInterface, b: &WHInterface) -> Option<(Orientation, f64)> {
    let (c1a, na) = (a.c1p?, a.gly_n?);
    let (c1b, nb) = (b.c1p?, b.gly_n?);
    let angle = dihedral(c1a, na, nb, c1b).abs();
    let o = if angle < 90.0 { Orientation::Cis } else { Orientation::Trans };
    Some((o, angle))
}


fn sub(a: (f64,f64,f64), b: (f64,f64,f64)) -> (f64,f64,f64) { (a.0-b.0, a.1-b.1, a.2-b.2) }
fn dot(a: (f64,f64,f64), b: (f64,f64,f64)) -> f64 { a.0*b.0 + a.1*b.1 + a.2*b.2 }
fn cross(a: (f64,f64,f64), b: (f64,f64,f64)) -> (f64,f64,f64) {
    (a.1*b.2 - a.2*b.1, a.2*b.0 - a.0*b.2, a.0*b.1 - a.1*b.0)
}


fn dihedral(p0: (f64,f64,f64), p1: (f64,f64,f64), p2: (f64,f64,f64), p3: (f64,f64,f64)) -> f64 {
    let b0 = sub(p1, p0);   
    let b1 = sub(p2, p1);
    let b2 = sub(p3, p2);
    let n1 = cross(b0, b1);
    let n2 = cross(b1, b2);
    let b1_norm = dot(b1, b1).sqrt();
    let b1_hat = (b1.0 / b1_norm, b1.1 / b1_norm, b1.2 / b1_norm);
    let m1 = cross(n1, b1_hat);
    let x = dot(n1, n2);
    let y = dot(m1, n2);
    y.atan2(x).to_degrees()   
}



