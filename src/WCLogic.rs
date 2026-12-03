
// Everything needed to identify any Watson-Crick interaction


use ndarray::{Array2, ArrayView2, Axis, concatenate, s};
use crate::types::{*};


const WIGGLE_ROOM : f64 = 0.76;



fn make_interface(
    residue: &str,
    index: i32,
    atom_1: Vec<(f64, f64, f64)>,
    atom_2: Vec<(f64, f64, f64)>,
    atom_3: Vec<(f64, f64, f64)>,
    c1p: Option<(f64, f64, f64)>,
    gly_n: Option<(f64, f64, f64)>,
) -> WCInterface {
    WCInterface {
        residue: residue.to_string(),
        index,
        atom_1,
        atom_2,
        atom_3: if atom_3.is_empty() { None } else { Some(atom_3) },
        c1p,
        gly_n,
    }
}

pub fn wc_interactions(lines : &[String]){
    let Some(interfacesWC) = identify_wc_interfaces(&lines) else {
        eprintln!("No nucleotides found by identify_wc_interfaces");
        return;
    };

    let pairs = pair_filtering(&interfacesWC);
    
    let au_bounds = uncertainty_calc(&[2.95, 2.85]);        // N1-N3, N6-O4
    let gc_bounds = uncertainty_calc(&[2.95, 2.90, 2.75]);  // N2-O2, N1-N3, O6-N4
    let gu_bounds = uncertainty_calc(&[2.85, 2.85]);        // G N1-U O2, G O6-U N3
   

    let mut found = Vec::new();
    found.extend(find_pairs(&pairs.au, &au_bounds).into_iter().map(|p| ("A-U", p)));
    found.extend(find_pairs(&pairs.gc, &gc_bounds).into_iter().map(|p| ("G-C", p)));
    found.extend(find_pairs(&pairs.gu, &gu_bounds).into_iter().map(|p| ("G-U", p)));


    for (kind, p) in &found {
        let a = interfacesWC.iter().find(|i| i.index == p.index_a);
        let b = interfacesWC.iter().find(|i| i.index == p.index_b);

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

fn identify_wc_interfaces(lines: &[String]) -> Option<Vec<WCInterface>> {
    let mut res: Vec<WCInterface> = Vec::new();

    let adenine = ["N1", "N6"];
    let uracil = ["N3", "O4", "O2"];
    let guanine = ["N2", "N1", "O6"];
    let cytosine = ["O2", "N3", "N4"];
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

        // sugar anchor atoms
        if atom == "C1'" {
            c1p = Some((x, y, z));
        }
        let gly_name = if residue == "A" || residue == "G" { "N9" } else { "N1" };
        if atom == gly_name {
            gly_n = Some((x, y, z));
        }

        // Watson-Crick edge atoms
        match residue {
            "A" => {
                if atom == adenine[0] { atom_1.push((x, y, z)); }
                else if atom == adenine[1] { atom_2.push((x, y, z)); }
            }
            "C" => {
                if atom == cytosine[0] { atom_1.push((x, y, z)); }
                else if atom == cytosine[1] { atom_2.push((x, y, z)); }
                else if atom == cytosine[2] { atom_3.push((x, y, z)); }
            }
            "G" => {
                if atom == guanine[0] { atom_1.push((x, y, z)); }
                else if atom == guanine[1] { atom_2.push((x, y, z)); }
                else if atom == guanine[2] { atom_3.push((x, y, z)); }
            }
            "U" => {
                if atom == uracil[0] { atom_1.push((x, y, z)); }
                else if atom == uracil[1] { atom_2.push((x, y, z)); }
                else if atom == uracil[2] { atom_3.push((x, y, z)); }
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

pub fn pair_filtering(structure: &[WCInterface]) -> AllPairs {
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

    AllPairs {
        
        au: pair_distances(&adenines, &uracils, &[(0, 0), (1, 1)]),
        
        gc: pair_distances(&guanines, &cytosines, &[(0, 0), (1, 1), (2, 2)]),
        
        gu: pair_distances(&guanines, &uracils, &[(1, 2), (2, 0)]),
    }
}

fn pair_distances(
    a: &[&WCInterface],
    b: &[&WCInterface],
    slot_map: &[(usize, usize)], 
) -> PairDistances {
    
    let a: Vec<&WCInterface> = a
        .iter()
        .copied()
        .filter(|i| slot_map.iter().all(|&(sa, _)| atom(i, sa).is_some()))
        .collect();
    let b: Vec<&WCInterface> = b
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









fn atom(iface: &WCInterface, slot: usize) -> Option<(f64, f64, f64)> {
    match slot {
        0 => iface.atom_1.first().copied(),
        1 => iface.atom_2.first().copied(),
        2 => iface.atom_3.as_ref()?.first().copied(),
        _ => None,
    }
}





fn slot_array(group: &[&WCInterface], slot: usize) -> Array2<f64> {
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

pub fn orientation(a: &WCInterface, b: &WCInterface) -> Option<(Orientation, f64)> {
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





// ----------------UNUSED FUNCTIONS----------------

impl AtomDistances {
    
    pub fn _between(&self, a: usize, b: usize) -> ndarray::ArrayView2<'_, f64> {
        let (oa, ob) = (self.offsets[a], self.offsets[b]);
        self.dist
            .slice(s![oa..oa + self.counts[a], ob..ob + self.counts[b]])
    }
}


fn _complete(iface: &WCInterface, n_slots: usize) -> bool {
    (0..n_slots).all(|s| atom(iface, s).is_some())
}

fn _interface_coords(iface: &WCInterface) -> Option<Array2<f64>> {
    let mut pts: Vec<(f64, f64, f64)> = Vec::new();

    pts.push(*iface.atom_1.first()?);   
    pts.push(*iface.atom_2.first()?);
    if let Some(&p) = iface.atom_3.as_ref().and_then(|v| v.first()) {
        pts.push(p);                    
    }

    let flat: Vec<f64> = pts.iter().flat_map(|&(x, y, z)| [x, y, z]).collect();
    Array2::from_shape_vec((pts.len(), 3), flat).ok()
}

pub fn _build_distance_matrix(interfaces: &[WCInterface]) -> Option<AtomDistances> {
    let mut blocks: Vec<Array2<f64>> = Vec::new();
    let mut residues = Vec::new();
    let mut offsets = Vec::new();
    let mut counts = Vec::new();
    let mut total = 0;

    for iface in interfaces {
        // Collect this residue's 2-3 atoms as (x, y, z) rows.
        let mut pts: Vec<(f64, f64, f64)> = Vec::with_capacity(3);

        let (Some(&p1), Some(&p2)) = (iface.atom_1.first(), iface.atom_2.first()) else {
            continue; // residue is missing an atom, skip it
        };
        pts.push(p1);
        pts.push(p2);
        if let Some(&p3) = iface.atom_3.as_ref().and_then(|v| v.first()) {
            pts.push(p3);
        }

        let flat: Vec<f64> = pts.iter().flat_map(|&(x, y, z)| [x, y, z]).collect();
        let Ok(block) = Array2::from_shape_vec((pts.len(), 3), flat) else {
            continue;
        };

        offsets.push(total);
        counts.push(block.nrows());
        total += block.nrows();
        residues.push((iface.index, iface.residue.clone()));
        blocks.push(block);
    }

    if blocks.is_empty() {
        return None;
    }

    
    let views: Vec<ArrayView2<f64>> = blocks.iter().map(|b| b.view()).collect();
    let all = concatenate(Axis(0), &views).ok()?;

    let dist = pairwise_distance_3d(&all, &all);

    Some(AtomDistances { dist, residues, offsets, counts })
}

pub fn eucledian_distance(point1: (f64, f64, f64), point2: (f64, f64, f64)) -> f64 {
    let dx = point1.0 - point2.0;
    let dy = point1.1 - point2.1;
    let dz = point1.2 - point2.2;
    (dx * dx + dy * dy + dz * dz).sqrt()
    
}

pub fn _wc_distance(
    nuc_1: &WCInterface,
    nuc_2: &WCInterface,
) -> Option<(f64, f64, Option<f64>)> {
    
    let d1 = eucledian_distance(*nuc_1.atom_1.first()?, *nuc_2.atom_1.first()?);
    let d2 = eucledian_distance(*nuc_1.atom_2.first()?, *nuc_2.atom_2.first()?);

    
    let d3 = match (&nuc_1.atom_3, &nuc_2.atom_3) {
        (Some(a), Some(b)) => match (a.first(), b.first()) {
            (Some(&p), Some(&q)) => Some(eucledian_distance(p, q)),
            _ => None,
        },
        _ => None,
    };

    Some((d1, d2, d3))
}