use std::collections::HashMap;
use crate::types::*;
use crate::utils::*; // atomic_positional_uncertainty

type P = (f64, f64, f64);





pub fn parse_residues(lines: &[String]) -> Vec<Residue> {
    let mut out: Vec<Residue> = Vec::new();
    let mut cur: Option<(char, i32, char)> = None; 

    for line in lines {
        if !line.starts_with("ATOM") || line.len() < 54 {
            continue;
        }
        let bytes = line.as_bytes();
        let altloc = bytes[16] as char;
        if altloc != ' ' && altloc != 'A' {
            continue; 
        }

        let atom = line[12..16].trim();
        let resname = line[17..20].trim();
        let chain = bytes[21] as char;
        let icode = bytes[26] as char;
        let Ok(index) = line[22..26].trim().parse::<i32>() else { continue };
        let num = |r: std::ops::Range<usize>| line[r].trim().parse::<f64>().ok();
        let (Some(x), Some(y), Some(z)) = (num(30..38), num(38..46), num(46..54)) else {
            continue;
        };
        let bfac = line.get(60..66).and_then(|s| s.trim().parse::<f64>().ok());

        let key = (chain, index, icode);
        if cur != Some(key) {
            cur = Some(key);
            let base = match resname {
                "A" => 'A', "C" => 'C', "G" => 'G', "U" => 'U',
                _ => '?',
            };
            out.push(Residue { chain, index, base, atoms: HashMap::new() });
        }
        out.last_mut().unwrap().atoms.insert(atom.to_string(), ((x, y, z), bfac));
    }

    out.retain(|r| r.base != '?');
    out
}



pub fn dist(p: P, q: P) -> f64 {
    ((p.0 - q.0).powi(2) + (p.1 - q.1).powi(2) + (p.2 - q.2).powi(2)).sqrt()
}
fn sub(a: P, b: P) -> P { (a.0 - b.0, a.1 - b.1, a.2 - b.2) }
fn dot(a: P, b: P) -> f64 { a.0 * b.0 + a.1 * b.1 + a.2 * b.2 }
fn cross(a: P, b: P) -> P {
    (a.1 * b.2 - a.2 * b.1, a.2 * b.0 - a.0 * b.2, a.0 * b.1 - a.1 * b.0)
}

fn dihedral(p0: P, p1: P, p2: P, p3: P) -> f64 {
    let b0 = sub(p1, p0);
    let b1 = sub(p2, p1);
    let b2 = sub(p3, p2);
    let n1 = cross(b0, b1);
    let n2 = cross(b1, b2);
    let n = dot(b1, b1).sqrt();
    let b1_hat = (b1.0 / n, b1.1 / n, b1.2 / n);
    let m1 = cross(n1, b1_hat);
    dot(m1, n2).atan2(dot(n1, n2)).to_degrees()
}

impl Residue {
    pub fn pos(&self, name: &str) -> Option<P> {
        self.atoms.get(name).map(|(p, _)| *p)
    }
    fn glycosidic_n(&self) -> Option<P> {
        self.pos(if matches!(self.base, 'A' | 'G') { "N9" } else { "N1" })
    }
}


fn orientation(a: &Residue, b: &Residue) -> Option<(Orientation, f64)> {
    let angle = dihedral(a.pos("C1'")?, a.glycosidic_n()?, b.glycosidic_n()?, b.pos("C1'")?).abs();
    Some((if angle < 90.0 { Orientation::Cis } else { Orientation::Trans }, angle))
}



fn match_rule(
    rule: &'static Rule,
    a: &Residue,
    b: &Residue,
    k: f64,
    min_tol: f64,
    c: f64,
) -> Option<Interaction> {
    
    let (o, angle) = orientation(a, b)?;
    if o != rule.orient {
        return None;
    }

    let mut distances = Vec::with_capacity(rule.bonds.len());
    let mut score = 0.0;

    for &(name_a, name_b, ideal) in rule.bonds {
        let (pa, ba) = a.atoms.get(name_a)?;
        let (pb, bb) = b.atoms.get(name_b)?;
        let d = dist(*pa, *pb);

        let sigma = match (ba, bb) {
            (Some(b1), Some(b2)) => atomic_positional_uncertainty(*b1, *b2, c),
            _ => 0.0,
        };
        let tol = if sigma.is_finite() { (k * sigma).max(min_tol) } else { min_tol };

        let dev = (d - ideal).abs();
        if dev > tol {
            return None; 
        }
        score += dev / tol;
        distances.push(d);
    }

    Some(Interaction {
        a: a.id(),
        b: b.id(),
        rule,
        distances,
        angle,
        score: score / rule.bonds.len() as f64,
    })}

pub fn find_interactions(residues: &[Residue], k: f64, min_tol: f64, c: f64) -> Vec<Interaction> {
    const C1P_CUTOFF: f64 = 14.0; 

    let mut found = Vec::new();

    for (i, a) in residues.iter().enumerate() {
        let Some(ca) = a.pos("C1'") else { continue };
        for (j, b) in residues.iter().enumerate() {
            if i == j { continue; }
            let Some(cb) = b.pos("C1'") else { continue };
            if dist(ca, cb) > C1P_CUTOFF { continue; }

            for rule in RULES {
                if rule.base_a != a.base || rule.base_b != b.base { continue; }
                
                if rule.base_a == rule.base_b && rule.edge_a == rule.edge_b && i > j {
                    continue;
                }
                if let Some(hit) = match_rule(rule, a, b, k, min_tol, c) {
                    found.push(hit);
                }
            }
        }
    }
    found
}


pub fn best_per_pair(mut hits: Vec<Interaction>) -> Vec<Interaction> {
    hits.sort_by(|x, y| x.score.partial_cmp(&y.score).unwrap());
    let mut seen = std::collections::HashSet::new();
    hits.retain(|h| {
        let key = if h.a <= h.b { (h.a, h.b) } else { (h.b, h.a) };
        seen.insert(key)
    });
    hits
}






pub struct Node {
    pub id: ResId,
    pub c1p: Option<(f64, f64, f64)>, // 3D position, handy for a spatial layout
}

pub struct Network {
    pub nodes: Vec<Node>,
    pub edges: Vec<Interaction>,
}

pub fn build_network(residues: &[Residue], edges: Vec<Interaction>) -> Network {
    let nodes = residues
        .iter()
        .map(|r| Node { id: r.id(), c1p: r.pos("C1'") })
        .collect();
    Network { nodes, edges }
}

pub fn classify_interactions(lines: &[String], c:f64) -> Network {
    let residues = parse_residues(lines);
    let hits = best_per_pair(find_interactions(&residues, 2.0, 0.3, c));
    build_network(&residues, hits)
}