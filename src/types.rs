use ndarray::{Array2, ArrayView2, Axis, concatenate, s};
use std::collections::HashMap;



pub const RULES: &[Rule] = &[
    // cWW
    Rule { base_a: 'A', edge_a: Edge::W, base_b: 'U', edge_b: Edge::W, orient: Orientation::Cis,
           bonds: &[("N1","N3",2.95), ("N6","O4",2.85)] },
    Rule { base_a: 'G', edge_a: Edge::W, base_b: 'C', edge_b: Edge::W, orient: Orientation::Cis,
           bonds: &[("N1","N3",2.90), ("N2","O2",2.95), ("O6","N4",2.75)] },
    Rule { base_a: 'G', edge_a: Edge::W, base_b: 'U', edge_b: Edge::W, orient: Orientation::Cis,
           bonds: &[("N1","O2",2.85), ("O6","N3",2.85)] },
           
    // Hoogsteen (A on its H edge, U on its W edge)
    Rule { base_a: 'A', edge_a: Edge::H, base_b: 'U', edge_b: Edge::W, orient: Orientation::Cis,
           bonds: &[("N7","N3",2.95), ("N6","O4",2.90)] },
    // TBD Needs to be filled out
];


#[derive(Debug)]
#[derive(Clone)]
pub struct WCInterface {
    pub residue : String,
    pub index : i32,
    pub atom_1: Vec<(f64, f64, f64)>,
    pub atom_2: Vec<(f64, f64, f64)>,
    pub atom_3: Option<Vec<(f64, f64, f64)>>,
    pub c1p: Option<(f64, f64, f64)>,    // atom name "C1'"
    pub gly_n: Option<(f64, f64, f64)>,  // N9 for A/G, N1 for C/U
    pub b: [Option<f64>; 3],   // B-factor of the atom in slot 0, 1, 2
}

#[derive(Debug)]
#[derive(Clone)]
pub struct WHInterface {
    pub residue : String,
    pub index : i32,
    pub atom_1: Vec<(f64, f64, f64)>,
    pub atom_2: Vec<(f64, f64, f64)>,
    pub atom_3: Option<Vec<(f64, f64, f64)>>,
    pub c1p: Option<(f64, f64, f64)>,    // atom name "C1'"
    pub gly_n: Option<(f64, f64, f64)>,  // N9 for A/G, N1 for C/U
    pub b: [Option<f64>; 3],   // B-factor of the atom in slot 0, 1, 2

}


#[derive(Debug)]
#[derive(Clone)]
pub struct WCDistance {
    index_1 : i32,
    res_1 : String,
    index_2 : i32,
    res_2 : String,
    dist : f64,
}

#[derive(Debug)]
pub struct BasePair {
    pub index_a: i32,        // PDB residue number of the first base
    pub index_b: i32,        // PDB residue number of the second base
    pub distances: Vec<f64>, // one distance per atom pair, in slot order
}

pub struct AllPairs {
    pub au: PairDistances,
    pub gc: PairDistances,
    pub gu: PairDistances,
}

pub struct AllWHPairs {
    pub au: PairDistances,
    pub gc: PairDistances,
}

pub struct AtomDistances {
    pub dist: Array2<f64>,          // (N, N) distances between all interface atoms
    pub residues: Vec<(i32, String)>, // (index, name) of each included residue
    pub offsets: Vec<usize>,        // first row/col of each residue in `dist`
    pub counts: Vec<usize>,         // number of atoms (2 or 3) of each residue
}

pub struct PairDistances {
    pub index_a: Vec<i32>,        // PDB residue numbers for the rows
    pub index_b: Vec<i32>,        // PDB residue numbers for the columns
    pub dists: Vec<Array2<f64>>,  // one (n_a, n_b) matrix per atom slot
    pub sigmas: Vec<Array2<f64>>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Orientation { Cis, Trans }

impl std::fmt::Display for Orientation {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match self {
            Orientation::Cis => write!(f, "cis"),
            Orientation::Trans => write!(f, "trans"),
        }
    }
}

// ------- TEST BLOCK ----------

impl Edge {
    pub fn letter(&self) -> char { match self { Edge::W => 'W', Edge::H => 'H', Edge::S => 'S' } }
}
#[derive(Debug, Clone)]
pub struct Interaction {
    pub a: ResId,
    pub b: ResId,
    pub rule: &'static Rule,
    pub distances: Vec<f64>,
    pub angle: f64,
    pub score: f64,
}

impl Interaction {
    /// Leontis-Westhof label, e.g. "cWW", "tHS"
    pub fn label(&self) -> String {
        let o = match self.rule.orient { Orientation::Cis => 'c', Orientation::Trans => 't' };
        format!("{}{}{}", o, self.rule.edge_a.letter(), self.rule.edge_b.letter())
    }
}

impl Residue {
    pub fn id(&self) -> ResId {
        ResId { chain: self.chain, index: self.index, base: self.base }
    }
}




#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum Edge { W, H, S }

pub struct Residue {
    pub chain: char,
    pub index: i32,
    pub base: char,                                      // 'A','C','G','U'
    pub atoms: HashMap<String, ((f64, f64, f64), Option<f64>)>, // coords, B-factor
}
#[derive(Debug)]
pub struct Rule {
    pub base_a: char,
    pub edge_a: Edge,
    pub base_b: char,
    pub edge_b: Edge,
    pub orient: Orientation,                 
    pub bonds: &'static [(&'static str, &'static str, f64)], 
}


#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct ResId {
    pub chain: char,
    pub index: i32,   // position in the PDB numbering
    pub base: char,   // 'A', 'C', 'G', 'U'
}

impl std::fmt::Display for ResId {
    // e.g. "A:G12"
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "{}:{}{}", self.chain, self.base, self.index)
    }
}