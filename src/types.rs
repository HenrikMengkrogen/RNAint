use ndarray::{Array2, ArrayView2, Axis, concatenate, s};
use std::collections::HashMap;
use crate::rules::{*};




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
    pub chi_a: Option<f64>,    
    pub chi_b: Option<f64>,  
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
#[derive(Debug)]
#[derive(Clone)]
pub struct Residue {
    pub chain: char,
    pub index: i32,
    pub base: char,                                      // 'A','C','G','U'
    pub atoms: HashMap<String, ((f64, f64, f64), Option<f64>)>, // coords, B-factor
    pub base_vector: Option<Vec<(f64, f64, f64)>>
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

#[derive(Debug)]
pub struct Rule {
    pub base_a: char,
    pub edge_a: Edge,
    pub base_b: char,
    pub edge_b: Edge,
    pub orient: Orientation,                 
    pub bonds: &'static [(&'static str, &'static str, f64)], 
    pub chi_a: Option<Glyco>,  // new
    pub chi_b: Option<Glyco>,  // new
    pub shear: Option<f64>,
    pub stretch : Option<f64>,
    pub opening: Option<f64>,
    pub planarily: Option<f64>,
    pub stagger : Option<f64>,
}

impl Rule {
    pub const fn new(
        base_a: char, edge_a: Edge, base_b: char, edge_b: Edge, orient: Orientation,
        bonds: &'static [(&'static str, &'static str, f64)],
    ) -> Rule {
        Rule {
            base_a, edge_a, base_b, edge_b, orient, bonds, 
            chi_a: None,
            chi_b: None,
            shear : None,
            stretch : None,
            opening : None,
            planarily : None,
            stagger : None,
        }
    }

    /// Optional glycosidic constraint (anti/syn) for each base.
    pub const fn chi(self, a: Option<Glyco>, b: Option<Glyco>) -> Rule {
        Rule { chi_a: a, chi_b: b, ..self }
    }

    /// True if swapping the two residues gives the same rule.
    pub fn is_symmetric(&self) -> bool {
        self.base_a == self.base_b
            && self.edge_a == self.edge_b
            && self.chi_a == self.chi_b
            && self.bonds.iter().all(|&(x, y, _)| {
                self.bonds.iter().any(|&(p, q, _)| p == y && q == x)
            })
    }
}


// ------TBD------

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Glyco { Anti, Syn }

/// All Option so missing atoms and chain breaks serialize as null in the JSON.
#[derive(Clone, Copy, Debug, Default)]
pub struct Backbone {
    pub alpha: Option<f64>,
    pub beta: Option<f64>,
    pub gamma: Option<f64>,
    pub delta: Option<f64>,
    pub epsilon: Option<f64>,
    pub zeta: Option<f64>,
    pub chi: Option<f64>,     
}



