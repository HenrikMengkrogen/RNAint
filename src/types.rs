use ndarray::{Array2, ArrayView2, Axis, concatenate, s};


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