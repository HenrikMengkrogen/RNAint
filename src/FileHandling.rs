

use std::fs::File;
use std::io::BufReader;
use std::io::BufRead;
use std::collections::HashMap;
use std::io::Stderr;



pub struct PDBOverview {
    pub residue : Vec<char>,
    pub index : Vec<i8>,
    pub x : Vec<f64>,
    pub y : Vec<f64>,
    pub z : Vec<f64>
}



pub fn read_pdb_file(file_path: &str) -> Result<Vec<String>, std::io::Error> {
    let file = File::open(file_path)?;
    let reader = BufReader::new(file);
    let lines: Vec<String> = reader.lines().collect::<Result<_, _>>()?;
    Ok(lines)
} 


