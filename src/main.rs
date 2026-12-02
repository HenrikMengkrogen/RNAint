mod Distance;
mod FileHandling;
mod types;
mod WCLogic;


use std::fs::File;
use std::io::{self, BufRead, BufReader};
use crate::WCLogic::{wc_interactions};


fn main() {
    println!("Hello, world!");

    let path = "./misc/2H_AE_Br_Native.pdb";
    let lines = FileHandling::read_pdb_file(path).expect("Failed to read PDB file");
    println!("Lines read: {}", lines.len());
    println!("First line: {}", lines[0]);

    wc_interactions(&lines); // All Watson-Crick basepair interactions

    

   
}
