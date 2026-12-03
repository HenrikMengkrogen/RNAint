mod Distance;
mod FileHandling;
mod types;
mod WCLogic;
mod WHLogic;
mod utils;

use std::fs::File;
use std::io::{self, BufRead, BufReader};
use crate::WCLogic::{wc_interactions};
use crate::WHLogic::{wh_interactions};

use std::fs;
use std::path::PathBuf;

fn main() {
    
    let files = pdb_files("./misc").expect("Failed to read ./misc directory");
println!("Found {} PDB files", files.len());

for path in &files {
    let path_str = path.to_string_lossy();
    println!("\n==================== {} ====================", path_str);

    let lines = match FileHandling::read_pdb_file(&path_str) {
        Ok(l) => l,
        Err(e) => {
            eprintln!("Skipping {}: {}", path_str, e);
            continue;
        }
    };

    if lines.is_empty() {
        eprintln!("Skipping {}: empty file", path_str);
        continue;
    }

    println!("Lines read: {}", lines.len());

    println!("\nWatson-Crick interactions:\n");
    wc_interactions(&lines);

    println!("\nHogsteen interactions:\n");
    wh_interactions(&lines);
}
    

   
}

fn pdb_files(dir: &str) -> std::io::Result<Vec<PathBuf>> {
    let mut files: Vec<PathBuf> = fs::read_dir(dir)?
        .filter_map(|entry| entry.ok())
        .map(|entry| entry.path())
        .filter(|p| {
            p.extension()
                .and_then(|e| e.to_str())
                .map(|e| e.eq_ignore_ascii_case("pdb"))
                .unwrap_or(false)
        })
        .collect();
    files.sort(); // read_dir order is arbitrary, so sort for reproducible output
    Ok(files)
}