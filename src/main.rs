
mod FileHandling;
mod types;
mod utils;
mod Interactions;
mod rgf;


use crate::Interactions::{*};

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
    println!("\nBase-pair interactions:\n");
    
    let net = classify_interactions(&lines);
    println!("{} nodes, {} edges", net.nodes.len(), net.edges.len());

    for e in &net.edges {
        println!("{} -- {}  {}  angle {:.0}°  score {:.2}", e.a, e.b, e.label(), e.angle, e.score);
    }

    let residues = parse_residues(&lines);
    let edges = best_per_pair(find_interactions(&residues, 2.0, 0.3));
    let rgf = rgf::to_rgf(&residues, &edges);

    let out = path.with_extension("json");
    rgf::write_rgf(&rgf, &out.to_string_lossy()).expect("failed to write RGF");
    println!("Wrote {}", out.display());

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