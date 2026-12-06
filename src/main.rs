
mod Distance;
mod FileHandling;
mod Interactions;
mod rgf;
mod rules;
mod types;
mod utils;


use crate::Interactions::classify_interactions;
use crate::Interactions::parse_residues;
use crate::Interactions::find_interactions;
use crate::Interactions::best_per_pair;

use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process;

fn main() {
    let args: Vec<String> = env::args().collect();

    if args.len() != 3 {
        eprintln!("Usage: RNAint <input_path> <c>");
        process::exit(1);
    }

    let input_path = PathBuf::from(&args[1]);

    let c: f64 = match args[2].parse::<f64>() {
        Ok(value) if value.is_finite() => value,
        _ => {
            eprintln!("Error: c must be a finite floating-point number");
            process::exit(1);
        }
    };

    if !input_path.exists() {
        eprintln!("Error: input path does not exist");
        process::exit(1);
    }

    let files = if input_path.is_file() {
        if input_path.extension()
            .and_then(|e| e.to_str())
            .map(|e| e.eq_ignore_ascii_case("pdb"))
            .unwrap_or(false)
        {
            vec![input_path]
        } else {
            eprintln!("Error: input file must have a .pdb extension");
            process::exit(1);
        }
    } else {
        match pdb_files(&input_path) {
            Ok(files) => files,
            Err(e) => {
                eprintln!("Failed to read directory: {}", e);
                process::exit(1);
            }
        }
    };

    println!("Found {} PDB files", files.len());

    let mut failed = false;

    for path in &files {
        println!("\nProcessing: {}", path.display());

        if let Err(e) = process_pdb(path, c) {
            eprintln!("Failed to process {}: {}", path.display(), e);
            failed = true;
        }
    }

    if failed {
        process::exit(1);
    }
}


fn process_pdb(
    path: &Path,
    c: f64,
) -> Result<(), Box<dyn std::error::Error>> {

    let path_str = path.to_string_lossy();

    let lines = FileHandling::read_pdb_file(&path_str)?;

    if lines.is_empty() {
        eprintln!("Skipping empty file: {}", path.display());
        return Ok(());
    }

    let net = classify_interactions(&lines, c);

    println!(
        "{} nodes, {} edges",
        net.nodes.len(),
        net.edges.len()
    );

    for e in &net.edges {
        println!(
            "{} -- {}  {}  angle {:.0}°  score {:.2}",
            e.a,
            e.b,
            e.label(),
            e.angle,
            e.score
        );
    }

    let residues = parse_residues(&lines);

    let edges = best_per_pair(
        find_interactions(&residues, 2.0, 0.3, c)
    );

    let rgf_data = rgf::to_rgf(&residues, &edges);

    // Save JSON in exactly the same directory as the PDB.
    let out = path.with_extension("json");

    rgf::write_rgf(&rgf_data, &out.to_string_lossy())?;

    println!("Wrote {}", out.display());

    Ok(())
}


fn pdb_files(dir: &Path) -> std::io::Result<Vec<PathBuf>> {
    let mut files = Vec::new();

    fn collect(
        dir: &Path,
        files: &mut Vec<PathBuf>,
    ) -> std::io::Result<()> {

        for entry in fs::read_dir(dir)? {
            let entry = entry?;
            let path = entry.path();

            if path.is_dir() {
                collect(&path, files)?;
            } else if path.extension()
                .and_then(|e| e.to_str())
                .map(|e| e.eq_ignore_ascii_case("pdb"))
                .unwrap_or(false)
            {
                files.push(path);
            }
        }

        Ok(())
    }

    collect(dir, &mut files)?;
    files.sort();

    Ok(files)
}
