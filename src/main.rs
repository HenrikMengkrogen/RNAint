
mod FileHandling;
mod types;
mod utils;
mod Interactions;
mod rgf;
mod rules;

use crate::Interactions::*;
use std::fs;
use std::path::{Path, PathBuf};

fn main() {
    let files = match pdb_files("./misc") {
        Ok(files) => files,
        Err(e) => {
            eprintln!("Failed to read ./misc directory: {}", e);
            return;
        }
    };

    println!("Found {} PDB files", files.len());

    for path in &files {
        let c = 0.4;
        let path_str = path.to_string_lossy();

        println!("\n==================== {} ====================", path_str);

        let lines = match FileHandling::read_pdb_file(&path_str) {
            Ok(lines) => lines,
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
        let edges = best_per_pair(find_interactions(&residues, 2.0, 0.3, c));

        let rgf_data = rgf::to_rgf(&residues, &edges);

        let out = path.with_extension("json");

        if let Err(e) = rgf::write_rgf(&rgf_data, &out.to_string_lossy()) {
            eprintln!("Failed to write {}: {}", out.display(), e);
            continue;
        }

        println!("Wrote {}", out.display());
    }
}

fn pdb_files(dir: &str) -> std::io::Result<Vec<PathBuf>> {
    let mut files = Vec::new();

    fn collect_pdb_files(
        dir: &Path,
        files: &mut Vec<PathBuf>,
    ) -> std::io::Result<()> {
        for entry in fs::read_dir(dir)? {
            let entry = entry?;
            let path = entry.path();

            if path.is_dir() {
                collect_pdb_files(&path, files)?;
            } else if path
                .extension()
                .and_then(|e| e.to_str())
                .map(|e| e.eq_ignore_ascii_case("pdb"))
                .unwrap_or(false)
            {
                files.push(path);
            }
        }

        Ok(())
    }

    collect_pdb_files(Path::new(dir), &mut files)?;

    files.sort();

    Ok(files)
}
