

use std::fs::File;
use std::io::BufReader;
use std::io::BufRead;



pub fn read_pdb_file(file_path: &str) -> Result<Vec<String>, std::io::Error> {
    let file = File::open(file_path)?;
    let reader = BufReader::new(file);
    let lines: Vec<String> = reader.lines().collect::<Result<_, _>>()?;
    Ok(lines)
} 


