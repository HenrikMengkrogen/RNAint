pub mod FileHandling;
pub mod types;
pub mod utils;
pub mod Interactions;
pub mod rgf;
pub mod rules;

use pyo3::exceptions::{PyIOError, PyValueError};
use pyo3::prelude::*;

use crate::Interactions::*;

/// Core pipeline: PDB lines in, JSON string out. No printing.
pub fn analyze_lines(lines: &[String], c: f64) -> Result<String, String> {
    if lines.is_empty() {
        return Err("empty PDB input".into());
    }
    let residues = parse_residues(lines);
    let edges = best_per_pair(find_interactions(&residues, 2.0, 0.3, c));
    let rgf_data = rgf::to_rgf(&residues, &edges);
    rgf::to_json_string(&rgf_data).map_err(|e| e.to_string())
}

/// analyze(path, c=0.4) -> JSON string
#[pyfunction]
#[pyo3(signature = (path, c = 0.4))]
fn analyze(py: Python<'_>, path: &str, c: f64) -> PyResult<String> {
    let lines = FileHandling::read_pdb_file(path)
        .map_err(|e| PyIOError::new_err(format!("{path}: {e}")))?;
    py.allow_threads(|| analyze_lines(&lines, c))
        .map_err(PyValueError::new_err)
}

/// analyze_text(pdb_text, c=0.4) -> JSON string (for PDB content already in memory)
#[pyfunction]
#[pyo3(signature = (text, c = 0.4))]
fn analyze_text(py: Python<'_>, text: &str, c: f64) -> PyResult<String> {
    let lines: Vec<String> = text.lines().map(String::from).collect();
    py.allow_threads(|| analyze_lines(&lines, c))
        .map_err(PyValueError::new_err)
}

#[pymodule]
fn rna_pairs(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(analyze, m)?)?;
    m.add_function(wrap_pyfunction!(analyze_text, m)?)?;
    Ok(())
}
