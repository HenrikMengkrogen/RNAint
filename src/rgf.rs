use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use serde::Serialize;

use crate::types::*;
use crate::Interactions::*; // Interaction, Residue helpers, dist()

#[derive(Serialize)]
pub struct Rgf {
    #[serde(rename = "Metadata")]
    pub metadata: Metadata,
    #[serde(rename = "Design")]
    pub design: Design,
    #[serde(rename = "Derived data")]
    pub derived: Derived,
}

#[derive(Serialize)]
pub struct Metadata {
    #[serde(rename = "FileType")] pub file_type: String,
    #[serde(rename = "FileVersion")] pub file_version: String,
    #[serde(rename = "Software")] pub software: String,
    #[serde(rename = "SoftwareVersion")] pub software_version: String,
    #[serde(rename = "CreationDate")] pub creation_date: String,
    #[serde(rename = "CurrentMaxNodeIndex")] pub max_node_index: i32,
    #[serde(rename = "CurrentMaxMotifIndex")] pub max_motif_index: i32,
}

#[derive(Serialize)]
pub struct Design {
    #[serde(rename = "Chains")]
    pub chains: Vec<String>,
    #[serde(rename = "Strand Graph")]
    pub strand_graph: Vec<RgfNode>,
}

#[derive(Serialize)]
pub struct Derived {
    #[serde(rename = "Sequence")] pub sequence: String,
    #[serde(rename = "dotBracket")] pub dot_bracket: String,
}

#[derive(Serialize)]
pub struct RgfNode {
    pub id: i32,
    pub base: String,
    pub connections: BTreeMap<String, Connection>,
    #[serde(rename = "next chain", skip_serializing_if = "Option::is_none")]
    pub next_chain: Option<i32>,
}

#[derive(Serialize)]
pub struct Connection {
    pub target_id: i32,
    pub target_edge: String,
}

// ------------------------------------------------------------ helpers

/// key used inside "connections"
fn slot_key(e: Edge) -> &'static str {
    match e { Edge::W => "Watson", Edge::H => "Hoogsteen", Edge::S => "Sugar" }
}
/// value used for "target_edge" (lowercase enum in the schema)
fn target_edge(e: Edge) -> &'static str {
    match e { Edge::W => "watson", Edge::H => "hoogsteen", Edge::S => "sugar" }
}

/// consecutive residues are linked if O3'(i) – P(i+1) is a covalent bond
fn backbone_linked(a: &Residue, b: &Residue) -> bool {
    match (a.pos("O3'"), b.pos("P")) {
        (Some(o3), Some(p)) => dist(o3, p) < 2.0,
        _ => false,
    }
}

fn dot_bracket(n: usize, pairs: &mut Vec<(usize, usize)>) -> String {
    const OPEN: [char; 4] = ['(', '[', '{', '<'];
    const CLOSE: [char; 4] = [')', ']', '}', '>'];
    pairs.sort();

    // greedy layering: a pair goes in the first layer it doesn't cross
    let mut layers: Vec<Vec<(usize, usize)>> = Vec::new();
    for &(i, j) in pairs.iter() {
        let slot = layers.iter().position(|l| {
            l.iter().all(|&(a, b)| !((a < i && i < b && b < j) || (i < a && a < j && j < b)))
        });
        match slot {
            Some(k) => layers[k].push((i, j)),
            None => layers.push(vec![(i, j)]),
        }
    }

    let mut s = vec!['.'; n];
    for (k, layer) in layers.iter().enumerate().take(4) { // pairs beyond 4 layers are dropped
        for &(i, j) in layer {
            s[i] = OPEN[k];
            s[j] = CLOSE[k];
        }
    }
    s.into_iter().collect()
}

// ------------------------------------------------------------ builder

pub fn to_rgf(residues: &[Residue], edges: &[Interaction]) -> Rgf {
    let n = residues.len();
    let idx_of: HashMap<ResId, usize> =
        residues.iter().enumerate().map(|(i, r)| (r.id(), i)).collect();
    let nid = |i: usize| i as i32 + 1; // 1-based node ids

    let mut nodes: Vec<RgfNode> = residues.iter().enumerate()
        .map(|(i, r)| RgfNode {
            id: nid(i),
            base: r.base.to_string(),
            connections: BTreeMap::new(),
            next_chain: None,
        })
        .collect();

    // backbone + chain boundaries
    let mut chains: Vec<String> = Vec::new();
    for i in 0..n {
        if chains.last().map(|c| c.chars().next()) != Some(Some(residues[i].chain)) {
            chains.push(residues[i].chain.to_string());
        }
        if i + 1 < n {
            if residues[i].chain != residues[i + 1].chain {
                nodes[i].next_chain = Some(nid(i + 1));
            } else if backbone_linked(&residues[i], &residues[i + 1]) {
                nodes[i].connections.insert("3p".into(),
                    Connection { target_id: nid(i + 1), target_edge: "5p".into() });
                nodes[i + 1].connections.insert("5p".into(),
                    Connection { target_id: nid(i), target_edge: "3p".into() });
            }
        }
    }

    // base-pair edges (best score first, so the best pairing wins a contested slot)
    let mut sorted: Vec<&Interaction> = edges.iter().collect();
    sorted.sort_by(|x, y| x.score.partial_cmp(&y.score).unwrap());

    let mut ww_pairs: Vec<(usize, usize)> = Vec::new();
    let mut skipped = 0;

    for e in sorted {
        let (Some(&ia), Some(&ib)) = (idx_of.get(&e.a), idx_of.get(&e.b)) else { continue };
        let (ka, kb) = (slot_key(e.rule.edge_a), slot_key(e.rule.edge_b));

        if nodes[ia].connections.contains_key(ka) || nodes[ib].connections.contains_key(kb) {
            skipped += 1; // edge already used by a better pairing
            continue;
        }
        nodes[ia].connections.insert(ka.into(),
            Connection { target_id: nid(ib), target_edge: target_edge(e.rule.edge_b).into() });
        nodes[ib].connections.insert(kb.into(),
            Connection { target_id: nid(ia), target_edge: target_edge(e.rule.edge_a).into() });

        if e.rule.orient == Orientation::Cis && e.rule.edge_a == Edge::W && e.rule.edge_b == Edge::W {
            ww_pairs.push((ia.min(ib), ia.max(ib)));
        }
    }
    if skipped > 0 {
        eprintln!("{skipped} interactions skipped: edge slot already occupied");
    }

    Rgf {
        metadata: Metadata {
            file_type: "RGF".into(),
            file_version: "1.0".into(), // set to your format version
            software: env!("CARGO_PKG_NAME").into(),
            software_version: env!("CARGO_PKG_VERSION").into(),
            creation_date: chrono::Utc::now().to_rfc3339(),
            max_node_index: n as i32,
            max_motif_index: 0,
        },
        design: Design { chains, strand_graph: nodes },
        derived: Derived {
            sequence: residues.iter().map(|r| r.base).collect(),
            dot_bracket: dot_bracket(n, &mut ww_pairs),
        },
    }
}

pub fn write_rgf(rgf: &Rgf, path: &str) -> std::io::Result<()> {
    let file = File::create(path)?;
    serde_json::to_writer_pretty(file, rgf).map_err(std::io::Error::from)
}
