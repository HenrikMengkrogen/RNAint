use crate::types::*;
use Edge::{H, S, W};
use Orientation::{Cis, Trans};
use Glyco::{Anti, Syn};

// Convention: base_a / edge_a is the higher-priority edge (W > H > S), as in Table 1.
// For equal edges the order is arbitrary. Bond tuples are (atom on a, atom on b, ideal Å).
//
// .chi(a, b) constrains the glycosidic conformation of base a / base b (anti or syn).
// A rule without .chi(...) is unconstrained. Only families with a well-established
// preference are constrained; the rest are left open on purpose.

// NB! This whole thing needs to be revised as this is filtered out from the leontis paper from 2001 using claude

pub const RULES: &[Rule] = &[
    // ---------- 1. cWW (canonical: both bases anti) ----------
    Rule::new('A', W, 'U', W, Cis, &[("N1","N3",2.95), ("N6","O4",2.85)]).chi(Some(Anti), Some(Anti)),
    Rule::new('G', W, 'C', W, Cis, &[("N1","N3",2.90), ("N2","O2",2.95), ("O6","N4",2.75)]).chi(Some(Anti), Some(Anti)),
    Rule::new('G', W, 'U', W, Cis, &[("N1","O2",2.85), ("O6","N3",2.85)]).chi(Some(Anti), Some(Anti)),   // wobble
   // Rule::new('G', W, 'A', W, Cis, &[("N1","N1",2.90), ("O6","N6",2.90)]).chi(Some(Anti), Some(Anti)),   // imino, Saenger VIII
   // Rule::new('C', W, 'C', W, Cis, &[("N3","O2",2.90), ("N4","N3",2.90)]),          // VERIFY
   // Rule::new('U', W, 'C', W, Cis, &[("O4","N4",2.90)]),                            // VERIFY, 1 bond
   // Rule::new('U', W, 'U', W, Cis, &[("N3","O4",2.90)]),                            // VERIFY, wobble, 1 bond

    // ---------- 2. tWW ----------
    Rule::new('A', W, 'U', W, Trans, &[("N1","N3",2.95), ("N6","O2",2.90)]),        // reverse WC
    Rule::new('A', W, 'A', W, Trans, &[("N1","N6",2.95), ("N6","N1",2.95)]),        // symmetric
    Rule::new('G', W, 'G', W, Trans, &[("N1","O6",2.85), ("O6","N1",2.85)]),        // symmetric
    Rule::new('G', W, 'C', W, Trans, &[("N1","O2",2.85), ("N2","N3",2.95)]),        // VERIFY, reverse WC
    Rule::new('A', W, 'C', W, Trans, &[("N6","N3",2.95), ("N1","N4",2.95)]),        // VERIFY, reverse wobble
    Rule::new('G', W, 'U', W, Trans, &[("N1","O4",2.85), ("O6","N3",2.85)]),        // VERIFY, reverse wobble
    Rule::new('U', W, 'U', W, Trans, &[("N3","O4",2.85), ("O4","N3",2.85)]),        // VERIFY, symmetric

    // ---------- 3. cWH (Hoogsteen: purine on the H edge is syn) ----------
    Rule::new('U', W, 'A', H, Cis, &[("N3","N7",2.95), ("O4","N6",2.90)]).chi(None, Some(Syn)),          // Hoogsteen pair
    Rule::new('G', W, 'G', H, Cis, &[("N1","O6",2.85), ("N2","N7",2.95)]),          // VERIFY
    Rule::new('G', W, 'A', H, Cis, &[("N1","N7",2.95), ("O6","N6",2.90)]),
    Rule::new('A', W, 'G', H, Cis, &[("N1","O6",2.85), ("N6","N7",2.95)]),          // VERIFY, A+ (protonated N1)
    Rule::new('C', W, 'G', H, Cis, &[("N3","N7",2.95), ("N4","O6",2.85)]).chi(None, Some(Syn)),          // C+•G (Fig. 2)

    // ---------- 4. tWH ----------
    Rule::new('A', W, 'A', H, Trans, &[("N6","N7",2.95)]),                          // 1 bond
    Rule::new('G', W, 'G', H, Trans, &[("N1","N7",2.95), ("N2","O6",2.85)]),        // VERIFY
    Rule::new('U', W, 'A', H, Trans, &[("N3","N7",2.95), ("O2","N6",2.90)]),        // reverse Hoogsteen
    Rule::new('C', W, 'A', H, Trans, &[("N3","N6",2.95), ("N4","N7",2.95)]),        // reverse Hoogsteen (Fig. 10)
    Rule::new('G', W, 'U', H, Trans, &[("N3","N6",2.95), ("O4","C5",2.90)]),        // Needs to be revised

    // ---------- 5. cWS ----------
    Rule::new('A', W, 'G', S, Cis, &[("N6","N3",2.95)]),                            // 1 bond
    Rule::new('A', W, 'U', S, Cis, &[("N6","O2",2.90)]),                            // 1 bond

    // ---------- 6. tWS ----------
    Rule::new('A', W, 'G', S, Trans, &[("N6","N3",2.95), ("N1","N2",2.95)]),
    Rule::new('C', W, 'G', S, Trans, &[("N3","N2",2.95), ("N4","N3",2.95)]),

    // ---------- 7. cHH ----------
    // no high-resolution example in the paper (Fig. 2, upper right "?"), so no rule

    // ---------- 8. tHH ----------
    Rule::new('A', H, 'A', H, Trans, &[("N6","N7",2.95), ("N7","N6",2.95)]),        // symmetric

    // ---------- 9. cHS ----------
    Rule::new('A', H, 'A', S, Cis, &[("N6","N3",2.95), ("N7","O2'",2.85)]),         // VERIFY (Fig. 3)

    // ---------- 10. tHS ----------
    Rule::new('A', H, 'G', S, Trans, &[("N7","N2",2.95), ("N6","N3",2.95)]).chi(Some(Anti), Some(Anti)), // sheared
    Rule::new('A', H, 'A', S, Trans, &[("N6","N3",2.95)]),                          // 1 bond
    Rule::new('C', H, 'U', S, Trans, &[("N4","O2",2.90)]),                          // VERIFY, 1 bond

    // ---------- 11. cSS ----------
    Rule::new('A', S, 'G', S, Cis, &[("N3","N2",2.95), ("O2'","O2'",2.70)]),        // VERIFY, asymmetric (Fig. 7)

    // ---------- 12. tSS ----------
    Rule::new('G', S, 'G', S, Trans, &[("N3","N2",2.95), ("N2","N3",2.95)]),        // symmetric
];