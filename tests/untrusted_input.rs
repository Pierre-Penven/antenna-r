//! Untrusted pattern files (ANT-GRD-06): truncated or garbled GRD and CSV
//! input yields an error or a pattern that honours the `GainPattern`
//! contract, never a panic; whatever the GRD reader accepts, the writer
//! turns back into a file it accepts again.

use antenna_r::grd::GridPattern;
use antenna_r::grd::{table, ticra::GrdFile};
use antenna_r::{Direction, GainPattern};

/// Two sets: a full θ/φ grid and a `KLIMIT` u/v grid with a missing point.
const GRD: &str = "header\n++++\n1\n2 3 3 7\n0 0\n1 -1\n0 0 90 10\n2 2 0\n1 0 0 0 0 0\n\
0 1 0 0 0 0\n2 0 0 0 0 0\n1D+00 0 1 0 0 0\n-0.1 -0.1 0.1 0.1\n2 2 1\n2 1\n1 0 0 0 9 9\n1 2\n1 0 0 0 0 0\n\
2 0 0 0 0 0\n";
const TABLE: &str = "theta,phi,gain\n0,0,10\n0,90,10\n10,0,4\n10,90,6\n";
const CUT: &str = "theta gain\n0 20\n2 14\n4 0\n";

/// Tokens that stress number parsing, counts and the header separator.
const TOKENS: [&str; 12] = [
    "0",
    "-1",
    "7",
    "1D+300",
    "1.0-05",
    "NaN",
    "inf",
    "++++",
    "16777216",
    "9223372036854775807",
    "5e-324",
    "é",
];

/// Deterministic xorshift generator: the test needs no RNG dependency.
struct XorShift(u64);

impl XorShift {
    fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 % n as u64) as usize
    }
}

/// One to three edits: replace, remove or duplicate a whitespace-ended word.
fn garble(text: &str, rng: &mut XorShift) -> String {
    let mut words: Vec<&str> = text.split_inclusive(char::is_whitespace).collect();
    for _ in 0..=rng.below(3) {
        let i = rng.below(words.len());
        match rng.below(3) {
            0 => words[i] = TOKENS[rng.below(TOKENS.len())],
            1 => {
                words.remove(i);
            }
            _ => words.insert(i, words[i]),
        }
    }
    words.concat()
}

/// Every pattern any reader builds from `text`.
fn patterns(text: &str) -> Vec<GridPattern> {
    let mut out = Vec::new();
    if let Ok(file) = GrdFile::parse(text) {
        let written = file.to_grd_string();
        assert!(GrdFile::parse(&written).is_ok(), "unreadable output for {text:?}");
        out.extend((0..file.sets.len()).filter_map(|i| file.pattern(i).ok()));
    }
    out.extend(table::parse_theta_phi_table(text).ok());
    out.extend(table::parse_symmetric_cut(text).ok());
    out
}

/// Parses `text` with every reader, checks each pattern on a spiral of
/// directions and returns how many patterns were built.
fn check(text: &str) -> usize {
    let built = patterns(text);
    for p in &built {
        for k in 0..16 {
            let g = p.gain_dbi(Direction::from_theta_phi(0.2 * f64::from(k), 0.7 * f64::from(k)));
            assert!(!g.is_nan() && g <= p.peak_gain_dbi(), "gain {g} for {text:?}");
        }
    }
    built.len()
}

#[test]
fn every_truncation_of_a_valid_file_is_handled() {
    for text in [GRD, TABLE, CUT] {
        assert!(check(text) > 0, "the untruncated file must parse");
        let built: usize = (0..text.len()).map(|end| check(&text[..end])).sum();
        assert!(built > 0, "some prefixes are complete files");
    }
}

#[test]
fn garbled_files_are_handled() {
    let mut rng = XorShift(0x9E37_79B9_7F4A_7C15);
    let mut built = 0;
    for i in 0..9000 {
        built += check(&garble([GRD, TABLE, CUT][i % 3], &mut rng));
    }
    // The mutations must leave many files readable, or the test proves little.
    assert!(built > 1000, "only {built} garbled files parsed");
}
