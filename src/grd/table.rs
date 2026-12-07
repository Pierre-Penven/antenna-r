//! Simple tabular pattern input: a θ/φ gain table and a rotationally
//! symmetric 1-D cut. Both produce a [`GridPattern`] on a θ/φ grid.
//!
//! Format: one record per line, values separated by commas, semicolons or
//! whitespace; `#` starts a comment line; the first non-comment line may be
//! a text header. Angles are in degrees, gains in dBi.

use crate::error::{AntennaError, Result, invalid};
use crate::grd::ticra::MAX_GRID_POINTS;
use crate::grd::{GridAxis, GridPattern, GridType};

/// Relative tolerance when checking that samples lie on a regular grid.
const REGULAR_TOLERANCE: f64 = 1e-6;

/// Parses `θ_deg, φ_deg, gain_dBi` records covering a full regular θ/φ
/// grid (any order).
///
/// ```
/// use antenna_r::{Direction, GainPattern, grd::table::parse_theta_phi_table};
/// let csv = "theta,phi,gain\n0,0,10\n0,90,10\n10,0,4\n10,90,6\n";
/// let p = parse_theta_phi_table(csv).unwrap();
/// let g = p.gain_dbi(Direction::from_theta_phi(5f64.to_radians(), 45f64.to_radians()));
/// assert!((g - 7.5).abs() < 1e-9);
/// ```
///
/// The input is treated as untrusted: the grid size is checked against the
/// number of records (and [`MAX_GRID_POINTS`]) before anything is allocated.
///
/// # Errors
/// [`AntennaError::Parse`] for malformed records; [`AntennaError::InvalidParameter`]
/// when the samples do not form a complete regular grid.
pub fn parse_theta_phi_table(text: &str) -> Result<GridPattern> {
    let records = records::<3>(text)?;
    let thetas = regular_axis("theta", records.iter().map(|r| r[0]))?;
    let phis = regular_axis("phi", records.iter().map(|r| r[1]))?;
    let grid = || format!("{} × {}", thetas.count, phis.count);
    // A complete grid has at least one record per point, so a grid larger
    // than the record count (e.g. samples along a diagonal) is incomplete:
    // reject it before allocating `thetas × phis` values.
    let points = thetas
        .count
        .checked_mul(phis.count)
        .filter(|p| *p <= records.len() && *p <= MAX_GRID_POINTS);
    let Some(points) = points else {
        return Err(incomplete(records.len(), &grid()));
    };
    let mut gains = vec![f64::NAN; points];
    for r in &records {
        let i = index_on(&phis, r[1]);
        let j = index_on(&thetas, r[0]);
        gains[j * phis.count + i] = r[2];
    }
    require_complete(&gains, records.len(), grid)?;
    GridPattern::new(GridType::ThetaPhi, phis, thetas, gains)
}

/// Rejects a grid with a point that no record filled. With fewer distinct
/// values than points this also catches values so close together (below the
/// regularity tolerance) that they round onto the same point: one record
/// would silently replace another.
fn require_complete(gains: &[f64], records: usize, grid: impl FnOnce() -> String) -> Result<()> {
    if gains.iter().any(|g| g.is_nan()) {
        Err(incomplete(records, &grid()))
    } else {
        Ok(())
    }
}

fn incomplete(records: usize, grid: &str) -> AntennaError {
    invalid("table", format!("{records} records do not cover the {grid} grid"))
}

/// Parses a rotationally symmetric cut of `θ_deg, gain_dBi` records on a
/// regular θ grid (any order).
///
/// ```
/// use antenna_r::{Direction, GainPattern, grd::table::parse_symmetric_cut};
/// let cut = parse_symmetric_cut("theta_deg gain_dbi\n0 20\n2 14\n4 0\n").unwrap();
/// let g = cut.gain_dbi(Direction::from_theta_phi(1f64.to_radians(), 2.0));
/// assert!((g - 17.0).abs() < 1e-9); // any azimuth
/// ```
///
/// # Errors
/// As [`parse_theta_phi_table`].
pub fn parse_symmetric_cut(text: &str) -> Result<GridPattern> {
    let records = records::<2>(text)?;
    let thetas = regular_axis("theta", records.iter().map(|r| r[0]))?;
    let mut gains = vec![f64::NAN; thetas.count];
    for r in &records {
        gains[index_on(&thetas, r[0])] = r[1];
    }
    require_complete(&gains, records.len(), || format!("{}-sample", thetas.count))?;
    let phi = GridAxis::new(0.0, 0.0, 1)?;
    GridPattern::new(GridType::ThetaPhi, phi, thetas, gains)
}

fn records<const N: usize>(text: &str) -> Result<Vec<[f64; N]>> {
    let mut out = Vec::new();
    let mut first = true;
    for (n, line) in text.lines().enumerate() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let parsed = parse_record::<N>(trimmed);
        match parsed {
            Some(r) => out.push(r),
            None if first => {} // text header
            None => {
                return Err(AntennaError::Parse {
                    line: n + 1,
                    reason: format!("expected {N} finite numbers"),
                });
            }
        }
        first = false;
    }
    if out.is_empty() {
        return Err(AntennaError::Parse {
            line: text.lines().count() + 1,
            reason: "no records".into(),
        });
    }
    Ok(out)
}

fn parse_record<const N: usize>(line: &str) -> Option<[f64; N]> {
    let mut out = [0.0; N];
    let mut fields = line
        .split(|c: char| c == ',' || c == ';' || c.is_whitespace())
        .filter(|f| !f.is_empty());
    for o in &mut out {
        *o = fields.next()?.parse().ok().filter(|v: &f64| v.is_finite())?;
    }
    fields.next().is_none().then_some(out)
}

/// Builds the axis of the distinct values, which must be regularly spaced.
fn regular_axis(name: &'static str, values: impl Iterator<Item = f64>) -> Result<GridAxis> {
    let mut v: Vec<f64> = values.collect();
    v.sort_by(f64::total_cmp);
    v.dedup();
    let axis = GridAxis::new(v[0], v[v.len() - 1], v.len())?;
    let step = axis.step();
    let tol = REGULAR_TOLERANCE * step.max(1.0);
    if v.iter().enumerate().any(|(i, x)| (x - axis.value(i)).abs() > tol) {
        return Err(invalid(name, "values are not regularly spaced"));
    }
    Ok(axis)
}

fn index_on(axis: &GridAxis, value: f64) -> usize {
    if axis.count == 1 {
        0
    } else {
        ((value - axis.start) / axis.step()).round() as usize
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::direction::Direction;
    use crate::math::assert_close;
    use crate::pattern::GainPattern;
    use std::fmt::Write as _;

    #[test]
    fn table_accepts_any_order_separators_and_comments() {
        let text = "# measured\n10;90;6\n0 0 10\n\n0,90,10\n10,0,4\n";
        let p = parse_theta_phi_table(text).unwrap();
        assert_eq!(p.peak_gain_dbi(), 10.0);
        let d = Direction::from_theta_phi(10f64.to_radians(), 0.0);
        assert_close(p.gain_dbi(d), 4.0, 1e-9);
    }

    #[test]
    fn table_rejects_incomplete_or_irregular_grids() {
        assert!(matches!(
            parse_theta_phi_table("0,0,1\n0,90,1\n10,0,1\n"),
            Err(AntennaError::InvalidParameter { name: "table", .. })
        ));
        assert!(matches!(
            parse_theta_phi_table("0,0,1\n1,0,1\n3,0,1\n"),
            Err(AntennaError::InvalidParameter { name: "theta", .. })
        ));
    }

    #[test]
    fn table_with_a_huge_sparse_grid_is_rejected_before_allocation() {
        // 20 000 records on the diagonal of a regular 20 000 × 20 000 grid:
        // 4·10⁸ points would be allocated if the size were not checked first.
        let text = (0..20_000).fold(String::new(), |mut t, i| {
            let _ = writeln!(t, "{i},{i},0"); // writing to a String cannot fail
            t
        });
        assert!(matches!(
            parse_theta_phi_table(&text),
            Err(AntennaError::InvalidParameter { name: "table", .. })
        ));
    }

    #[test]
    fn table_with_duplicate_records_that_leave_a_gap_is_incomplete() {
        // Four records for a 2 × 2 grid, but (10, 90) is missing.
        assert!(matches!(
            parse_theta_phi_table("0,0,1\n0,90,1\n10,0,1\n10,0,2\n"),
            Err(AntennaError::InvalidParameter { name: "table", .. })
        ));
    }

    #[test]
    fn table_reports_bad_lines() {
        assert!(matches!(
            parse_theta_phi_table("0,0,1\n0,x,1\n"),
            Err(AntennaError::Parse { line: 2, .. })
        ));
        // A malformed first line is taken as the text header: no record left.
        assert!(matches!(
            parse_theta_phi_table("0,0,1,5\n"),
            Err(AntennaError::Parse { line: 2, .. })
        ));
        assert!(matches!(
            parse_theta_phi_table("0,0,1\n0,90,1,5\n"),
            Err(AntennaError::Parse { line: 2, .. })
        ));
        assert!(matches!(
            parse_theta_phi_table("header only\n# c\n"),
            Err(AntennaError::Parse { line: 3, .. })
        ));
        assert!(matches!(
            parse_theta_phi_table(""),
            Err(AntennaError::Parse { line: 1, .. })
        ));
        assert!(matches!(
            parse_symmetric_cut("0,10\n1,inf\n"),
            Err(AntennaError::Parse { line: 2, .. })
        ));
    }

    #[test]
    fn symmetric_cut_ignores_azimuth() {
        let p = parse_symmetric_cut("theta gain\n0 20\n2 14\n4 0\n").unwrap();
        for phi in [0.0, 2.0, 5.0] {
            let d = Direction::from_theta_phi(1f64.to_radians(), phi);
            assert_close(p.gain_dbi(d), 17.0, 1e-9);
        }
        // Single-sample cut: a constant pattern at θ = 0 only.
        let single = parse_symmetric_cut("0 5\n").unwrap();
        assert_eq!(single.gain_dbi(Direction::BORESIGHT), 5.0);
    }

    #[test]
    fn symmetric_cut_rejects_samples_that_round_onto_one_grid_point() {
        // 1e-8° lies within the regularity tolerance of θ = 0, so it used to
        // overwrite the 10 dBi boresight sample and leave a gap.
        let err = parse_symmetric_cut("0 10\n1e-8 9\n3e-7 8\n").unwrap_err();
        assert!(
            matches!(&err, AntennaError::InvalidParameter { name: "table", reason } if reason.contains("3-sample")),
            "{err:?}"
        );
    }
}
