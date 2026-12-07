//! The `GainPattern` contract (ANT-CORE-02, CLAUDE.md §3.1 and §3.4) checked
//! on every built-in model and on the composite ones:
//!
//! - a non-finite direction gives `NaN`;
//! - every finite direction of the sphere (back hemisphere, horizon and the
//!   `φ = 2π` seam included) gives a non-`NaN` gain no higher than the
//!   declared `peak_gain_dbi`;
//! - the batch evaluation equals the scalar one bit for bit.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use antenna_r::array::lattice;
use antenna_r::grd::{GridAxis, GridType};
use antenna_r::parabolic::itu::BO1295_PEAK_GAIN_DBI;
use antenna_r::prelude::*;

/// Tolerance on "never above the declared peak" (dB).
const PEAK_TOLERANCE_DB: f64 = 1e-9;

/// Earth-station and fixed-service envelopes.
fn itu_terrestrial_models() -> Vec<(String, AnyPattern)> {
    let mut models: Vec<(String, AnyPattern)> = Vec::new();
    let mut push = |name: String, p: AnyPattern| models.push((name, p));
    push(
        "S.465".into(),
        ItuS465::new(100.0, 45.0, S465Variant::Standard).unwrap().into(),
    );
    for v in [S465Variant::Standard, S465Variant::SmallReceive, S465Variant::Pre1993] {
        push(
            format!("S.465 {v:?} small D/λ"),
            ItuS465::new(20.0, 30.0, v).unwrap().into(),
        );
    }
    push("S.580".into(), ItuS580::new(100.0, 45.0).unwrap().into());
    push("S.1428 large".into(), ItuS1428::new(150.0).unwrap().into());
    push("S.1428 small".into(), ItuS1428::new(30.0).unwrap().into());
    push("F.699".into(), ItuF699::from_d_over_lambda(150.0, 18e9).unwrap().into());
    push(
        "F.699 small".into(),
        ItuF699::from_d_over_lambda(20.0, 8e9).unwrap().into(),
    );
    for m in [F1245Model::Average, F1245Model::Generalized] {
        push(
            format!("F.1245 {m:?}"),
            ItuF1245::from_d_over_lambda(150.0, 18e9, m).unwrap().into(),
        );
        push(
            format!("F.1245 {m:?} small"),
            ItuF1245::from_d_over_lambda(20.0, 8e9, m).unwrap().into(),
        );
    }
    models
}

/// Satellite envelopes (S.672, S.1528).
fn itu_satellite_models() -> Vec<(String, AnyPattern)> {
    let mut models: Vec<(String, AnyPattern)> = Vec::new();
    let mut push = |name: String, p: AnyPattern| models.push((name, p));
    for s in [S672SideLobe::Minus20, S672SideLobe::Minus25] {
        push(format!("S.672 {s:?}"), ItuS672::circular(40.0, 0.02, s).unwrap().into());
        push(
            format!("S.672 {s:?} wide beam"),
            ItuS672::circular(25.0, 20f64.to_radians(), s).unwrap().into(),
        );
        push(
            format!("S.672 {s:?} elliptical"),
            ItuS672::elliptical(40.0, 0.04, 0.02, 0.3, s).unwrap().into(),
        );
    }
    for s in [
        S1528SideLobe::Minus15,
        S1528SideLobe::Minus20,
        S1528SideLobe::Minus25,
        S1528SideLobe::Minus30,
    ] {
        push(
            format!("S.1528 {s:?}"),
            ItuS1528::circular(40.0, 0.02, s).unwrap().into(),
        );
        push(
            format!("S.1528 {s:?} wide beam"),
            ItuS1528::circular(30.0, 20f64.to_radians(), s).unwrap().into(),
        );
        push(
            format!("S.1528 {s:?} elliptical"),
            ItuS1528::elliptical(40.0, 0.04, 0.02, 0.3, s).unwrap().into(),
        );
    }
    for o in [S1528Orbit::Meo, S1528Orbit::Leo] {
        push(
            format!("S.1528 NGSO {o:?}"),
            ItuS1528Ngso::circular(35.0, 0.03, o, 0.0).unwrap().into(),
        );
    }
    push(
        "S.1528 Taylor".into(),
        ItuS1528Taylor::new(40.0, 20.0, 4, 0.5, 0.4, 12e9).unwrap().into(),
    );
    models
}

/// Broadcasting-satellite patterns (BO.1213, BO.1295, RR Appendices 30/30A), both components.
fn itu_bss_models() -> Vec<(String, AnyPattern)> {
    let mut models: Vec<(String, AnyPattern)> = Vec::new();
    let mut push = |name: String, p: AnyPattern| models.push((name, p));
    for c in [PolarComponent::CoPolar, PolarComponent::CrossPolar] {
        push(format!("BO.1213 {c:?}"), ItuBo1213::new(23.4, 0.65, c).unwrap().into());
        push(
            format!("BO.1213 {c:?} low gain"),
            ItuBo1213::new(11.0, 0.03, c).unwrap().into(),
        );
        push(
            format!("BO.1295 {c:?}"),
            ItuBo1295::new(BO1295_PEAK_GAIN_DBI, c).unwrap().into(),
        );
        for k in [
            Ap30EarthKind::Regions1And3Individual,
            Ap30EarthKind::Regions1And3Community,
            Ap30EarthKind::Region2,
        ] {
            push(
                format!("AP30 earth {k:?} {c:?}"),
                Ap30EarthReceive::new(37.0, 0.035, k, c).unwrap().into(),
            );
        }
        for k in [
            Ap30SatelliteKind::TransmitRegions1And3,
            Ap30SatelliteKind::TransmitRegion2,
            Ap30SatelliteKind::FastRollOffRegions1And3,
            Ap30SatelliteKind::FastRollOffRegion2,
            Ap30SatelliteKind::ImprovedFastRollOffRegions1And3,
            Ap30SatelliteKind::ReceiveOrb88,
            Ap30SatelliteKind::ReceiveWrc97,
        ] {
            push(
                format!("AP30 satellite {k:?} {c:?}"),
                Ap30Satellite::elliptical(43.0, 0.06, 0.03, 0.4, k, c).unwrap().into(),
            );
        }
        for plan in [Ap30aPlan::Orb88, Ap30aPlan::Wrc97] {
            push(
                format!("AP30A earth {plan:?} {c:?}"),
                Ap30aEarthTransmit::new(57.0, plan, c).unwrap().into(),
            );
        }
    }
    models
}

/// Every built-in leaf model, through `AnyPattern`.
fn leaf_models() -> Vec<(String, AnyPattern)> {
    let uv = GridAxis::new(-0.1, 0.1, 3).unwrap();
    let grid_uv = GridPattern::new(GridType::Uv, uv, uv, vec![1.0, 2.0, 1.0, 2.0, 5.0, 2.0, 1.0, 2.0, 1.0]).unwrap();
    let phi = GridAxis::new(0.0, 350.0, 36).unwrap();
    let theta = GridAxis::new(0.0, 180.0, 19).unwrap();
    let values: Vec<f64> = (0..19 * 36).map(|i| -f64::from(i % 19)).collect();
    let grid_theta_phi = GridPattern::new(GridType::ThetaPhi, phi, theta, values).unwrap();
    let mut models: Vec<(String, AnyPattern)> = vec![
        ("isotropic".into(), Isotropic::new(2.0).unwrap().into()),
        ("cos^q".into(), CosineQ::new(1.5).unwrap().into()),
        (
            "uniform aperture".into(),
            UniformAperture::new(1.0, 12e9, 0.7).unwrap().into(),
        ),
        (
            "tapered aperture".into(),
            TaperedAperture::new(1.0, 12e9, 2, -10.0, 0.9).unwrap().into(),
        ),
        ("Gaussian".into(), GaussianBeam::new(30.0, 0.05).unwrap().into()),
        (
            "elliptical Gaussian".into(),
            GaussianBeam::elliptical(30.0, 0.08, 0.04, 0.5).unwrap().into(),
        ),
        ("u/v grid".into(), grid_uv.into()),
        ("θ/φ grid".into(), grid_theta_phi.into()),
    ];
    models.extend(itu_terrestrial_models());
    models.extend(itu_satellite_models());
    models.extend(itu_bss_models());
    models
}

/// Composite models: steered patterns and phased arrays.
fn composite_models() -> Vec<(String, Box<dyn GainPattern>)> {
    let f = 10e9;
    let lambda = rf_r::fspl::wavelength_m(f);
    let positions = lattice::rectangular(6, 6, lambda / 2.0, lambda / 2.0).unwrap();
    let target = Direction::from_theta_phi(0.4, 1.0);
    let mut array = PhasedArray::new(CosineQ::new(1.0).unwrap(), &positions, f).unwrap();
    array.steer(target, SteeringMode::Phase);
    let mut quantised = PhasedArray::new(Isotropic::new(0.0).unwrap(), &positions, f)
        .unwrap()
        .with_phase_bits(Some(3))
        .unwrap();
    quantised.steer(target, SteeringMode::TrueTimeDelay);
    let mut mounted = Steered::new(UniformAperture::new(1.0, 12e9, 0.7).unwrap(), Mount::AzEl);
    mounted.point_at(target).unwrap();
    let mut scanned = Steered::new(GaussianBeam::new(30.0, 0.05).unwrap(), Mount::Free)
        .with_scan_loss(ScanLoss::new(1.2, true).unwrap());
    scanned.point_at(target).unwrap();
    vec![
        ("phased array".into(), Box::new(array)),
        ("quantised TTD array".into(), Box::new(quantised)),
        ("az/el dish".into(), Box::new(mounted)),
        ("scanned beam".into(), Box::new(scanned)),
    ]
}

fn all_models() -> Vec<(String, Box<dyn GainPattern>)> {
    let mut models: Vec<(String, Box<dyn GainPattern>)> = leaf_models()
        .into_iter()
        .map(|(n, p)| (n, Box::new(p) as Box<dyn GainPattern>))
        .collect();
    models.extend(composite_models());
    models
}

/// Directions covering the sphere, with the special cases of CLAUDE.md §7:
/// boresight, back direction, horizon and the `φ = 2π` seam.
fn sphere() -> Vec<Direction> {
    let mut dirs = vec![
        Direction::BORESIGHT,
        Direction::from_theta_phi(PI, 0.0),
        Direction::from_uv(1.0, 0.0).unwrap(),
        Direction::from_uv(0.0, -1.0).unwrap(),
        Direction::from_theta_phi(FRAC_PI_2, TAU),
        Direction::from_theta_phi(0.01, TAU),
    ];
    for i in 0..=120 {
        let theta = PI * f64::from(i) / 120.0;
        for j in 0..48 {
            dirs.push(Direction::from_theta_phi(theta, TAU * f64::from(j) / 48.0));
        }
    }
    // Main lobes and first side lobes: 0.01° steps up to 5° on four cuts.
    for i in 0..500 {
        let theta = (f64::from(i) * 0.01).to_radians();
        for phi in [0.0, 0.7, FRAC_PI_2, 4.0] {
            dirs.push(Direction::from_theta_phi(theta, phi));
        }
    }
    dirs
}

#[test]
fn non_finite_directions_give_nan() {
    let nan_dirs = [
        Direction::from_theta_phi(f64::NAN, 0.0),
        Direction::from_theta_phi(0.0, f64::NAN),
        Direction::from_theta_phi(f64::INFINITY, 0.3),
    ];
    for (name, model) in all_models() {
        for d in nan_dirs {
            assert!(model.gain_dbi(d).is_nan(), "{name}: {d:?} gave {}", model.gain_dbi(d));
        }
    }
}

#[test]
fn finite_directions_give_a_gain_no_higher_than_the_peak() {
    let dirs = sphere();
    for (name, model) in all_models() {
        let peak = model.peak_gain_dbi();
        assert!(peak.is_finite(), "{name}: peak {peak}");
        for d in &dirs {
            let g = model.gain_dbi(*d);
            assert!(!g.is_nan(), "{name}: NaN at θ = {}, φ = {}", d.theta_rad(), d.phi_rad());
            assert!(
                g <= peak + PEAK_TOLERANCE_DB,
                "{name}: {g} dBi above the peak {peak} dBi at θ = {}, φ = {}",
                d.theta_rad(),
                d.phi_rad()
            );
        }
    }
}

#[test]
fn the_azimuth_seam_is_continuous() {
    for (name, model) in all_models() {
        for theta in [0.01, 0.3, 1.2, 2.5] {
            let at_zero = model.gain_dbi(Direction::from_theta_phi(theta, 0.0));
            let at_two_pi = model.gain_dbi(Direction::from_theta_phi(theta, TAU));
            assert!(
                (at_zero - at_two_pi).abs() < 1e-6,
                "{name}: {at_zero} vs {at_two_pi} at θ = {theta}"
            );
        }
    }
}

#[test]
fn batch_evaluation_equals_scalar_evaluation() {
    let dirs = sphere();
    let mut out = vec![0.0; dirs.len()];
    for (name, model) in all_models() {
        model.gain_dbi_batch(&dirs, &mut out);
        for (d, g) in dirs.iter().zip(&out) {
            assert_eq!(g.to_bits(), model.gain_dbi(*d).to_bits(), "{name} at {d:?}");
        }
    }
}
