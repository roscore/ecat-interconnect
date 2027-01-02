use ee_core::link::LinkParams;
use ee_core::num::q_to_ber;

const BIT_RATE: f64 = 100e6;

// Independent uniform-phase quadrature. Intersect each frame's time interval
// with actual periodic burst intervals; do not use the analytic overlap PDF.
fn reference_fer(p: LinkParams, peak: f64, rms: f64, pwm: f64, rise: f64) -> f64 {
    let quiet = q_to_ber(p.eye_rx() / (2.0 * p.floor_rms));
    let noisy = q_to_ber((p.eye_rx() * 0.5 - peak) / p.floor_rms.hypot(rms));
    let period = 1.0 / (2.0 * pwm);
    let burst = (rise + 3.0 * p.ring_tau).min(period);
    let n = 100_000;
    (0..n)
        .map(|i| {
            let start = (i as f64 + 0.5) * period / n as f64;
            let end = start + p.frame_s();
            let mut hit_s = 0.0;
            for k in 0..=(end / period).floor() as usize {
                let edge = k as f64 * period;
                hit_s += (end.min(edge + burst) - start.max(edge)).max(0.0);
            }
            let hit_bits = (hit_s * BIT_RATE).min(p.frame_bits());
            let quiet_bits = p.frame_bits() - hit_bits;
            -(hit_bits * (-noisy).ln_1p() + quiet_bits * (-quiet).ln_1p()).exp_m1()
        })
        .sum::<f64>()
        / n as f64
}

#[test]
fn rare_edge_bursts_cannot_corrupt_unexposed_frames() {
    let p = LinkParams {
        frame_bytes: 64.0,
        floor_rms: 0.001,
        ..LinkParams::default()
    };
    let r = p.evaluate(p.eye_rx(), 0.0, 4e3, 30e-9);
    // The quiet BER rounds to zero. FER therefore cannot exceed phase hit
    // probability, even if every touched frame breaks.
    assert!(
        r.fer <= r.frame_hit + 1e-12,
        "FER={} hit={}",
        r.fer,
        r.frame_hit
    );
    let expected = reference_fer(p, p.eye_rx(), 0.0, 4e3, 30e-9);
    assert!((r.fer - expected).abs() < 2e-6, "{} vs {expected}", r.fer);
    println!(
        "rare edge: FER={:.12} phase quadrature={expected:.12} hit={:.12}",
        r.fer, r.frame_hit
    );
}

#[test]
fn phase_average_matches_independent_interval_quadrature() {
    // Sub-period and multi-period frames; includes wrapover of the terminal
    // partial burst and a duty-clipped fully exposed interval.
    for (bytes, pwm, tau, rise, peak) in [
        (64.0, 4e3, 20e-9, 30e-9, 0.3),
        (300.0, 20e3, 400e-9, 30e-9, 0.1),
        (1518.0, 20e3, 800e-9, 30e-9, 0.2),
        (300.0, 100e3, 3e-6, 30e-9, 0.03),
    ] {
        let p = LinkParams {
            frame_bytes: bytes,
            ring_tau: tau,
            ..LinkParams::default()
        };
        let actual = p.evaluate(peak, 0.035, pwm, rise).fer;
        let expected = reference_fer(p, peak, 0.035, pwm, rise);
        assert!(
            (actual - expected).abs() < 2e-6,
            "{bytes} bytes {pwm} Hz: {actual} vs {expected}"
        );
    }
}

#[test]
fn tiny_nonzero_frame_loss_survives_two_pass_probability() {
    let r = LinkParams::default().evaluate(0.0, 0.0, 20e3, 30e-9);
    assert!(r.fer > 0.0 && r.fer < 1e-16, "FER={}", r.fer);
    assert!(
        r.wkc_per_cycle > 0.0,
        "cycle probability must not round to zero"
    );
    assert!((r.wkc_per_cycle / r.fer - 2.0).abs() < 1e-12);
}

#[test]
fn no_noise_and_full_exposure_reduce_to_independent_bit_limits() {
    let p = LinkParams::default();
    let no_noise = p.evaluate(0.0, 0.0, 20e3, 30e-9);
    let direct = ee_core::link::fer(no_noise.ber, p.frame_bits());
    assert!((no_noise.fer / direct - 1.0).abs() < 1e-12);
    let fully_exposed = LinkParams {
        ring_tau: 10e-6,
        ..p
    };
    let r = fully_exposed.evaluate(0.3, 0.04, 100e3, 30e-9);
    assert_eq!(r.exposure, 1.0);
    assert!((r.fer - ee_core::link::fer(r.ber, p.frame_bits())).abs() < 1e-12);
}

#[test]
fn phase_dependent_deep_tail_remains_nonzero() {
    let p = LinkParams::default();
    let (peak, rms, pwm, rise) = (0.005, 0.003, 4e3, 30e-9);
    let actual = p.evaluate(peak, rms, pwm, rise).fer;
    let expected = reference_fer(p, peak, rms, pwm, rise);
    assert!(expected > 0.0 && expected < 1e-12);
    assert!(
        (actual / expected - 1.0).abs() < 2e-6,
        "{actual} vs {expected}"
    );
}
