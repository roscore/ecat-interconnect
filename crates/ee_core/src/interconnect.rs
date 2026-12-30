//! Analytical reference for two thin, parallel round conductors above an ideal ground plane.
//!
//! A homogeneous, nonmagnetic, lossless dielectric is assumed. This is NOT a rectangular
//! PCB trace field solver and does not predict actual voltage, packet errors or compliance.
use std::f64::consts::PI;

const EPS0: f64 = 8.854_187_812_8e-12;
const MU0: f64 = 1.256_637_062_12e-6;
const C0: f64 = 299_792_458.0;

/// Geometry in metres; effective relative permittivity is dimensionless.
#[derive(Clone, Copy, Debug)]
pub struct Geometry {
    pub radius_m: f64,
    pub height_m: f64,
    pub separation_m: f64,
    pub length_m: f64,
    pub epsilon_r: f64,
    pub frequency_hz: f64,
}

/// Positive magnitude of off-diagonal Maxwell capacitance; positive external mutual inductance.
#[derive(Clone, Copy, Debug)]
pub struct Reference {
    pub mutual_capacitance_f_per_m: f64,
    pub mutual_inductance_h_per_m: f64,
    pub self_capacitance_f_per_m: f64,
    pub external_self_inductance_h_per_m: f64,
    pub electrical_length_wavelengths: f64,
}

pub fn evaluate(g: Geometry) -> Result<Reference, &'static str> {
    let values = [
        g.radius_m,
        g.height_m,
        g.separation_m,
        g.length_m,
        g.epsilon_r,
        g.frequency_hz,
    ];
    if values.iter().any(|x| !x.is_finite() || *x <= 0.0) || g.epsilon_r < 1.0 {
        return Err("all inputs must be finite and positive; epsilon_r must be >= 1");
    }
    // Conservative thin-wire limits, not a claimed accuracy bound.
    if g.radius_m > g.height_m / 10.0 || g.radius_m > g.separation_m / 10.0 {
        return Err("thin-wire reference requires radius <= height/10 and separation/10");
    }
    // Ignore end effects only for a sufficiently long uniform segment.
    if g.length_m < 10.0 * g.height_m.max(g.separation_m) {
        return Err("reference requires length >= 10 * max(height, separation)");
    }
    let electrical_length = g.length_m * g.frequency_hz * g.epsilon_r.sqrt() / C0;
    if !electrical_length.is_finite() || electrical_length > 0.1 {
        return Err("electrically long segment: lumped reference requires length <= wavelength/10");
    }

    // P = [[a,b],[b,a]] / (2*pi*epsilon), C = inv(P).
    // L_ext = mu/(2*pi) * [[a,b],[b,a]], from line-current images.
    let a = (2.0 * g.height_m / g.radius_m).ln();
    let b = 0.5 * (4.0 * (g.height_m / g.separation_m).powi(2)).ln_1p();
    let det = (a - b) * (a + b);
    let c_scale = 2.0 * PI * EPS0 * g.epsilon_r / det;
    let l_scale = MU0 / (2.0 * PI);
    let r = Reference {
        mutual_capacitance_f_per_m: c_scale * b,
        mutual_inductance_h_per_m: l_scale * b,
        self_capacitance_f_per_m: c_scale * a,
        external_self_inductance_h_per_m: l_scale * a,
        electrical_length_wavelengths: electrical_length,
    };
    if [
        r.mutual_capacitance_f_per_m,
        r.mutual_inductance_h_per_m,
        r.self_capacitance_f_per_m,
        r.external_self_inductance_h_per_m,
    ]
    .iter()
    .any(|v| !v.is_finite() || *v <= 0.0)
    {
        return Err("geometry outside numeric range");
    }
    Ok(r)
}
