use ee_core::interconnect::{evaluate, Geometry};
fn demo() -> Geometry {
    Geometry {
        radius_m: 1e-5,
        height_m: 2e-4,
        separation_m: 5e-4,
        length_m: 2e-2,
        epsilon_r: 4.0,
        frequency_hz: 1e7,
    }
}

#[test]
fn known_geometry_from_independent_analytic_logs() {
    let r = evaluate(demo()).unwrap();
    // a=ln(40)=3.688879454; b=ln(sqrt(41)/5)=0.247348121.
    let a = 3.6888794541139363;
    let b = 0.2473481209180535;
    let eps = 8.8541878128e-12 * 4.0;
    let cm = 2.0 * std::f64::consts::PI * eps * b / (a * a - b * b);
    assert!((r.mutual_capacitance_f_per_m / cm - 1.0).abs() < 1e-9);
    assert!((r.mutual_inductance_h_per_m / (2e-7 * b) - 1.0).abs() < 1e-8);
}

#[test]
fn maxwell_matrix_and_tem_duality() {
    let r = evaluate(demo()).unwrap();
    let c = r.self_capacitance_f_per_m;
    let cm = r.mutual_capacitance_f_per_m;
    let l = r.external_self_inductance_h_per_m;
    let lm = r.mutual_inductance_h_per_m;
    assert!(c > cm && l > lm);
    // In a homogeneous dielectric, L'C' = mu*eps*I.
    let target = 1.25663706212e-6 * 8.8541878128e-12 * 4.0;
    assert!(((l * c - lm * cm) / target - 1.0).abs() < 1e-13);
    assert!(((lm * c - l * cm) / target).abs() < 1e-13);
}

#[test]
fn spacing_and_dielectric_sensitivity() {
    let g = demo();
    let r = evaluate(g).unwrap();
    let wide = evaluate(Geometry {
        separation_m: g.separation_m * 2.0,
        ..g
    })
    .unwrap();
    let eps = evaluate(Geometry {
        epsilon_r: 2.0 * g.epsilon_r,
        ..g
    })
    .unwrap();
    assert!(wide.mutual_capacitance_f_per_m < r.mutual_capacitance_f_per_m);
    assert!(wide.mutual_inductance_h_per_m < r.mutual_inductance_h_per_m);
    assert_eq!(eps.mutual_inductance_h_per_m, r.mutual_inductance_h_per_m);
    assert!((eps.mutual_capacitance_f_per_m / r.mutual_capacitance_f_per_m - 2.0).abs() < 1e-12);
}

#[test]
fn rejects_outside_declared_domain() {
    let g = demo();
    for bad in [
        Geometry {
            radius_m: f64::NAN,
            ..g
        },
        Geometry { height_m: 0.0, ..g },
        Geometry {
            radius_m: g.height_m / 2.0,
            ..g
        },
        Geometry {
            length_m: g.separation_m,
            ..g
        },
        Geometry {
            length_m: 10.0,
            ..g
        },
        Geometry {
            epsilon_r: 0.5,
            ..g
        },
    ] {
        assert!(evaluate(bad).is_err());
    }
}
