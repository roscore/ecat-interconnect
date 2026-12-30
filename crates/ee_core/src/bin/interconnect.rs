//! Offline, generic interconnect reference CLI. No board or network interaction.
use ee_core::interconnect::{evaluate, Geometry};

fn run() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.as_slice() == ["--help"] || args.is_empty() {
        println!("Usage: interconnect <radius-mm> <height-mm> <separation-mm> <length-mm> <epsilon-r> <frequency-MHz>\n       interconnect --demo");
        return Ok(());
    }
    let inputs = if args.as_slice() == ["--demo"] {
        vec![0.01, 0.2, 0.5, 20.0, 4.0, 10.0]
    } else if args.len() == 6 {
        args.iter()
            .map(|s| s.parse::<f64>().map_err(|_| format!("invalid number: {s}")))
            .collect::<Result<Vec<_>, _>>()?
    } else {
        return Err("expected six numeric inputs or --demo".into());
    };
    let g = Geometry {
        radius_m: inputs[0] * 1e-3,
        height_m: inputs[1] * 1e-3,
        separation_m: inputs[2] * 1e-3,
        length_m: inputs[3] * 1e-3,
        epsilon_r: inputs[4],
        frequency_hz: inputs[5] * 1e6,
    };
    let r = evaluate(g)?;
    println!("Thin-wire analytical reference only (not PCB field solver or qualification)");
    println!(
        "mutual_capacitance_pF_per_m,{:.6}",
        r.mutual_capacitance_f_per_m * 1e12
    );
    println!(
        "mutual_inductance_nH_per_m,{:.6}",
        r.mutual_inductance_h_per_m * 1e9
    );
    println!(
        "electrical_length_wavelengths,{:.6}",
        r.electrical_length_wavelengths
    );
    Ok(())
}

fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(2);
    }
}
