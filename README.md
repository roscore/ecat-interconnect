# ecat-interconnect

Offline Rust workbench for exploring PCB interconnect and industrial Ethernet EMI
design sensitivity. No network or physical board operation is required.

```text
   board CAD / CAM        wire geometry (SI)
         |                       |
   local board viewer    analytic reference
         |                       |
   heuristic trends       C_m, L_m, lambda
         +-----------+-----------+
                     v
          compare design sensitivity
```

## Try it

Browser demo: run locally using the commands below. The public Pages deployment is not enabled by this candidate.

Run the included synthetic analytical reference:

```sh
gh repo clone roscore/ecat-interconnect
cd ecat-interconnect
cargo run -p ee_core --bin interconnect -- --demo
cargo run -p ee_core --bin interconnect -- 0.01 0.2 0.5 20 4 10
cargo test --workspace --locked
```

The CLI inputs are radius, ground height, center separation and length in mm,
relative permittivity, and frequency in MHz. Its output is mutual capacitance
(pF/m), external mutual inductance (nH/m), and length in wavelengths.
Compare otherwise identical geometries with different separation or height.

Build the browser app locally with Rust, the wasm32-unknown-unknown target and Trunk:

```sh
rustup target add wasm32-unknown-unknown
cargo install trunk --locked --version 0.22.1
trunk build --release
trunk serve
bash tools/privacy_check.sh
```

## Models and limits

The browser app supports KiCad, Gerber/Excellon and ZIP input, local-only
visualization, and a synthetic board. See [board guide](docs/board-model-guide.md)
for supported formats and the existing heuristic model. The frame-error estimate accounts for the common
PWM-burst phase of a frame and is checked against independent synthetic interval
quadrature; it is not a calibrated packet-error model.

The separate interconnect reference uses the method of images for two thin round
conductors above an infinite ideal ground plane in a homogeneous dielectric.
It is analytically checked against scalar reference values and the homogeneous
TEM matrix identity, not calibrated to measured boards. It does not solve
rectangular PCB traces, dielectric layering, losses, return discontinuities,
radiation, or packet errors. Conservative geometric and electrical-length
guards reject out-of-domain requests; these guards do not certify accuracy.

- MIT, Electromagnetic Field Theory, section 8.6 (web.mit.edu/6.013_book/www/chapter8/8.6.html)
- University of New Mexico, SUMMA note 150: parallel wires above a conducting plane (ece-research.unm.edu/summa/notes/SSN/note150.pdf)

This workbench is for comparative engineering intuition only. The baseline
browser estimates are heuristic; neither model is evidence of EMC compliance,
EtherCAT conformance, actual BER, safety, or certification. Use calibrated
measurements and qualified field solvers for engineering sign-off.

MIT license.
