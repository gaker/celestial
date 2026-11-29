use celestial_pointing::run_params::{RunParams, RunWeather};

use crate::common::{assert_all_within, MaxDiff, Reference, ATMOSPHERE_RELATIVE_TOLERANCE};

fn run(temperature: f64, lapse: f64, pressure: Option<f64>, height: Option<f64>) -> RunParams {
    RunParams {
        latitude: 0.0,
        date: None,
        weather: RunWeather {
            temperature_c: Some(temperature),
            pressure_hpa: pressure,
            height_m: height,
            humidity: 0.5,
            wavelength_um: 0.55,
            lapse_rate: lapse,
        },
    }
}

#[test]
#[ignore = "reads local data under tests/data"]
fn site_pressure_and_height_estimates_match_reference() {
    let reference = Reference::read("atmosphere");
    let mut pressure = MaxDiff::relative(ATMOSPHERE_RELATIVE_TOLERANCE);
    let mut height_back = MaxDiff::relative(ATMOSPHERE_RELATIVE_TOLERANCE);
    for row in &reference.rows {
        let height = reference.value(row, "height_m");
        let temperature = reference.value(row, "temp_c");
        let lapse = reference.value(row, "lapse");
        let label = format!("h {height} T {temperature} lapse {lapse}");
        let ours = run(temperature, lapse, None, Some(height))
            .site_pressure()
            .expect("pressure estimate")
            .expect("pressure from height");
        let expected_pressure = reference.value(row, "pressure_hpa");
        pressure.add(&label, ours, expected_pressure);
        let back = run(temperature, lapse, Some(expected_pressure), None)
            .site_height()
            .expect("height estimate")
            .expect("height from pressure");
        height_back.add(&label, back, reference.value(row, "height_back_m"));
    }
    assert_eq!(reference.rows.len(), 48);
    assert_all_within(
        "atmosphere",
        &[("pressure_hpa", pressure), ("height_back_m", height_back)],
    );
}
