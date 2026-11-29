use celestial_core::constants::DEG_TO_RAD;
use celestial_pointing::astrometry::RefractionModelKind;
use celestial_pointing::fit::FitOutcome;
use celestial_pointing::model::Model;
use celestial_pointing::polar_alignment::PolarAlignment;
use celestial_pointing::run_params::{RunParams, RunWeather};

const HEIGHTS_M: [f64; 12] = [
    0.0, 250.0, 500.0, 750.0, 1000.0, 1250.0, 1500.0, 1750.0, 2000.0, 2500.0, 3000.0, 4000.0,
];

// The manual's table of how far refraction lifts the celestial pole, in
// arcseconds rounded to 1", by latitude (deg) and height (HEIGHTS_M).
const TABLE: [(f64, [f64; 12]); 16] = [
    (85.0, [5., 5., 5., 5., 4., 4., 4., 4., 4., 4., 4., 3.]),
    (80.0, [10., 10., 9., 9., 9., 9., 8., 8., 8., 8., 7., 7.]),
    (
        75.0,
        [15., 15., 14., 14., 14., 13., 13., 13., 12., 12., 11., 10.],
    ),
    (
        70.0,
        [20., 20., 19., 19., 18., 18., 17., 17., 17., 16., 15., 14.],
    ),
    (
        65.0,
        [26., 25., 25., 24., 24., 23., 22., 22., 21., 20., 19., 17.],
    ),
    (
        60.0,
        [32., 31., 31., 30., 29., 28., 28., 27., 26., 25., 24., 22.],
    ),
    (
        55.0,
        [39., 38., 37., 36., 35., 34., 34., 33., 32., 30., 29., 26.],
    ),
    (
        50.0,
        [47., 46., 45., 43., 42., 41., 40., 39., 38., 36., 35., 31.],
    ),
    (
        45.0,
        [56., 54., 53., 52., 50., 49., 48., 47., 46., 43., 41., 37.],
    ),
    (
        40.0,
        [66., 65., 63., 62., 60., 59., 57., 56., 54., 52., 49., 45.],
    ),
    (
        35.0,
        [80., 78., 76., 74., 72., 70., 68., 67., 65., 62., 59., 53.],
    ),
    (
        30.0,
        [96., 94., 92., 89., 87., 85., 83., 81., 79., 75., 71., 65.],
    ),
    (
        25.0,
        [
            119., 116., 113., 110., 108., 105., 102., 100., 98., 93., 88., 80.,
        ],
    ),
    (
        20.0,
        [
            152., 148., 145., 141., 138., 134., 131., 128., 125., 118., 113., 102.,
        ],
    ),
    (
        15.0,
        [
            205., 200., 195., 190., 185., 181., 176., 172., 168., 160., 152., 138.,
        ],
    ),
    (
        10.0,
        [
            305., 298., 290., 283., 276., 270., 263., 257., 250., 238., 227., 206.,
        ],
    ),
];

fn empty_fit() -> FitOutcome {
    FitOutcome {
        model: Model::default(),
        residual_x: Vec::new(),
        residual_d: Vec::new(),
        rms: 0.0,
        psd: 0.0,
        iterations: 0,
        singular_values: Vec::new(),
    }
}

// The table does not state its atmosphere, and none tried reproduces it
// exactly: at 15 C with pressure estimated from height the mean difference is
// +0.18" but single cells differ by up to 5.4". Refraction scales with air
// density, so an unknown temperature of +-15 K moves the lift by about 5%.
// Each cell must agree within that fraction plus the table's 1" rounding;
// the largest measured difference is 65% of this limit for every model.
const TABLE_TEMPERATURE_C: f64 = 15.0;
const TABLE_RELATIVE_LIMIT: f64 = 0.05;
const TABLE_ROUNDING_ARCSEC: f64 = 0.5;

#[test]
#[ignore]
fn me_target_matches_the_manual_table() {
    let mut failures = Vec::new();
    for kind in [
        RefractionModelKind::Ciddor,
        RefractionModelKind::HohenkerkSinclair,
        RefractionModelKind::ClosedForm,
    ] {
        let mut largest = (0.0_f64, 0.0, 0.0);
        for (latitude, row) in TABLE {
            for (height, table) in HEIGHTS_M.iter().zip(row) {
                let run = RunParams {
                    latitude: latitude * DEG_TO_RAD,
                    date: None,
                    weather: RunWeather {
                        temperature_c: Some(TABLE_TEMPERATURE_C),
                        pressure_hpa: None,
                        height_m: Some(*height),
                        humidity: 0.5,
                        wavelength_um: 0.55,
                        lapse_rate: 0.0065,
                    },
                };
                let lift = -PolarAlignment::from_fit(&empty_fit(), &run, kind)
                    .expect("standard conditions give a target")
                    .me_target;
                let diff = lift - table;
                if diff.abs() > largest.0.abs() {
                    largest = (diff, latitude, *height);
                }
                if diff.abs() > TABLE_RELATIVE_LIMIT * table + TABLE_ROUNDING_ARCSEC {
                    failures.push(format!(
                        "{} at {latitude} deg, {height} m: lift {lift:.2}\", table {table}\"",
                        kind.keyword()
                    ));
                }
            }
        }
        println!(
            "{}: largest lift - table {:+.3}\" at latitude {} deg, height {} m",
            kind.keyword(),
            largest.0,
            largest.1,
            largest.2
        );
    }
    assert!(failures.is_empty(), "cells outside the limit: {failures:?}");
}
