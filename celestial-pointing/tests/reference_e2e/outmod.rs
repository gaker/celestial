use celestial_pointing::outmod::{format_outmod, parse_outmod};

use crate::common::data_path;

const OUTMODS: [&str; 18] = [
    "cgxl-automodel.dat",
    "cgxl-outmod.dat",
    "cgxl-with-suggested-harmonics.dat",
    "gem-28.dat",
    "warp-astron.dat",
    "cgxl/daf.dat",
    "cgxl/dcec.dat",
    "cgxl/dces.dat",
    "cgxl/DNP.dat",
    "cgxl/FO.dat",
    "cgxl/hcec.dat",
    "cgxl/HCES.dat",
    "cgxl/HDSD1.dat",
    "cgxl/HDSD2.dat",
    "cgxl/hdsh.dat",
    "cgxl/HDSH1-HDCH1.dat",
    "cgxl/HPCH.dat",
    "cgxl/tf.dat",
];

#[test]
#[ignore = "reads local data under tests/data"]
fn outmod_files_round_trip_byte_for_byte() {
    for name in OUTMODS {
        let path = data_path(&format!("outmods/{name}"));
        let text = std::fs::read_to_string(&path)
            .unwrap_or_else(|e| panic!("reading {}: {e}", path.display()));
        let model = parse_outmod(&text).unwrap_or_else(|e| panic!("{name}: {e}"));
        let written = format_outmod(&model).unwrap_or_else(|e| panic!("{name}: {e}"));
        // The writer ends every file with a newline; cgxl-outmod.dat has none.
        let expected = format!("{}\n", text.trim_end_matches('\n'));
        assert_eq!(written, expected, "{name}");
    }
}
