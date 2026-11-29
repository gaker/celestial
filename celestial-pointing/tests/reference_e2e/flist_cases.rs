// Which INDAT file, refraction and model produced each reference FLIST file,
// from the procedure files beside them (outmods/chain/chain.pro,
// outmods/seq/seq.pro, outmods/harm/harm.pro, outmods/steps/steps.pro,
// outmods/gem28/rmsgap/rmsgap.pro, synthetic/probes.pro, synthetic/runs.pro)
// and the notes of the Python port. Paths are relative to tests/data/flist/.

use crate::flist::{check_cases, flist_path, is_flist};

pub enum RefractionSource {
    // REFMODEL HS on the INDAT weather.
    Weather,
    // REFRACT with these constants in arcseconds.
    Constants(&'static str, &'static str),
}

pub enum ModelSource {
    // INMOD this file; the reference applied it with FIX and FIT, or FIT
    // from a converged model, which changed no coefficient.
    Inmod(String),
    // USE these terms and FIT from zero.
    Fit(&'static str),
}

pub struct Case {
    pub flist: String,
    pub indat: String,
    pub refraction: RefractionSource,
    pub model: ModelSource,
    // Arcseconds.
    pub tolerance: f64,
    // Compare only which observations are listed and their flags.
    pub rows_only: bool,
}

const CGXL: &str = "pointing-data/cgx-l-data.dat";
const GEM28: &str = "pointing-data/gem-28.dat";
// The constants solved from the reference program's OUTDAT star places of
// the Paramount run, which it does not print to more digits elsewhere.
const PARAMOUNT_REFRACTION: RefractionSource =
    RefractionSource::Constants("52.82091752", "-0.06432787");

// The tolerances the Python port's tests used for these files; files it did
// not test take the one of their group.
const CGXL_TOLERANCE: f64 = 2e-3;
const SIX_TERM_TOLERANCE: f64 = 1.5e-3;
const FLOP_FIT_TOLERANCE: f64 = 0.03;
const PARAMOUNT_TOLERANCE: f64 = 1e-3;
const SYNTHETIC_TOLERANCE: f64 = 3e-3;

// The reference files with no case, and why.
pub const UNPAIRED: [(&str, &str); 10] = [
    (
        "outmods/cgxl/new/hhsh-flist-txt.dat",
        "cgx-l, dR rms 198.32: no OUTMOD file has its coefficients",
    ),
    (
        "outmods/gem28/7-flist.txt",
        "gem-28, dR rms 472.10: no OUTMOD file has its coefficients",
    ),
    (
        "outmods/gem28/rmsgap/m8-flist.txt",
        "written after FIT N, which lists residuals with no model applied (dR rms 15709)",
    ),
    (
        "synthetic/tx-low-flist.txt",
        "72 records from an earlier tx-low.dat, since regenerated with 48 kept stars",
    ),
    (
        "outmods/harm/out/s-last-flist.txt",
        "HSSH: harmonic result code S is not supported",
    ),
    (
        "outmods/harm/out/s-chain-flist.txt",
        "HSSH: harmonic result code S is not supported",
    ),
    (
        "outmods/harm/out/a-last-flist.txt",
        "HASH: harmonic result code A is not supported",
    ),
    (
        "outmods/harm/out/a-chain-flist.txt",
        "HASH: harmonic result code A is not supported",
    ),
    (
        "outmods/harm/out/e-last-flist.txt",
        "HESH: harmonic result code E is not supported",
    ),
    (
        "outmods/harm/out/e-chain-flist.txt",
        "HESH: harmonic result code E is not supported",
    ),
];

fn inmod(flist: impl Into<String>, indat: &str, model: impl Into<String>, tolerance: f64) -> Case {
    Case {
        flist: flist.into(),
        indat: indat.into(),
        refraction: RefractionSource::Weather,
        model: ModelSource::Inmod(model.into()),
        tolerance,
        rows_only: false,
    }
}

// outmods/chain, seq and harm: fixed models on the cgx-l readings, each in
// m/<name>.dat with its FLIST in out/<name>-flist.txt.
fn cgxl_probe_cases() -> Vec<Case> {
    let chain = [
        "mema-hces",
        "mame-hces",
        "hces-early",
        "flop-hces",
        "hces-flop",
        "flop-hdsd",
        "flop-par-hces",
        "tf-hces",
    ];
    let seq = ["np-hdsd", "npch-hces", "chnp-hces", "big"];
    let harm = [
        "l-last", "l-chain", "u-last", "u-chain", "z-last", "z-chain", "px-chain", "in-sa",
        "in-ca", "in-sz", "in-cz", "in-se", "in-ce", "in-sq", "in-cq",
    ];
    let groups = [
        ("chain", &chain[..]),
        ("seq", &seq[..]),
        ("harm", &harm[..]),
    ];
    groups
        .iter()
        .flat_map(|(group, names)| {
            names.iter().map(move |name| {
                inmod(
                    format!("outmods/{group}/out/{name}-flist.txt"),
                    CGXL,
                    format!("outmods/{group}/m/{name}.dat"),
                    CGXL_TOLERANCE,
                )
            })
        })
        .collect()
}

// Fits the reference program made on cgx-l, with the OUTMOD file it wrote
// at the same coefficients.
fn cgxl_fit_cases() -> Vec<Case> {
    let mut cases = vec![
        inmod(
            "6-term-flist.txt",
            CGXL,
            "outmods/cgxl-outmod.dat",
            SIX_TERM_TOLERANCE,
        ),
        inmod(
            "cgxl-flist.txt",
            CGXL,
            "outmods/cgxl/tf.dat",
            CGXL_TOLERANCE,
        ),
        inmod("cgxl-auto.flist.txt", CGXL, "cgxl-auto.dat", CGXL_TOLERANCE),
        inmod(
            "outmods/cgxl/new/1-flist.txt",
            CGXL,
            "outmods/cgxl/new/1.dat",
            FLOP_FIT_TOLERANCE,
        ),
        inmod(
            "outmods/gem28/rmsgap/c6-flist.txt",
            CGXL,
            "outmods/cgxl-outmod.dat",
            CGXL_TOLERANCE,
        ),
        inmod(
            "outmods/gem28/rmsgap/c7-flist.txt",
            CGXL,
            "outmods/cgxl/new/1.dat",
            CGXL_TOLERANCE,
        ),
    ];
    for k in 2..=4 {
        cases.push(inmod(
            format!("outmods/cgxl/new/{k}-flist.txt"),
            CGXL,
            format!("outmods/cgxl/new/{k}.dat"),
            CGXL_TOLERANCE,
        ));
    }
    for name in ["hces", "tf", "fo"] {
        cases.push(inmod(
            format!("outmods/steps/{name}-10-flist.txt"),
            CGXL,
            format!("outmods/steps/{name}-10.dat"),
            CGXL_TOLERANCE,
        ));
    }
    cases
}

fn other_run_cases() -> Vec<Case> {
    vec![
        inmod(
            "outmods/steps/hhsh-10-flist.txt",
            GEM28,
            "outmods/steps/hhsh-10.dat",
            CGXL_TOLERANCE,
        ),
        inmod(
            "outmods/gem28/rmsgap/6-flist.txt",
            GEM28,
            "outmods/gem-28.dat",
            CGXL_TOLERANCE,
        ),
        inmod(
            "outmods/gem28/hhsh-flist.txt",
            GEM28,
            "outmods/gem28/hhsh.dat",
            CGXL_TOLERANCE,
        ),
        inmod(
            "outmods/gem28/automodel-flist.txt",
            GEM28,
            "outmods/gem28/automodel.dat",
            CGXL_TOLERANCE,
        ),
        inmod(
            "outmods/warp-automodel-flist.txt",
            "pointing-data/warp-astron.dat",
            "outmods/warp-automodel.dat",
            CGXL_TOLERANCE,
        ),
        Case {
            refraction: PARAMOUNT_REFRACTION,
            ..inmod(
                "outmods/paramount-auto-flist.txt",
                "pointing-data/paramount.dat",
                "outmods/paramount-auto.dat",
                PARAMOUNT_TOLERANCE,
            )
        },
        Case {
            flist: "outmods/paramount/flist.txt".into(),
            indat: "pointing-data/paramount.dat".into(),
            refraction: PARAMOUNT_REFRACTION,
            model: ModelSource::Fit("IH ID NP CH ME MA"),
            tolerance: PARAMOUNT_TOLERANCE,
            rows_only: false,
        },
    ]
}

fn synthetic(flist: String, indat: &str, model: String) -> Case {
    inmod(flist, indat, model, SYNTHETIC_TOLERANCE)
}

// synthetic/probes.pro: fixed models from synthetic/m on synthetic INDAT
// files, with FLISTs in synthetic/out; synthetic/runs.pro: fits.
fn synthetic_cases() -> Vec<Case> {
    let models = [
        "zero", "ih", "flop", "tf", "tx", "ihflop", "chflop", "maflop", "meflop", "ch", "np", "ma",
        "me",
    ];
    let mut cases = Vec::new();
    for data in ["probe", "probe0", "probeh", "probed"] {
        for model in models {
            cases.push(synthetic(
                format!("synthetic/out/{data}-{model}.txt"),
                &format!("synthetic/{data}.dat"),
                format!("synthetic/m/{model}.dat"),
            ));
        }
    }
    let scaling = [
        "ma1800flop",
        "ma7200flop",
        "maflop500",
        "maflop2000",
        "me7200flop",
        "ch7200flop",
    ];
    for model in scaling {
        cases.push(synthetic(
            format!("synthetic/out/probe0-{model}.txt"),
            "synthetic/probe0.dat",
            format!("synthetic/m/{model}.dat"),
        ));
    }
    for model in ["tx600", "tx10-600"] {
        cases.push(synthetic(
            format!("synthetic/out/tx10-{model}.txt"),
            "synthetic/tx10.dat",
            format!("synthetic/m/{model}.dat"),
        ));
    }
    let limits = [
        ("edge", "edge"),
        ("edge-low", "edge-low"),
        ("edge-mount", "edge-mount"),
        ("edge-mount-mask1", "edge-mount"),
        ("edge-allsky", "edge-allsky"),
        ("zenith", "zenith"),
        ("pole", "pole"),
        ("pole-edge", "pole-edge"),
    ];
    for (flist, data) in limits {
        let mut case = synthetic(
            format!("synthetic/out/{flist}.txt"),
            &format!("synthetic/{data}.dat"),
            "synthetic/m/zero.dat".into(),
        );
        // The run setup for edge.txt is unknown, so its residuals and
        // places are not compared.
        case.rows_only = flist == "edge";
        cases.push(case);
    }
    // flop-flist.txt and flow-outmod.dat were written before the fit had
    // converged, both at the same coefficients.
    for (flist, model) in [
        ("flop", "flow"),
        ("flop-noise", "flop-noise"),
        ("flop-refraction", "flop-refraction"),
        ("tx-low-tx", "tx-low-tx"),
        ("tx-low-tx10", "tx-low-tx10"),
    ] {
        let data = if flist.starts_with("tx-low") {
            "tx-low"
        } else {
            flist
        };
        let mut case = synthetic(
            format!("synthetic/{flist}-flist.txt"),
            &format!("synthetic/{data}.dat"),
            format!("synthetic/{model}-outmod.dat"),
        );
        if flist == "flop-refraction" {
            case.refraction = PARAMOUNT_REFRACTION;
        }
        cases.push(case);
    }
    cases
}

#[test]
#[ignore = "reads local data under tests/data"]
fn cgxl_probe_flists_match_reference() {
    check_cases(&cgxl_probe_cases());
}

#[test]
#[ignore = "reads local data under tests/data"]
fn cgxl_fit_flists_match_reference() {
    check_cases(&cgxl_fit_cases());
}

#[test]
#[ignore = "reads local data under tests/data"]
fn gem28_warp_paramount_flists_match_reference() {
    check_cases(&other_run_cases());
}

#[test]
#[ignore = "reads local data under tests/data"]
fn synthetic_flists_match_reference() {
    check_cases(&synthetic_cases());
}

fn flist_files(dir: &std::path::Path, root: &std::path::Path, found: &mut Vec<String>) {
    let entries = std::fs::read_dir(dir).unwrap_or_else(|e| panic!("{}: {e}", dir.display()));
    for entry in entries {
        let path = entry.expect("directory entry").path();
        if path.is_dir() {
            flist_files(&path, root, found);
        } else if is_flist(&path) {
            let relative = path.strip_prefix(root).expect("under the root");
            found.push(relative.to_string_lossy().into_owned());
        }
    }
}

// Every FLIST file copied from the source tree has a case or a reason.
#[test]
#[ignore = "reads local data under tests/data"]
fn every_reference_flist_is_paired_or_explained() {
    let root = flist_path("");
    let mut found = Vec::new();
    flist_files(&root, &root, &mut found);
    let cases: Vec<Case> = [
        cgxl_probe_cases(),
        cgxl_fit_cases(),
        other_run_cases(),
        synthetic_cases(),
    ]
    .into_iter()
    .flatten()
    .collect();
    let mut known: Vec<&str> = cases.iter().map(|c| c.flist.as_str()).collect();
    known.extend(UNPAIRED.iter().map(|(flist, _)| *flist));
    found.sort();
    known.sort();
    println!(
        "{} FLIST files: {} cases, {} unpaired",
        found.len(),
        cases.len(),
        UNPAIRED.len()
    );
    assert_eq!(found, known);
}
