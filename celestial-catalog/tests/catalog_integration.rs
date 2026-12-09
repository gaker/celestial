#![cfg(feature = "integration-tests")]

use celestial_catalog::query::catalog::Catalog;
use std::path::Path;

// The smallest of the three published catalog files, built from Gaia DR4: order 6, at most
// 100 stars per cell.
// data/ is not in git, so the tests skip when the file is absent.
const TEST_CATALOG: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/data/catalog-small.bin");

fn open_catalog() -> Option<Catalog> {
    if !Path::new(TEST_CATALOG).exists() {
        eprintln!("SKIP: catalog not found at {TEST_CATALOG}");
        return None;
    }
    Some(Catalog::open(TEST_CATALOG).expect("Failed to open catalog"))
}

// build-index checks the first, middle and last cells, so the middle one is not empty.
fn middle_pixel(catalog: &Catalog) -> u64 {
    catalog.header().npix / 2
}

#[test]
fn test_catalog_open() {
    let Some(catalog) = open_catalog() else {
        return;
    };
    let header = catalog.header();

    assert_eq!(header.order, 6);
    assert_eq!(header.nside, 64);
    assert_eq!(header.npix, 49152);
    assert!(header.total_stars > 0);
    assert_eq!(header.epoch, 2017.5);
}

#[test]
fn test_stars_in_pixel() {
    let Some(catalog) = open_catalog() else {
        return;
    };

    let stars = catalog.stars_in_pixel(middle_pixel(&catalog));
    assert!(!stars.is_empty(), "Expected non-empty pixel");

    for star in stars {
        assert!(star.ra >= 0.0 && star.ra < 360.0, "Invalid RA");
        assert!(star.dec >= -90.0 && star.dec <= 90.0, "Invalid Dec");
        assert!(star.mag >= 0.0 && star.mag < 30.0, "Invalid magnitude");
    }
}

#[test]
fn test_out_of_bounds_pixel() {
    let Some(catalog) = open_catalog() else {
        return;
    };
    let header = catalog.header();

    let stars = catalog.stars_in_pixel(header.npix + 1000);
    assert_eq!(
        stars.len(),
        0,
        "Out of bounds pixel should return empty slice"
    );
}

#[test]
fn test_magnitude_sorting() {
    let Some(catalog) = open_catalog() else {
        return;
    };

    let stars = catalog.stars_in_pixel(middle_pixel(&catalog));
    assert!(stars.len() > 1, "Need multiple stars to test sorting");

    for i in 1..stars.len() {
        assert!(
            stars[i].mag >= stars[i - 1].mag,
            "Stars not sorted by magnitude: {} >= {}",
            stars[i].mag,
            stars[i - 1].mag
        );
    }
}
