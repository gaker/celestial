use celestial_catalog::query::catalog::Catalog;

// The smallest of the three published catalog files, built from Gaia DR4: order 6, at most
// 100 stars per cell. data/ is not in git, so these tests are ignored. Download the file and
// run them with cargo test -p celestial-catalog -- --ignored.
const TEST_CATALOG: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/data/catalog-small.bin");

fn open_catalog() -> Catalog {
    Catalog::open(TEST_CATALOG)
        .unwrap_or_else(|e| panic!("Failed to open {TEST_CATALOG}: {e}. Download it first."))
}

// build-index checks the first, middle and last cells, so the middle one is not empty.
fn middle_pixel(catalog: &Catalog) -> u64 {
    catalog.header().npix / 2
}

#[test]
#[ignore = "reads data/catalog-small.bin, which is not in git"]
fn test_catalog_open() {
    let catalog = open_catalog();
    let header = catalog.header();

    assert_eq!(header.order, 6);
    assert_eq!(header.nside, 64);
    assert_eq!(header.npix, 49152);
    assert!(header.total_stars > 0);
    assert_eq!(header.epoch, 2017.5);
}

#[test]
#[ignore = "reads data/catalog-small.bin, which is not in git"]
fn test_stars_in_pixel() {
    let catalog = open_catalog();

    let stars = catalog.stars_in_pixel(middle_pixel(&catalog));
    assert!(!stars.is_empty(), "Expected non-empty pixel");

    for star in stars {
        assert!(star.ra >= 0.0 && star.ra < 360.0, "Invalid RA");
        assert!(star.dec >= -90.0 && star.dec <= 90.0, "Invalid Dec");
        assert!(star.mag >= 0.0 && star.mag < 30.0, "Invalid magnitude");
    }
}

#[test]
#[ignore = "reads data/catalog-small.bin, which is not in git"]
fn test_out_of_bounds_pixel() {
    let catalog = open_catalog();
    let header = catalog.header();

    let stars = catalog.stars_in_pixel(header.npix + 1000);
    assert_eq!(
        stars.len(),
        0,
        "Out of bounds pixel should return empty slice"
    );
}

#[test]
#[ignore = "reads data/catalog-small.bin, which is not in git"]
fn test_magnitude_sorting() {
    let catalog = open_catalog();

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
