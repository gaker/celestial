use celestial_images::detect::{find_bright_stars_in_image, DetectionParams};
use celestial_images::formats::image::Image;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args_os().nth(1).ok_or("expected an image path")?;
    let image = Image::open(path)?;
    let stars = find_bright_stars_in_image(&image, &DetectionParams::default())?;

    println!("{} stars", stars.len());
    for star in stars.iter().take(5) {
        println!(
            "({:.2}, {:.2})  flux {:.3}  SNR {:.1}",
            star.x, star.y, star.flux, star.snr
        );
    }
    Ok(())
}
