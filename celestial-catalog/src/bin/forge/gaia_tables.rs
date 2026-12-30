// The Gaia DR4 tables forge reads. ESA stores each one under its key prefix as
// data/region=<region>/sector_<sector>/<file prefix><region>_<sector>_<n>.parquet, next to an
// _MD5SUM.txt that lists every file.

use crate::gaia_coverage::{Naming, DR3_NEIGHBOURHOOD_FILES, GAIA_SOURCE_FILES};

pub(crate) const CDN_BASE: &str = "https://cdn.gea.esac.esa.int/";
const BUCKET_URL: &str = "https://gaia-dr4.eu-1.cdn77-storage.com/";

#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub(crate) enum GaiaTable {
    // The source catalog: astrometry and photometry of each source.
    GaiaSource,
    // Links from DR3 sources to the DR4 sources near them, for the Hipparcos cross-match.
    Dr3Neighbourhood,
}

impl GaiaTable {
    pub(crate) fn key_prefix(self) -> &'static str {
        match self {
            GaiaTable::GaiaSource => "Gaia/gdr4/GaiaSource/",
            GaiaTable::Dr3Neighbourhood => "Gaia/gdr4/Cross_match/Dr3Neighbourhood/",
        }
    }

    pub(crate) fn naming(self) -> Naming {
        match self {
            GaiaTable::GaiaSource => GAIA_SOURCE_FILES,
            GaiaTable::Dr3Neighbourhood => DR3_NEIGHBOURHOOD_FILES,
        }
    }

    // The bucket listing of the table's data files, without a marker.
    pub(crate) fn listing_url(self) -> String {
        format!("{BUCKET_URL}?prefix={}data/", self.key_prefix())
    }

    pub(crate) fn md5_list_key(self) -> String {
        format!("{}_MD5SUM.txt", self.key_prefix())
    }
}
