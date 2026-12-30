// DR3 has a separate mirror and file layout in dr3.rs.
// ESA stores each DR4 table under its key prefix as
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

#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub(crate) enum Release {
    Dr3,
    Dr4,
}

impl Release {
    pub(crate) fn epoch(self) -> f64 {
        match self {
            Self::Dr3 => 2016.0,
            Self::Dr4 => 2017.5,
        }
    }

    pub(crate) fn base_url(self) -> &'static str {
        match self {
            Self::Dr3 => crate::dr3::BASE,
            Self::Dr4 => CDN_BASE,
        }
    }

    pub(crate) fn list(
        self,
        http: &crate::http::Downloader,
        table: GaiaTable,
        verbose: bool,
    ) -> anyhow::Result<Vec<crate::gaia_listing::RemoteFile>> {
        match (self, table) {
            (Self::Dr3, GaiaTable::Dr3Neighbourhood) => {
                anyhow::bail!("dr3-neighbourhood belongs to DR4. Select --catalog dr4")
            }
            (Self::Dr3, GaiaTable::GaiaSource) => crate::dr3::list(http),
            (Self::Dr4, _) => crate::gaia_listing::list_remote_files(http, table, verbose),
        }
    }
}

impl std::fmt::Display for Release {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Dr3 => "DR3",
            Self::Dr4 => "DR4",
        })
    }
}
