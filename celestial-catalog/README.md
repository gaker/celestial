# celestial-catalog

A star catalog built from Gaia DR3 or DR4 and Hipparcos, stored in one file that
you query by position without loading it into memory.

[![Crates.io](https://img.shields.io/crates/v/celestial-catalog)](https://crates.io/crates/celestial-catalog)
[![Documentation](https://docs.rs/celestial-catalog/badge.svg)](https://docs.rs/celestial-catalog)
[![License: MIT OR Apache-2.0](https://img.shields.io/crates/l/celestial-catalog)](https://github.com/gaker/celestial)

Plate solving and pointing runs both ask the same question:
which stars are within this radius of this position? Gaia DR4 holds 416
million stars brighter than magnitude 18.5, and even the largest pre-built
catalog, 111 million of them, takes 6.2 GB, which is too much to parse at
startup. This crate sorts the stars into HEALPix pixels and memory-maps the
file, so a cone search reads only the pixels it touches.

```rust,ignore
use celestial_catalog::query::catalog::Catalog;
use celestial_catalog::query::cone::{cone_search, ConeSearchParams};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let catalog = Catalog::open("/path/to/catalog.bin")?;

    let results = cone_search(&catalog, &ConeSearchParams {
        ra_deg: 83.633,
        dec_deg: 22.014,
        radius_deg: 0.5,
        max_mag: Some(12.0),
        max_results: Some(100),
        epoch: None,
    })?;

    for r in &results {
        println!("{} mag={:.2} dist={:.4}°", r.star.source_id, r.star.mag, r.distance_deg);
    }
    Ok(())
}
```

Results come back sorted by distance from the center, nearest first.
`Catalog::open` checks the header and the whole pixel table, so a damaged
file fails there rather than partway through a search.

## What you get

- **Zero-copy reads.** `Catalog::stars_in_pixel` returns a `&[StarRecord]`
  that points into the memory map. Nothing is parsed or allocated per star.
- **Proper motion to your date.** Set `epoch` to a TT `JulianDate` and the
  search moves each star from the catalog epoch (J2017.5 for a catalog built
  by `forge`) to that date before
  it measures distance. `r.ra_deg` and `r.dec_deg` hold the moved position,
  and `r.star` holds the record as stored.
- **Quality flags.** Each `StarRecord` has a `flags` bitfield. The `FLAG_*`
  constants in `query::catalog` mark Hipparcos sources, whether proper
  motion and parallax are present, and suspect RUWE.
- **Command-line tools.** `forge` builds a catalog from the survey files,
  and `query-catalog` searches one from the shell.

## Installation

As a library:

```toml
[dependencies]
celestial-catalog = "0.5"
```

For the `forge` and `query-catalog` binaries, from a clone of the
repository:

```sh
cargo install --path celestial-catalog --features cli
```

or straight from GitHub:

```sh
cargo install --git https://github.com/gaker/celestial celestial-catalog --features cli
```

## Modules

| Module            | Contents                                                           |
|-------------------|--------------------------------------------------------------------|
| `query::catalog`  | `Catalog`, `StarRecord`, `CatalogHeader` and the `FLAG_*` bits     |
| `query::cone`     | `cone_search`, `ConeSearchParams` and `ConeSearchResult`           |
| `query::healpix`  | `ang2pix_nest`, `nside_and_npix` and `reduce_ra_deg`               |
| `query::quad`     | TAN projection and the four-star hashes the plate solver uses      |
| `query::validate` | `check_epoch`, which a catalog writer runs before it builds a file |

## Get a catalog

You can [download pre-built catalogs](https://www.dropbox.com/scl/fo/qfixpij6puo3wxo9k1lvq/AKSFVW_Dpoq-5rv5mudNY90?rlkey=j86pm4vsjs1ys5p3iwj3du0s7&st=g857gf1n&dl=0)
from Dropbox. Each one has a magnitude cutoff of 18.5 and positions at
J2017.5. They differ in the HEALPix order and in how many of the brightest
stars each pixel keeps:

| File                   | HEALPix order | Stars per pixel | Stars       | Size   |
|------------------------|---------------|-----------------|-------------|--------|
| `catalog-full.bin`     | 8             | 200             | 111,116,896 | 6.2 GB |
| `catalog-standard.bin` | 8             | 50              | 38,846,798  | 2.2 GB |
| `catalog-small.bin`    | 6             | 100             | 4,915,200   | 276 MB |

The [Star Catalog chapter](../book/src/catalog/get-a-catalog.md) of the
book helps you choose one.

This library reads catalog format version 2 only. Opening a version 1 file
fails with a message to rebuild it with `forge build-index`, because version
1 numbered the HEALPix pixels differently.

## Search from the command line

`query-catalog` takes the catalog path, then a subcommand. `info` prints the
header:

```text
$ query-catalog --catalog catalog-standard.bin info
HEALPix order: 8
nside: 256
npix: 786432
Total stars: 38846798
Epoch: J2017.5
Magnitude limit: 18.50
Average stars per pixel: 49.4
File size: 2188003664 bytes (2086.64 MB)
```

`search` takes RA and Dec as decimal degrees or sexagesimal (`18h36m56s`,
`18:36:56`, `+38d47m01s`, `-5:22:30`):

```text
$ query-catalog --catalog catalog-standard.bin search 83.633 22.014 --radius 0.5 --mag-max 12 --limit 3
   1:  3403822609273809792 RA=5ʰ 34ᵐ 14.7603ˢ Dec=+22° 5' 21.2256" Mag=11.07 Dist=0.1003° Source=GAIA
   2:  3403769901435462784 RA=5ʰ 34ᵐ 54.5519ˢ Dec=+21° 56' 44.7469" Mag=10.18 Dist=0.1109° Source=GAIA
   3:  3403768935066145024 RA=5ʰ 34ᵐ 14.4054ˢ Dec=+21° 54' 11.4677" Mag=11.25 Dist=0.1298° Source=GAIA

Total results: 3
```

`search` options:

| Flag        | Default | Meaning                                           |
|-------------|---------|---------------------------------------------------|
| `--radius`  | 1.0     | Search radius in degrees                          |
| `--mag-max` | none    | Leave out stars fainter than this                 |
| `--limit`   | none    | Return at most this many stars                    |
| `--epoch`   | none    | Move stars to this TT Julian Date                 |
| `--date`    | none    | Move stars to 00:00 UTC on this `YYYY-MM-DD` date |
| `--format`  | `table` | `table`, `json` or `csv`                          |
| `--raw`     | off     | Print decimal degrees instead of sexagesimal      |
| `--timing`  | off     | Print how long the query took                     |

`--epoch` and `--date` conflict. A negative declination looks like a flag
to the argument parser, so put the options first and the position after
`--`:

```sh
query-catalog --catalog catalog-standard.bin search --limit 3 -- 5h35m17s -5:23:28
```

## Data sources and attribution

The pre-built catalog is derived from:

- **Gaia DR4**: European Space Agency (ESA) mission Gaia ([gaia.esa.int](https://www.cosmos.esa.int/gaia)), processed by the Gaia Data Processing and Analysis Consortium ([DPAC](https://www.cosmos.esa.int/web/gaia/dpac/consortium)). ESA [distributes Gaia data](https://www.cosmos.esa.int/web/gaia-users/license) under [CC BY-NC 3.0 IGO](https://creativecommons.org/licenses/by-nc/3.0/igo/), which does not allow commercial use. For commercial use of Gaia data, see ESA's [terms and conditions](https://www.cosmos.esa.int/web/esdc/terms-and-conditions). The [Gaia credit page](https://gaia.aip.de/cms/credit/) gives the full citation requirements. The Hipparcos stars are linked to Gaia through the Gaia EDR3 Hipparcos2 best-neighbour table and the Gaia DR4 DR3-neighbourhood table.
- **Hipparcos**: the new reduction of the Hipparcos data, van Leeuwen 2007, A&A 474, 653 ([doi:10.1051/0004-6361:20078357](https://doi.org/10.1051/0004-6361:20078357)), from CDS catalogue I/311. Hipparcos is an ESA mission, and ESA's [terms and conditions](https://www.cosmos.esa.int/web/esdc/terms-and-conditions) ask for "Credit: ESA" on Hipparcos data.

If you use the pre-built catalog in published work, please cite Gaia DR4 per ESA's guidelines.

## Build the catalog from source

Forge defaults to DR4. For DR3, pass `--catalog=dr3` to `download-gaia`,
`ingest-gaia` and `ingest-hipparcos`. Skip the neighbourhood download and
omit `--dr3-neighbourhood`. Use separate source and working directories
for each release. See the [DR3 instructions](../book/src/catalog/forge.md#build-from-dr3)
for the Parquet mirror and example commands.

For DR4 at magnitude 18.5, allow about 100 GB of disk if you read GaiaSource
columns from ESA, or 680 GB if you keep the full Parquet files. The
`forge` binary runs the pipeline in five steps. Every subcommand takes
`--verbose` (`-v`) and `--help`.

The ingest steps write to one working directory, and `merge` and
`build-index` read from it. The examples use `/path/to/workdir`.

### Step 1: Download Gaia DR4

```sh
forge download-gaia --output /path/to/gaia/GaiaSource
forge download-gaia --table dr3-neighbourhood --output /path/to/gaia/Dr3Neighbourhood
```

The first command saves every row and just the nine columns forge reads.
Add `--complete` to keep all 581 GB of the original DR4 Parquet files.
Skip it if you plan to use `--remote` in step 2. The second command fetches
`Dr3Neighbourhood` (28 GB), which step 3 needs to link Hipparcos stars to
DR4. Files keep ESA's layout, `data/region=<region>/sector_<sector>/`.

Optional flags: `--concurrency` (parallel downloads, default 4), `--retries`
(default 3), `--limit N` (download only the first N files) and
`--allow-partial-sky` (download even when ESA's listing leaves part of the
sky uncovered). Rerun with the same output directory to resume using
`gaia_manifest.json`. Adding `--complete` upgrades reduced files in place.
Rerunning without it keeps any complete files. Forge checks reduced files
against a local SHA-256 and verifies complete DR4 files against ESA's MD5
when downloading them or adding them to the manifest.

Each file belongs to a HEALPix region named in its file name:
`GaiaSource_0013_001_002.parquet` is file 2 of region `0013`, a cell whose
first character is one of the 12 base cells (0 to B) and whose later digits
pick one of four cells at each finer order. The 1,788 regions cover the sky
once. Unless `--limit` is given, `download-gaia` checks that the listed
files cover the sky, and stops if ESA's listing leaves a gap.

### Step 2: Ingest Gaia

This command fetches the nine columns needed for ingestion.

```sh
forge ingest-gaia --remote --output /path/to/workdir --mag-limit 18.5
```

For a trial, add `--limit 1 --no-concat`. Keep `gaia_remote_sources.json`
with the parts when resuming. Remote ingestion checks the file size,
ETag and returned byte ranges. See the [forge guide](../book/src/catalog/forge.md)
for disk requirements and download options.

Use this command to read reduced or complete files saved in step 1.

```sh
forge ingest-gaia \
    --path /path/to/gaia/GaiaSource \
    --output /path/to/workdir \
    --mag-limit 18.5
```

`--mag-limit` defaults to 15.0. The pre-built catalog uses 18.5.
Set `--threads` (`-t`) to change the default of one worker per core,
capped at four for remote reads. The `--no-concat` flag
keeps the per-file `gaia_part_*.bin` files and skips writing
`gaia_ingest.bin`. Ingest finds the files anywhere under `--path`, and reads
only the nine columns it needs, so it goes through all 2.0 billion rows in
about a minute on a 16-core Mac.

Before it reads any file, ingest checks that the file names cover the sky
once, as in step 1. If a region is missing, it names the pixels that no file
covers and stops, so a missing file can't leave a hole in the finished
catalog. The join of the part files checks the part file names the same
way. To build from part of the sky, such as a `--limit` download, pass
`--allow-partial-sky`. With `--no-concat`, a gap is only a warning, and the
run that joins the parts checks them. Neither flag allows a file that appears
twice or a region that overlaps another.

Ingest skips input files with a valid `gaia_part_*.bin` file in
`--output`, so an interrupted run picks up where it stopped. A finished run
deletes the part files. To change `--mag-limit` after an interrupted run,
delete the leftover `gaia_part_*.bin` files first, because ingest refuses to
join parts written with another limit. If any input file fails, ingest lists
it in `failed_files.log` and does not write `gaia_ingest.bin`.

Writes `gaia_ingest.bin`.

#### Choose a magnitude limit

Most applications don't need stars fainter than about 18.5, and the file
grows quickly past that. Each star takes 56 bytes. At `--mag-limit 18.5`,
ingest keeps 416 million Gaia stars and writes a file of about 23.3 GB. The
`--max-per-cell` cap in step 5 is what brings the final catalog down to the
sizes in the table above.

### Step 3: Ingest Hipparcos

```sh
forge ingest-hipparcos \
    --workdir /path/to/hipparcos/dir \
    --dr3-neighbourhood /path/to/gaia/Dr3Neighbourhood \
    --output /path/to/workdir \
    --mag-limit 7.5
```

The command moves Hipparcos positions to J2017.5, the Gaia DR4 epoch.
`--mag-limit` defaults to 7.0. The pre-built catalogs use 7.5, which keeps
23,270 Hipparcos stars. It reads `hip2.dat` (the Hipparcos new
reduction, van Leeuwen 2007) and `Hipparcos2BestNeighbour.csv` (the Gaia
cross-match) from `--workdir`. When a file is missing, it decompresses
`hip2.dat.gz` or `Hipparcos2BestNeighbour.csv.gz` from `--workdir`, and
downloads that `.gz` file only when it is missing too.

The cross-match names Gaia DR3 sources, so the command links each one to
the DR4 source that `Dr3Neighbourhood` marks as its probable match. At
`--mag-limit 7.5` that links 18,398 of the 23,270 stars.

Writes `hipparcos_ingest.bin` and `hipparcos_shared_matches.bin`.

### Step 4: Merge

```sh
forge merge --workdir /path/to/workdir
```

Merges the two ingested catalogs and removes the second copy of each star
in both. The cross-match links most Hipparcos stars to their Gaia record.
It gives no DR4 source for 4,872 of the 23,270 stars at `--mag-limit 7.5`,
and merge pairs each of those with the nearest Gaia record within 2″ whose
G is at most 2.0 mag brighter or 1.0 mag fainter than the star's Hp. That
pairs 4,776 of them. Of each pair, merge keeps the Gaia record when Gaia
measured its parallax and proper motion, and the Hipparcos record
otherwise. Writes `merged.bin`.

### Step 5: Build the HEALPix index

```sh
forge build-index \
    --workdir /path/to/workdir \
    --output ./catalog-standard.bin \
    --healpix-order 8 \
    --max-per-cell 50
```

The three pre-built catalogs come from the same `merged.bin` with these
settings:

| File                   | `--healpix-order` | `--max-per-cell` |
|------------------------|-------------------|------------------|
| `catalog-full.bin`     | 8                 | 200              |
| `catalog-standard.bin` | 8                 | 50               |
| `catalog-small.bin`    | 6                 | 100              |

Each build took 94 to 118 seconds on a 16-core Mac, so trying another
order or cap doesn't mean repeating the earlier steps.

`--healpix-order` sets nside = 2^order. It defaults to 8 and is at most 10.
`--max-per-cell` caps the stars in each HEALPix pixel and keeps the
brightest. This trims dense regions along the galactic plane. Without it,
every star is kept. The build writes a temporary file as large as
`merged.bin` beside `--output`, so that disk needs the space.

## Features

- **`cli`**: builds the `forge` and `query-catalog` binaries. It adds clap,
  rayon, reqwest and other dependencies the library doesn't need.

## License

Licensed under either of:

- Apache License, Version 2.0
- MIT License

These licences cover the code. The pre-built catalog files are derived from Gaia data, which ESA distributes under CC BY-NC 3.0 IGO. See [Data sources and attribution](#data-sources-and-attribution).

## Contributing

See the [repository](https://github.com/gaker/celestial) for contribution guidelines.
