# celestial-catalog

A star catalog built from Gaia DR3 and Hipparcos, stored in one file that
you query by position without loading it into memory.

[![Crates.io](https://img.shields.io/crates/v/celestial-catalog)](https://crates.io/crates/celestial-catalog)
[![Documentation](https://docs.rs/celestial-catalog/badge.svg)](https://docs.rs/celestial-catalog)
[![License: MIT OR Apache-2.0](https://img.shields.io/crates/l/celestial-catalog)](https://github.com/gaker/celestial)

Plate solving and pointing runs both ask the same question:
which stars are within this radius of this position? Gaia DR3 holds more than
419 million stars brighter than magnitude 18.5, and even the largest pre-built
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
  search moves each star from the catalog epoch (J2016.0 for a catalog built
  by `forge`) to that date before
  it measures distance. `r.ra_deg` and `r.dec_deg` hold the moved position,
  and `r.star` holds the record as stored.
- **Quality flags.** Each `StarRecord` has a `flags` bitfield. The `FLAG_*`
  constants in `query::catalog` mark Hipparcos sources, whether proper
  motion and parallax are present, suspect RUWE or BP/RP excess, and Gaia
  duplicated sources.
- **Command-line tools.** `forge` builds a catalog from the survey files,
  and `query-catalog` searches one from the shell.

## Installation

As a library:

```toml
[dependencies]
celestial-catalog = "0.1"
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
J2016.0. They differ in the HEALPix order and in how many of the brightest
stars each pixel keeps:

| File                   | HEALPix order | Stars per pixel | Stars       | Size   |
|------------------------|---------------|-----------------|-------------|--------|
| `catalog-full.bin`     | 8             | 200             | 111,056,812 | 6.2 GB |
| `catalog-standard.bin` | 8             | 50              | 38,837,585  | 2.2 GB |
| `catalog-small.bin`    | 6             | 100             | 4,914,821   | 276 MB |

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
Total stars: 38837585
Epoch: J2016.0
Magnitude limit: 18.50
Average stars per pixel: 49.4
File size: 2187487736 bytes (2086.15 MB)
```

`search` takes RA and Dec as decimal degrees or sexagesimal (`18h36m56s`,
`18:36:56`, `+38d47m01s`, `-5:22:30`):

```text
$ query-catalog --catalog catalog-standard.bin search 83.633 22.014 --radius 0.5 --mag-max 12 --limit 3
   1:  3403822609273809792 RA=5ʰ 34ᵐ 14.7672ˢ Dec=+22° 5' 21.5805" Mag=11.05 Dist=0.1003° Source=GAIA
   2:  3403769901435462784 RA=5ʰ 34ᵐ 54.5520ˢ Dec=+21° 56' 44.7532" Mag=10.17 Dist=0.1109° Source=GAIA
   3:  3403768935066145024 RA=5ʰ 34ᵐ 14.4051ˢ Dec=+21° 54' 11.4804" Mag=11.23 Dist=0.1298° Source=GAIA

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

- **Gaia DR3**: European Space Agency (ESA) mission Gaia ([gaia.esa.int](https://www.cosmos.esa.int/gaia)), processed by the Gaia Data Processing and Analysis Consortium ([DPAC](https://www.cosmos.esa.int/web/gaia/dpac/consortium)). Gaia DR3 is licensed under [CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/). See the [Gaia credit page](https://gaia.aip.de/cms/credit/) for full citation requirements.
- **Hipparcos**: ESA Hipparcos and Tycho Catalogues (ESA, 1997). Public domain.

If you use the pre-built catalog in published work, please cite Gaia DR3 per ESA's guidelines.

## Build the catalog from source

Start with a pre-built file if you can. Building your own means
downloading 701 GB of Gaia CSV files, 3,386 of them, and needs about 800 GB
of disk in all, with the working files. The `forge` binary runs the
pipeline in five steps: download, ingest Gaia, ingest Hipparcos, merge and
index. Every subcommand takes `--verbose` (`-v`) and `--help`.

The ingest steps write to one working directory, and `merge` and
`build-index` read from it. The examples use `/path/to/workdir`.

### Step 1: Download Gaia DR3

```sh
forge download-gaia --output /path/to/gaia/dir
```

Optional flags: `--concurrency` (parallel downloads, default 4), `--retries`
(default 3), `--limit N` (download only the first N files) and
`--allow-partial-sky` (download even when ESA's listing leaves part of the
sky uncovered). A rerun skips
each file that `gaia_manifest.json` in `--output` records as downloaded with
the same size and ETag, so you can stop and resume the download. A local
file of the right size with no manifest entry, such as one fetched some other
way, is hashed and skipped if its MD5 matches ESA's `_MD5SUM.txt`. A file
that doesn't match is downloaded again.

Each file name gives the range of HEALPix level-8 pixels that the file
holds: `GaiaSource_AAAAAA-BBBBBB.csv.gz` holds pixels AAAAAA to BBBBBB, and
the 3,386 files cover pixels 0 to 786431 once each. Unless `--limit` is
given, `download-gaia` checks that the listed files cover the sky, and
stops if ESA's listing leaves a gap.

### Step 2: Ingest Gaia

```sh
forge ingest-gaia \
    --path /path/to/gaia/dir \
    --output /path/to/workdir \
    --mag-limit 18.5
```

`--mag-limit` defaults to 15.0. The pre-built catalog uses 18.5. Optional
flags: `--threads` (`-t`, default 0 for all cores) and `--no-concat`, which
keeps the per-file `gaia_part_*.bin` files and skips writing
`gaia_ingest.bin`.

Before it reads any file, ingest checks that the file names cover the sky
once, as in step 1. If a file is missing, it names the pixels that no file
covers and stops, so a missing file can't leave a hole in the finished
catalog. The join of the part files checks the part file names the same
way. To build from part of the sky, such as a `--limit` download, pass
`--allow-partial-sky`. With `--no-concat`, a gap is only a warning, and the
run that joins the parts checks them.

Ingest skips any input file whose `gaia_part_*.bin` file already exists in
`--output`, so an interrupted run picks up where it stopped. A finished run
deletes the part files. To change `--mag-limit` after an interrupted run,
delete the leftover `gaia_part_*.bin` files first, because ingest refuses to
join parts written with another limit. If any input file fails, ingest lists
it in `failed_files.log` and does not write `gaia_ingest.bin`.

Writes `gaia_ingest.bin`.

#### Choose a magnitude limit

Most applications don't need stars fainter than about 18.5, and the file
grows quickly past that. Each star takes 56 bytes. At `--mag-limit 18.5`,
ingest keeps more than 419 million Gaia stars and writes a file of about
23.5 GB. The
`--max-per-cell` cap in step 5 is what brings the final catalog down to the
sizes in the table above.

### Step 3: Ingest Hipparcos

```sh
forge ingest-hipparcos \
    --workdir /path/to/hipparcos/dir \
    --output /path/to/workdir \
    --mag-limit 7.5
```

The command moves Hipparcos positions to J2016.0, the Gaia DR3 epoch.
`--mag-limit` defaults to 7.0. The pre-built catalogs use 7.5, which keeps
23,270 Hipparcos stars. It reads `hip2.dat` (the Hipparcos new
reduction, van Leeuwen 2007) and `Hipparcos2BestNeighbour.csv` (the Gaia
cross-match) from `--workdir`. When a file is missing, it decompresses
`hip2.dat.gz` or `Hipparcos2BestNeighbour.csv.gz` from `--workdir`, and
downloads that `.gz` file only when it is missing too.

Writes `hipparcos_ingest.bin` and `hipparcos_shared_matches.bin`.

### Step 4: Merge

```sh
forge merge --workdir /path/to/workdir
```

Merges the two ingested catalogs and removes the second copy of each star
in both. The Gaia cross-match table links most Hipparcos stars to their
Gaia record. It has no entry for about 4,200 of the 23,270 stars at
`--mag-limit 7.5`, and merge pairs each of those with the nearest Gaia
record within 2″ whose G is at most 2.0 mag brighter or 1.0 mag fainter
than the star's Hp. That pairs about 4,100 of them. Of each pair, merge
keeps the Gaia record when it has a 5- or 6-parameter solution, and the
Hipparcos record otherwise. Writes `merged.bin`.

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

Each build took 72 to 97 seconds on a 16-core Mac, so trying another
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

## Contributing

See the [repository](https://github.com/gaker/celestial) for contribution guidelines.
