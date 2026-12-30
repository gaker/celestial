# Build a Catalog with forge

`forge` builds a catalog file from the Gaia DR4 and Hipparcos source
data. Use it when the [pre-built files](./get-a-catalog.md) don't fit: you
want a different magnitude limit, a different HEALPix order or cap, or a
catalog you built and checked yourself.

## Before you start

Choose how to read the 2,813 GaiaSource Parquet files.

- **Read columns from ESA** with `forge ingest-gaia --remote`. This
  fetches the footer and nine columns from each file and keeps only the
  resulting star records on disk. Allow about 100 GB of disk for a build
  at magnitude 18.5, including the 28 GB Hipparcos cross-match table.
- **Keep the full files** with `forge download-gaia`. This is useful for
  repeated builds with different magnitude limits or for working offline.
  The source files take 581 GB and the cross-match table takes 28 GB.
  Allow about 680 GB of disk including working files.

Both builds need about 70 GB of working space at magnitude 18.5. The Gaia
ingest and merged file are 23.3 GB each, and `build-index` writes a third
file of that size while it sorts. You can try several orders and caps
with the same merged file.

## The steps

Install `forge` with the `cli` feature, as [Get a Catalog
File](./get-a-catalog.md#install-the-command-line-tools) shows. The build
runs in five steps:

1. `download-gaia` fetches the table that links Hipparcos stars to Gaia
   DR4 and, optionally, the full GaiaSource files.
2. `ingest-gaia` reads GaiaSource locally or from ESA and keeps stars
   down to a magnitude limit.
3. `ingest-hipparcos` reads the Hipparcos catalog, links its stars to
   Gaia, and moves its positions to the Gaia epoch, J2017.5.
4. `merge` combines the two and drops the Gaia or Hipparcos copy of each
   star that's in both.
5. `build-index` sorts the stars into HEALPix cells, applies the cap and
   writes the catalog file.

The ingest steps write to one working directory, and `merge` and
`build-index` read from it. Every subcommand takes `--help` and
`--verbose` (`-v`). The examples use `/data/gaia` for the Gaia files,
`/data/hip` for the Hipparcos files and `/data/work` for the working
directory.

## Download Gaia DR4

Skip the first command if you plan to use `--remote`. Both workflows
need the second command for Hipparcos.

```sh
forge download-gaia --output /data/gaia/GaiaSource
forge download-gaia --table dr3-neighbourhood --output /data/gaia/Dr3Neighbourhood
```

The first command fetches the source catalog, and the second fetches
`Dr3Neighbourhood`, ESA's table that links each Gaia DR3 source to the
DR4 sources near it. `ingest-hipparcos` needs that table, because the
Hipparcos cross-match that ESA publishes still names Gaia DR3 sources.

`download-gaia` lists the files on ESA's server and downloads four at a
time. Change that with `--concurrency`. Each failed file is retried up to
three times (`--retries`), and `--limit 10` downloads only the first ten
files, which is enough to try the later steps on a patch of sky. Pass
`--allow-partial-sky` to `ingest-gaia` for such a patch.

The command records each verified file in `gaia_manifest.json` in the
output directory, so you can stop it and run it again: the rerun skips
every file that the manifest lists with the same size and ETag. If you got
the files some other way, there's no manifest. The command then hashes each
local file of the right size, skips the ones whose MD5 matches ESA's
`_MD5SUM.txt`, and adds them to the manifest. Hashing all 2,813 source
files reads the 581 GB once, which is limited by disk speed but takes far
less time than downloading it again. A file that doesn't match is
downloaded again.

The files keep ESA's layout under `--output`:
`data/region=0013/sector_001/GaiaSource_0013_001_002.parquet` is the
second file of region `0013`. A region is a HEALPix cell: the first
character is one of the 12 base cells, 0 to B, and each later digit picks
one of four cells at the next order. The 1,788 regions cover the sky
once. Unless you pass `--limit`, the command checks that ESA's listing
covers the sky that way and stops if it doesn't, because a listing cut
short would leave files out. `--allow-partial-sky` downloads such a
listing anyway.

## Ingest Gaia

Run this command to read directly from ESA.

```sh
forge ingest-gaia --remote --output /data/work --mag-limit 18.5
```

Each worker reads the Parquet footer to locate the columns and fetches
their compressed bytes with HTTP range requests. It checks the returned
byte ranges, file size and ETag against the listing. A server that
ignores a range request causes an error. Whole-file MD5 verification
requires a full download.

To try one file, add `--limit 1 --no-concat`. Rerun without those two
options to finish the sky. Keep `gaia_remote_sources.json` with the
parts so the next run can check that their source files haven't changed.
If you switch between remote and local input mid-build, use a separate
working directory.

Use the following command if you downloaded the full files.

```sh
forge ingest-gaia --path /data/gaia/GaiaSource --output /data/work --mag-limit 18.5
```

Local ingestion finds files anywhere under `--path`, so ESA's region
folders can stay as they are. Both commands keep stars down to G 18.5
and write them to `/data/work/gaia_ingest.bin`. The pre-built files used
18.5, which keeps 416 million stars. The default limit is 15.0. Each
half magnitude fainter adds a lot of stars, so pick the faintest limit
you need.

By default, the command runs one worker per core, capped at four workers
for remote input. Set `--threads` to change this. Each worker writes
a part file per input. The command joins them at the end and deletes
the parts. On a rerun, it checks each part's length, epoch and magnitude
limit before skipping the corresponding input. A file fails if one of
its rows has a `ref_epoch` other than J2017.5, since forge stores every
place at that epoch. If a file fails to
read, the command lists it in `failed_files.log` and
doesn't write `gaia_ingest.bin`, so a damaged download can't produce an
incomplete catalog.

Before it reads any file, the command checks the file names. If a
region is missing, it lists the order-6 HEALPix cells that no file covers
and stops:

```text
Error: The GaiaSource files in "/data/gaia/GaiaSource" do not cover the sky once. Each file holds part of a HEALPix region, and the 1,788 Gaia DR4 regions cover the order-6 pixels 00000-49151 once each:
  pixels 28711-28712 have no region
Add or remove files until they cover the sky once, then rerun. To build a catalog of part of the sky, pass --allow-partial-sky.
```

That gap is two neighbouring regions, three files and about 1.7 deg² of
sky. The check also reports a gap in a region's file numbers, but it
can't tell that a region's last file is missing. The manifest that
`download-gaia` keeps catches that. The
join at the end checks the part file names the same way, so part files
left over from another set of input files can't add a second copy of a
patch of sky. To build from part of the sky on purpose, pass
`--allow-partial-sky`. With `--no-concat`, a gap is only a warning,
because the run that joins the parts checks them. Neither flag allows a
file that appears twice or a region that overlaps another, since either
would put the same stars in the catalog twice.

To change the magnitude limit after an interrupted run, delete the
`gaia_part_*.bin` files first. They hold the old limit's stars, and the
join refuses parts with a different limit.

## Ingest Hipparcos

```sh
forge ingest-hipparcos --workdir /data/hip --dr3-neighbourhood /data/gaia/Dr3Neighbourhood \
    --output /data/work --mag-limit 7.5
```

Gaia has no usable astrometry for some of the brightest stars, so the
catalog takes them from Hipparcos. The command reads `hip2.dat`, the
Hipparcos new reduction (van Leeuwen 2007), and Gaia's Hipparcos
cross-match table `Hipparcos2BestNeighbour.csv` from `--workdir`. When a
file is missing, it downloads the compressed copy from CDS or ESA and
unpacks it, so the first run fetches about 11 MB.

ESA's cross-match links Hipparcos stars to Gaia DR3 sources, not DR4 ones,
so the command follows each link one step further through
`Dr3Neighbourhood`, to the DR4 source that ESA marks as the probable
match. That works for 96.8% of the stars with a DR3 link. A DR3 source
with no probable match, or more than one, leaves its star unlinked, and
`merge` pairs it by position instead.

The pre-built files used `--mag-limit 7.5`, which keeps 23,270 Hipparcos
stars, 18,398 of them linked to a DR4 source. The default is 7.0. The
command moves each star from the Hipparcos epoch, J1991.25, to J2017.5,
and writes `hipparcos_ingest.bin` and `hipparcos_shared_matches.bin` to
`--output`.

## Merge

```sh
forge merge --workdir /data/work
```

`merge` writes `merged.bin` with every star from both ingests, once. For a
star in both, it keeps the Gaia record when Gaia measured its parallax
and proper motion, and the Hipparcos record otherwise.

It finds most stars in both through the cross-match. The cross-match
gives no DR4 source for 4,872 of the 23,270 Hipparcos stars, so `merge`
pairs each of those by position. It takes the nearest Gaia record within
2″ whose G is at most 2.0 mag brighter or 1.0 mag fainter than the
star's Hp. Both places are at J2017.5. The limits come from these sources of
difference:

- **Position.** The Hipparcos place has moved 26.25 years from J1991.25.
  The catalog errors give 19 mas of uncertainty for the median star, but
  a binary's orbit curves its path, and an acceleration of 6.5 mas/yr²
  moves it 2.2″ off the straight line in that time. Of the stars the
  cross-match links, 99.995% are within 2″ of their Gaia place.
- **Magnitude.** Hp and G are different bands. G reaches further into the
  red, so a red giant's G is up to about 2 mag brighter than its Hp. G is
  fainter than Hp when Gaia splits a pair that Hipparcos measured as one
  star: each star of an equal pair is 0.75 mag fainter than both.

At the pre-built files' magnitude limits this pairs 4,776 stars. For 217
of them a second Gaia record also qualifies, usually the other star of a
pair, and that record stays. A Gaia record that two Hipparcos stars pick
is dropped, and both Hipparcos records stay, as for a Gaia source that
the cross-match gives to two stars. Another 36 stars keep both records,
because the two magnitudes differ by more than the limits allow, and 60
have no Gaia record within 2″.

## Build the index

`build-index` is where the three pre-built files differ. These are the
commands that made them, each from the same `merged.bin`:

```sh
forge build-index --workdir /data/work --output catalog-full.bin --healpix-order 8 --max-per-cell 200
forge build-index --workdir /data/work --output catalog-standard.bin --healpix-order 8 --max-per-cell 50
forge build-index --workdir /data/work --output catalog-small.bin --healpix-order 6 --max-per-cell 100
```

`--healpix-order` sets the grid: nside = 2^order, and the default is 8.
The largest order is 10, because above it the index grows past 805 MB and
wide cone searches fail. `--max-per-cell` keeps that many of the
brightest stars in each cell. Leave it out and every star is kept, which
at magnitude 18.5 gives a 23.5 GB file. [How the Catalog File
Works](./how-it-works.md#what-the-order-and-the-cap-trade) explains how to
choose the two.

The command prints its plan, then statistics about the result. This is
the end of the run that built `catalog-small.bin`:

```text
=== Index Statistics ===
HEALPix order: 6
nside: 64
npix: 49152
Epoch: J2017.5
Magnitude limit: 18.50
Total stars before cap: 416470338
Total stars after cap: 4915200
Stars removed by cap: 411555138
Cells at cap: 49152 / 49152 non-empty (100.0%)
Empty pixels: 0
Stars per pixel (non-empty): min=100, max=100, mean=100.0, median=100
Output file size: 276037696 bytes (0.26 GB)
Elapsed time: 117.70s

Validating output...
  Pixel 0: 100 stars verified
  Pixel 24576: 100 stars verified
  Pixel 49151: 100 stars verified
Validation passed.
Written "catalog-small.bin"
```

"Cells at cap" is the share of cells where the cap cut stars. In those
cells the catalog is shallower than the magnitude limit. Here every
cell was cut. The full file's build reports 46.1%, so more than half of
its cells keep every star to 18.5.

The command builds into a temporary file beside `--output`, opens it with
the library to check it, and only then renames it into place. A failed
build leaves an earlier catalog at that path untouched. The temporary
file is as large as `merged.bin`, so the output's disk needs that much
free space.

## Next steps

- To check the new file, run `query-catalog --catalog <file> info`, as
  [The query-catalog Command](./query-catalog.md#print-the-header) shows.
- To compare your file's depth with the pre-built ones, see [Choose a
  size](./get-a-catalog.md#choose-a-size).
