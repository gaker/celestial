# The query-catalog Command

`query-catalog` searches a catalog file from the shell. Use it to check a
file you've downloaded, to look up the stars around a target, or to feed
a list of stars to a script as JSON or CSV.

Install it with the `cli` feature, as [Get a Catalog
File](./get-a-catalog.md#install-the-command-line-tools) shows. Every
invocation names the catalog first, then a subcommand:

```text
query-catalog --catalog <path> <subcommand>
```

There are two subcommands: `info` prints the file's header, and `search`
runs a cone search.

## Print the header

```sh
query-catalog --catalog catalog-small.bin info
```

```text
HEALPix order: 6
nside: 64
npix: 49152
Total stars: 4915200
Epoch: J2017.5
Magnitude limit: 18.50
Average stars per pixel: 100.0
File size: 276037696 bytes (263.25 MB)
```

`npix` is the number of HEALPix cells, 12 × nside², and the epoch is the
date of every position in the file. The standard and full files print
order 8 and 786,432 cells. [How the Catalog File Works](./how-it-works.md)
explains the grid.

## Search around a position

`search` takes a right ascension and a declination, then options. This is
every star brighter than magnitude 4 within half a degree of Alcyone, in
the Pleiades:

```sh
query-catalog --catalog catalog-small.bin search 3h47m24s +24d07m00s --radius 0.5 --mag-max 4
```

```text
   1:    66714384142368256 RA=3ʰ 47ᵐ 29.1024ˢ Dec=+24° 6' 17.6977" Mag= 2.87 Dist=0.0227° Source=GAIA
   2:    66526127137440128 RA=3ʰ 49ᵐ 9.7674ˢ Dec=+24° 3' 11.4939" Mag= 3.61 Dist=0.4073° Source=GAIA
   3:    65283232316451328 RA=3ʰ 45ᵐ 49.6333ˢ Dec=+24° 22' 3.0803" Mag= 3.85 Dist=0.4376° Source=GAIA

Total results: 3
```

Results come nearest first. Each row has the source ID, the position, the
magnitude, the distance from the search center and where the record came
from. A row that says `HIPPARCOS` is a star whose Gaia record lacks a
parallax or proper motion, so the catalog keeps the Hipparcos record. It
carries the Gaia source ID when the cross-match found one, and its HIP
number negated when it didn't: Sirius, which Gaia doesn't measure, shows
as `-32349`.

RA and Dec take decimal degrees or sexagesimal. RA accepts `18h36m56s` or
`18:36:56`, and Dec accepts `+38d47m01s` or `-5:22:30`.

### Negative declinations

A declination such as `-5:23:28` starts with a dash, so the argument
parser reads it as a flag and stops:

```text
error: unexpected argument '-5' found

  tip: to pass '-5' as a value, use '-- -5'
```

Put the options first and the position after `--`. Here are the three
stars nearest the Trapezium in Orion:

```sh
query-catalog --catalog catalog-small.bin search --radius 0.2 --limit 3 -- 5h35m17s -5:23:28
```

```text
   1:  3017364063331140224 RA=5ʰ 35ᵐ 16.7333ˢ Dec=-5° 23' 25.2279" Mag= 9.98 Dist=0.0013° Source=GAIA
   2:  3017364063330718080 RA=5ʰ 35ᵐ 16.4689ˢ Dec=-5° 23' 22.9044" Mag= 4.98 Dist=0.0026° Source=GAIA
   3:  3017364063330465152 RA=5ʰ 35ᵐ 17.2596ˢ Dec=-5° 23' 16.5639" Mag= 6.60 Dist=0.0034° Source=GAIA

Total results: 3
```

## Move stars to a date

Positions in the file are at J2017.5. For a nearby star that's a long
time: Barnard's Star moves more than 10″ a year. `--date` moves every star
to 00:00 UTC on a calendar date before the search measures distances:

```sh
query-catalog --catalog catalog-small.bin search --radius 0.1 --mag-max 9 --date 2026-04-10 --raw 269.4482 4.7437
```

```text
   1:  4472832822427129472 RA=269.446207° Dec=+4.768990° Mag= 8.23 Dist=0.0254° Source=GAIA

Total results: 1
```

The search center is Barnard's Star's catalog place, and by 2026 the star
is 0.0254°, or 91″, away from it. `--epoch` does the same with a TT
Julian Date, such as `--epoch 2461140.5`. The two flags conflict, so pass
one or the other. `--raw` prints decimal degrees instead of sexagesimal.

## Get JSON or CSV

`--format json` and `--format csv` print the same fields for a script to
read:

```sh
query-catalog --catalog catalog-small.bin search --radius 0.2 --limit 2 --format json -- 5h35m17s -5:23:28
```

```text
[
  {
    "source_id": 3017364063331140224,
    "ra_deg": 83.81972198538219,
    "dec_deg": -5.390341082813274,
    "mag": 9.984656,
    "distance_deg": 0.0013480121729706146,
    "source": "GAIA"
  },
  {
    "source_id": 3017364063330718080,
    "ra_deg": 83.8186206023732,
    "dec_deg": -5.389695678925772,
    "mag": 4.9838147,
    "distance_deg": 0.0026184762200394465,
    "source": "GAIA"
  }
]
```

```sh
query-catalog --catalog catalog-small.bin search --radius 0.2 --limit 2 --format csv -- 5h35m17s -5:23:28
```

```text
source_id,ra_deg,dec_deg,mag,distance_deg,source
3017364063331140224,83.81972198538219,-5.390341082813274,9.984656,0.0013480121729706146,GAIA
3017364063330718080,83.8186206023732,-5.389695678925772,4.9838147,0.0026184762200394465,GAIA
```

In both formats, `ra_deg` and `dec_deg` are the moved position when you
pass `--date` or `--epoch`.

## Search options

| Flag | Default | Meaning |
|------|---------|---------|
| `--radius` | 1.0 | Search radius in degrees |
| `--mag-max` | none | Leave out stars fainter than this magnitude |
| `--limit` | none | Return at most this many stars, nearest first |
| `--date` | none | Move stars to 00:00 UTC on this `YYYY-MM-DD` date |
| `--epoch` | none | Move stars to this TT Julian Date |
| `--format` | `table` | `table`, `json` or `csv` |
| `--raw` | off | Print decimal degrees in the table instead of sexagesimal |
| `--timing` | off | Print how long the search took, to standard error |

`--timing` measures the search alone, not opening the file.

## Next steps

- To run the same searches from your own code, read [Search the Catalog
  from Rust](./search.md).
- To understand why a crowded field returns fewer faint stars than you
  expect, read [How the Catalog File Works](./how-it-works.md).
