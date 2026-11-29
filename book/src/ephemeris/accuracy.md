# Accuracy

How close are the built-in series to JPL's ephemeris? Between 1950 and 2050,
seen from the Earth's center, Mercury through Saturn are within about 30 mas
of DE432s. Uranus and Neptune are within 0.8″, Pluto within 3″, the Sun
within 2.3 mas and the Moon within 38 mas.

Most of that error belongs to the theories themselves. The rest comes from
truncation: the crate ships 83,780 of VSOP2013's 2,607,947 terms and 10,754
of ELP/MPP02's 35,901.

## How the series were cut

Each body is cut where the dropped terms move its direction, seen from the
Earth, by at most 10 mas over 1950 to 2050. Where the full theory already
misses JPL's ephemeris by more than that, the cut instead stays below the
theory's own error.

The 10 mas limit matches an error you already carry. The theories give
heliocentric velocities, and aberration computed from them is off by up to
11 mas (see [Conventions](./theories.md#conventions)).

## Measured against DE432s

Each body was compared with JPL's DE432s at 20,000 random TDB epochs from 1950
to 2050, the span DE432s covers. Both sides are geometric positions in ICRS,
and the Earth comes from `Vsop2013Earth`.

As seen from the Earth's center:

| Body    | Direction, max (mas) | Direction, 99% (mas) | Distance, max (km) |
|---------|---------------------:|---------------------:|-------------------:|
| Sun     |                  2.3 |                  1.7 |                0.8 |
| Moon    |                   38 |                   30 |              0.067 |
| Mercury |                  7.4 |                  3.9 |                2.9 |
| Venus   |                  6.9 |                  4.1 |                1.3 |
| Mars    |                   15 |                  7.1 |                3.1 |
| Jupiter |                   30 |                   27 |                 33 |
| Saturn  |                  6.8 |                  5.0 |                 24 |
| Uranus  |                  752 |                  679 |               2942 |
| Neptune |                  176 |                  155 |               1542 |
| Pluto   |                 3041 |                 2804 |              70976 |

For the planets and the Sun, the distance column is the error in range. The
Moon row is `ElpMpp02Moon::new()`, and its distance column is the largest
error in position. With `with_de405_fit()` the Moon row becomes 21 mas, 13 mas
and 0.036 km.

The Sun's error is the Earth's error, since the geocentric Sun is the negated
Earth. `Vsop2013Earth` is within 1.7 km of DE432s.

## Where the error comes from

This table compares heliocentric errors against DE432s. It sets the shipped
tables beside the full VSOP2013 series. The shipped columns use the same
20,000 epochs as the table above. The full-series column was measured at
2,000 epochs over the same span.

| Body                  | Shipped (km) | Shipped (mas) | Full series (mas) |
|-----------------------|-------------:|--------------:|------------------:|
| Mercury               |          3.3 |            14 |               4.9 |
| Venus                 |          1.0 |           1.8 |               1.0 |
| Earth-Moon barycenter |          1.7 |           2.3 |               1.0 |
| Mars                  |          4.5 |           4.3 |               3.2 |
| Jupiter               |          104 |            29 |                22 |
| Saturn                |           45 |           6.9 |               1.8 |
| Uranus                |        10354 |           749 |               562 |
| Neptune               |         4002 |           182 |               117 |
| Pluto                 |       115429 |          3122 |              2579 |

The bodies fall into three groups:

- **Mercury, Venus, Mars and Saturn** are cut at the 10 mas limit. Mercury
  looks worse here than from the Earth because it is so close to the Sun, so
  a small error in km is a large angle from the Sun's center.
- **Jupiter through Pluto** are cut where the dropped terms are smaller than
  the theory's own error. Keeping more terms would barely change their rows.
- **The Earth-Moon barycenter** is cut more finely than either rule asks.
  Every position seen from the Earth carries the Earth's error, so it pays to
  keep that error small.

For the Moon, the full series misses DE432s by 60 m with `new()` and by 21 m
with `with_de405_fit()`. The shipped table drops terms worth at most about
19 m, so it misses by the 67 m and 36 m in the first table.

Keeping more terms costs memory and speed. To make that trade differently, see
[Regenerating the Tables](./generators.md).

## Outside 1950–2050

DE432s spans only 1950 to 2050, so the numbers above say nothing about other
dates. Some dropped terms are secular, meaning they are multiplied by powers
of time, so expect the error to grow with distance from J2000. The date ranges
each theory accepts are far wider than the span measured here (see
[Date ranges](./theories.md#date-ranges)).

## Where next

- [JPL SPK Kernels](./spk.md): tighter positions, and barycentric ones.
- [Regenerating the Tables](./generators.md): change the thresholds and
  measure the result.
