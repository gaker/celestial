# Pointing Terms

A pointing model is a list of terms, and each term is one way a mount can be
built or set up wrong. Fitting tells you how big each error is. Choosing which
terms to fit is the part that takes judgment: too few and a real error is left
in the residuals, too many and the fit starts explaining noise. This page
describes each term and then how to choose.

Every term is a coefficient in arcseconds. `h` and `d` are the hour angle and
declination, and `Z` is the zenith distance. The formulas give each term's
effect on the pointing when the errors are small.

## The six basic terms

Almost every equatorial model starts with these six:

| Term | Error | Effect |
|------|-------|--------|
| `IH` | hour-angle index error: the zero point of the hour-angle encoder | dh = IH |
| `ID` | declination index error: the zero point of the declination encoder | dd = ID |
| `CH` | collimation error: the optical axis isn't square to the declination axis | dh = CH sec d |
| `NP` | the declination axis isn't square to the polar axis | dh = NP tan d |
| `ME` | the polar axis is too high or too low | dh = ME sin h tan d, dd = ME cos h |
| `MA` | the polar axis points east or west of the pole | dh = −MA cos h tan d, dd = MA sin h |

IH, CH and NP all move the telescope in hour angle, and they differ only in
how the move grows toward the pole: constant, sec d and tan d. To separate
them, the stars need a wide spread in declination. ME and MA are the polar
alignment errors, and [Polar Alignment](./polar-alignment.md) turns them into
adjustments.

## Flexure and other physical terms

These describe errors that have a known mechanical cause:

| Term | Error | Effect |
|------|-------|--------|
| `TF` | tube flexure, the tube sagging under gravity | the pointing drops by TF sin Z |
| `TX` | tube flexure that grows faster toward the horizon | the pointing drops by TX tan Z |
| `TX10` | TX with tan Z capped at its value at Z = 80° | as TX, limited near the horizon |
| `FLOP` | a constant drop, whatever the direction | the pointing drops by FLOP |
| `FO` | fork flexure | dd = FO cos h |
| `DAF` | declination axis flexure | dh = −DAF (sin φ tan d + cos φ cos h), φ the latitude |
| `HCES`, `HCEC` | the hour-angle encoder is off center | dh = HCES sin h, dh = HCEC cos h |
| `DCES`, `DCEC` | the declination encoder is off center | dd = DCES sin d, dd = DCEC cos d |
| `DNP` | NP that changes with hour angle | dh = DNP sin h tan d |
| `X2HC` | collimation that changes twice per turn of the polar axis | dh = X2HC cos 2h sec d |

TF and TX are the two common forms of flexure. Fit one of them, not both:
both grow from zero at the zenith, so the fit can barely tell them apart.

## Harmonic terms

Some errors have no tidy physical model: a periodic error in a gear, a cable
that drags at one end of the travel. Harmonic terms fit those with sines and
cosines. You build a harmonic's name from parts:

```text
H <result> <S|C><angle>[multiple] ...
```

The result code says what the term moves:

| Code | Moves | Like |
|------|-------|------|
| `H` | hour angle | IH |
| `D` | declination | ID |
| `X` | east-west, growing as sec d | CH |
| `P` | hour angle, growing as tan d | NP |
| `L` | as the polar axis azimuth does | MA |
| `U` | as the polar axis elevation does | ME |
| `Z` | down, toward the horizon | FLOP |

Then come one or more factors. `S` or `C` picks sine or cosine, and the angle
code picks its input: `H` hour angle, `D` declination, `A` azimuth, `Z` zenith
distance, `E` elevation or `Q` parallactic angle. A whole number after the
angle multiplies it, and `%` halves it.

| Name | Reads as |
|------|----------|
| `HDSH` | declination moves by HDSH · sin h |
| `HDCD6` | declination moves by HDCD6 · cos 6d |
| `HHSD` | hour angle moves by HHSD · sin d |
| `HDCH3CD8` | declination moves by HDCH3CD8 · cos 3h · cos 8d |
| `HHSH%` | hour angle moves by HHSH% · sin(h / 2) |

Harmonics usually come in sine and cosine pairs at the same frequency, such as
`HDSD` and `HDCD`, because you don't know the phase of a periodic error in
advance. The pair fits any phase.

## Order matters

The model applies its terms in the order they're listed, the way the errors
build up in the mount, from the encoders out to the sky. Each term is
evaluated at the place the terms before it produced. `USE` adds terms at the
end of the list. In an OUTMOD file, a term marked `&` is evaluated at the same
place as the term before it.

The six basic terms don't depend on where the telescope points, so their order
doesn't change the fit. Terms that do depend on it, such as TF and the
harmonics, see a slightly different place in a different order. On
`warp-astron.dat`, fitting `HDSD HDCD TF` after the six basic terms gives HDSD
−160.19 arcseconds. Putting them first gives −153.92, a difference well inside
the 19-arcsecond sigma. Keep the basic terms first, as automodel does, so the
other terms are evaluated close to where the telescope really points.

## Choose the terms

Start with the six basic terms and fit:

```text
*USE IH ID NP CH ME MA
*FIT
```

Then look at three things.

**Sigmas.** A term whose value is less than about two sigmas isn't measured by
this data. `MVET` ranks the terms by value over sigma and removes weak ones for
you. [Automodel and Vetting](./automodel.md) shows it.

**Residual plots.** A pattern in the residuals is an error the model doesn't
describe yet. On `warp-astron.dat`, the declination residuals of the six-term
fit swing with declination:

```text
*G D D

G D D
dD declination (arcsec)
+200 ┤
     │                                          ⢀   ⠠   ⢀      ⠄  ⡀
     │                                      ⢂              ⡀   ⠠⠁⢀
     │                             ⢀⠠⡄ ⠁⠠    ⢀⡀⢀  ⠂               ⠂
     │                             ⠠  ⠁⡀⢀ ⢀⢀ ⠐ ⡀
+100 ┤                                   ⠁  ⠄   ⠂
     │                                       ⠁⠠    ⠃ ⠁⢀  ⢀
     │                                            ⢀      ⠠⢀
     │                                       ⢀ ⡀ ⠐    ⢀
     │                                     ⠠⠄     ⠔⠂       ⠠⠐  ⢂
   0 ┤⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁⢄⠁ ⠁ ⠃ ⠃ ⠉⡀⠑⠐⠁⠐⠋⡀⡁⢀⠁ ⠁⠡⠁ ⠁ ⠁ ⠁ ⠁
     │                                ⠈ ⠂ ⠂       ⠐    ⠐         ⠄
     │                           ⢀     ⢀  ⠈
     │                          ⠐  ⡀     ⠐
     │                         ⠐ ⠘ ⠁       ⡀
-100 ┤                            ⠁
     │                                     ⠈   ⠐
     │                     ⠠ ⠂
     │                                                         ⠠
     │
-200 ┤
     └┬─────────┬──────────┬──────────┬─────────┬──────────┬──────────┬
     -90       -60        -30         0        30         60         90
                           declination (deg)
98 observations, scale 200 arcsec
```

Most stars south of the equator miss low, and most stars from +30° to +60° miss high. A
declination error that follows declination is a job for `HDSD` and `HDCD`:

```text
*USE HDSD HDCD
*FIT

       coeff       change     value    sigma

  1     IH         +7.173  +8519.73    9.001
  2     ID        +50.050  +7257.01   12.203
  3     NP        -92.668   -115.35   22.477
  4     CH         -5.126  -1239.89   10.042
  5     ME       +144.799    +11.28   20.803
  6     MA        +58.196   +122.58   15.861
  7     HDSD     -158.005   -158.01   18.445
  8     HDCD     -167.530   -167.53   19.667

Sky RMS =  65.58
Popn SD =  68.44

Observation #2 is a possible outlier candidate.
```

The Sky RMS drops from 109 to 66 arcseconds, and both new terms are about 8
sigma.

**What the other terms did.** ME went from −134 to +11 arcseconds, and NP from
−23 to −115. Over the stars observed, the harmonics and the basic terms
overlap, so the fit traded one for the other. The residuals got smaller, but
ME no longer reads as the polar axis error. That's the price of a flexible
model: the more terms you add, the less each physical term means on its own.
When you need a physical term's value, as for polar alignment, read it from a
model that doesn't have harmonics competing with it.

## How many stars you need

A fit needs more observations than floating terms, so that the PSD is defined.
That's a floor, not a target. Each star gives two residuals, and a model with a
dozen terms wants several dozen stars spread over the sky to measure them
well. On a German equatorial mount, take stars on both sides of the pier.

## Next steps

- To rank the terms and let the search add harmonics, read [Automodel and
  Vetting](./automodel.md).
- For the other residual plots, `G`, `GSCAT` and `GDIST`, see [The Command
  Shell](./shell.md#graphs).
