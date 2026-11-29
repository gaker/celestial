# celestial-pointing

`celestial-pointing` fits telescope pointing models to observations read from INDAT files. Each observation pairs a star's apparent RA/Dec with the mount's raw RA/Dec reading and the local sidereal time. The crate reduces the star places to observed hour angle and declination, evaluates an ordered list of model terms on top of the seven basic equatorial mount parameters, fits the floating coefficients by least squares, and reads and writes the fitted model as an OUTMOD file.

## Limitations

- Equatorial mounts only. The crate has no alt-azimuth mount model: alt-az basic terms and alt-az INDAT runs are not supported yet.
- Harmonic terms with result codes S, A and E (moves in azimuth, elevation and across the vertical circle) are rejected as unsupported terms.
