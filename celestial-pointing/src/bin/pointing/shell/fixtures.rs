// Observations and a procedure library for the shell's tests.

// Synthetic observations: IH 300, ID -200, CH 100, ME -80, MA 1 arcsec
// and 1 arcsec noise, with one meridian flip.
pub(crate) const PROBE: &str = "probe: MA 1 arcsec, others large
:NODA
:EQUAT
+39 00 26.000 2026 4 21 20.55 761.74 228 0.6
12 22 00.0000 +20 00 00.000 00 22 12.4251 +160 01 50.938  10 22.000
11 11 00.0000 +60 00 00.000 23 11 07.4628 +120 02 18.794  10 23.000
08 54 00.0000 +45 00 00.000 08 54 28.5497 +45 04 31.266  10 24.000
07 25 00.0000 +10 00 00.000 07 25 28.5583 +10 04 49.738  10 25.000
09 38 00.0000 -05 00 00.000 09 38 27.3795 -04 54 39.111  10 26.000
06 27 00.0000 +30 00 00.000 06 27 28.3510 +30 04 21.884  10 27.000
08 16 00.0000 +70 00 00.000 08 16 35.6680 +70 04 04.281  10 28.000
";

pub(crate) const LIBRARY: &str = "! The live schedule's step for six stars or more.
PROC STEP
ECHO ON
LOSE
INDAT $1
USE IH ID NP CH ME MA
MVET 99
USE ID
FIT
ECHO OFF
RETURN

PROC BROKEN
FIT
FROB 1
FIT
RETURN
";
