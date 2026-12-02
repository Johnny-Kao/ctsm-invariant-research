# Vionnet overburden area convention — research evidence

Upstream CTSM: 72209e4a87f606ad0fc7f150760b60ffadff9126.
The column-mean layer masses and accumulated burden must be converted to
snow-covered-area masses before the local overburden equation is evaluated.
The existing calculation of ice density already makes that conversion.
At unchanged local snow geometry and composition, changing the representation
fraction must not change the local overburden compaction rate.

References:
- Vionnet et al. (2012), section 3.4, equations 5–8,
  https://doi.org/10.5194/gmd-5-773-2012
- van Kampenhout et al. (2017), https://doi.org/10.1002/2017MS000988
- CTSM technical note, equations 2.8.31, 2.8.34–38 and 2.8.40:
  https://escomp.github.io/CTSM/tech_note/Snow_Hydrology/CLM50_Tech_Note_Snow_Hydrology.html
  The documented overburden expressions omit the fractional-area conversion
  despite the surrounding local-thickness convention. This discrepancy needs
  maintainer review, not an assumed documentation typo.
- https://github.com/ESCOMP/CTSM/pull/250 : ceta=358 was tuned to firn core observations.
  Retain this parameter and all other calibration constants.
- https://github.com/ESCOMP/CTSM/issues/4357 : confirms the mass/thickness convention;
  concerns SNICAR gradients, not this overburden call.
- https://github.com/ESCOMP/CTSM/issues/573 : separate melt compaction term.
- https://github.com/ESCOMP/CTSM/issues/4362 : separate wind drift term.

Native A/B evidence: https://github.com/Johnny-Kao/ctsm-invariant-research/actions/runs/46922728977
363-day NIWO matched cold-start sensitivity simulation; max absolute differences
13.34 cm snow depth, 47.58 mm SWE, 1.706 K soil temperature, 21.01 percentage
points FSNO. These are simulated differences, not observational skill improvements.
No equilibrated or multi-site validation yet. The earlier source-extracted
probe used ceta=250; this regression uses the official value 358 read by the
successful native GC. Do not generalize the 180 daily fractional FSNO values
to exact production call counts.

Scope: Vionnet only, matching the successfully tested native A/B change.
Anderson1976 and post-percolation thickness are separate candidates and are not
modified. The regression compiles the exact extracted production call and
kernel with a two-layer driver, not a complete pFUnit or native model test.
