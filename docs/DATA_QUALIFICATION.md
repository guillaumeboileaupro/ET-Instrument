# Reference seismic data and physical qualification

[Janssens, Boileau et al. (2022), Phys. Rev. D 106, 042008](https://doi.org/10.1103/PhysRevD.106.042008), [arXiv:2206.06809v2](https://arxiv.org/abs/2206.06809), is the reference for correlated Newtonian noise.

- Homestake: [FDSN X6 (2014-2016)](https://www.fdsn.org/networks/detail/X6_2014/), DOI 10.7914/SN/X6_2014. Stations D2000 and E2000, about 405 m separation, depth about 610 m. The paper uses March 2015-December 2016, 100 s segments and 24 h averages. Inspect StationXML epochs and physical component orientations; calibrate to velocity in m/s, reject gaps and timing mismatches, then compute complex NS-NS and EW-EW CSDs. Restrict the comparison to the calibrated bandwidth (the reported response falls above 40 Hz).
- Terziet: geophones XPPNA and XIPOA, roughly 400 m separation, 2020-11-07 to 2020-12-05; 10 s segments and 4 h averages. Obtain the source campaign data and calibration, whose exact archive file identifiers remain unresolved. Do not substitute generic seismic noise spectra for the measured cross spectra.
- Instrument design: historical paper uses ET-D, whereas the [ET design curve repository](https://gitlab.et-gw.eu/pub/et-sensitivity-curves) evolves. Identify the exact design, curve revision, ASD/PSD and constituent channel before comparisons; do not silently use the newest curve to reproduce a 2022 result.

`newtonian_reference` converts calibrated one-sided velocity CSD to single-mass strain CSD: body-wave Eq. 6 and Rayleigh Eqs. 1-5. The conversion includes (2 pi f)^-2 from velocity to displacement and (2 pi f)^-4 from acceleration to displacement of the test mass. Signed complex phase is retained. The historical factor five estimates the magnitude of contributions at five coupling locations; it is not a physical 3x3 covariance. A full multi-channel site model requires correlated field and mirror coupling geometry, and PSD validation.

For the cyclic, co-located 60-degree triangle, the long-wavelength isotropic SGWB CSD is S0(f) Omega(f) Gamma, with S0=9 H0^2/(40 pi^2 f^3), Gamma_ii=1, Gamma_ij=-1/2. This removes arbitrary observable-power rescaling and is distinct from seismic CSD. It does not cover finite-arm or separated-site response.

**Status:** analytic reference operators only; no calibrated site time series have been processed. The acquisition pilot and physical reference comparisons remain open.
