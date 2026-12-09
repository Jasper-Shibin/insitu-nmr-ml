"""insitu_nmr: verify in-situ NMR-tube reactions from 1H time series.

The package is split into small modules, one per step of the workflow:

    io               read Bruker folders (raw FIDs or TopSpin-processed spectra)
    processing       FID -> spectrum: apodisation, Fourier transform, phase,
                     baseline, referencing
    integration      integrate ppm windows (e.g. aldehyde CHO, imine CH=N)
    timeseries       run the above over every spectrum in a reaction series
                     and turn integrals into conversion vs time
    kinetics         fit a simple rate law to conversion vs time
    shift_prediction placeholder for predicted 1H shifts of candidate products
    mixture_fit      fit predicted candidate spectra to a measured spectrum
    synthetic        make fake Bruker data so everything can be tested
                     without real spectra

See docs/WALKTHROUGH.md for a plain-language explanation.
"""

__version__ = "0.1.0"
