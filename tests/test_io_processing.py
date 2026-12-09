import numpy as np

from insitu_nmr import io, processing, synthetic


def test_finds_experiments_in_numeric_order(series):
    folder, truth = series
    exps = io.find_experiments(folder)
    assert [int(e.name) for e in exps] == list(range(1, len(truth) + 1))


def test_acquisition_times_are_5_min_apart(series):
    folder, _ = series
    exps = io.find_experiments(folder)
    t0 = io.acquisition_time(io.read_fid(exps[0])[0])
    t1 = io.acquisition_time(io.read_fid(exps[1])[0])
    assert (t1 - t0).total_seconds() == 300


def test_peaks_land_at_the_right_ppm(series):
    folder, _ = series
    dic, fid = io.read_fid(folder / "8")
    ppm, spec = processing.process_fid(dic, fid, ref_ppm=0.0)
    for expected in (10.00, 8.45, 0.00):
        sel = np.abs(ppm - expected) < 0.1
        found = ppm[sel][np.argmax(spec[sel])]
        assert abs(found - expected) < 0.005


def test_auto_phase_recovers_known_error():
    fid = synthetic.simulate_fid({"benzaldehyde": 1.0, "TMS": 0.05}, p0_error_deg=40,
                                 rng=np.random.default_rng(1))
    dic = {"acqus": {"SW_h": synthetic.SW_HZ, "SFO1": synthetic.SFO1,
                     "O1": synthetic.O1P * synthetic.SFO1, "GRPDLY": 0,
                     "DECIM": 1, "DSPFVS": 20}}
    _, spec = processing.fid_to_spectrum(dic, fid)
    p0, p1 = processing.auto_phase(spec)
    assert abs(((p0 + 40) + 180) % 360 - 180) < 2     # undoes the +40 degree error
    assert abs(p1) < 2


def test_baseline_correction_removes_offset():
    ppm = np.linspace(12, -2, 4000)
    peak = 100 / (1 + ((ppm - 5) / 0.01) ** 2)
    spec = peak + 3.0 + 0.5 * ppm                   # sloping baseline
    corrected = processing.baseline_correct(ppm, spec, order=1)
    assert abs(np.median(corrected)) < 0.05


def test_read_topspin_processed(series, tmp_path):
    folder, _ = series
    dic, fid = io.read_fid(folder / "8")
    ppm, spec = processing.process_fid(dic, fid)
    synthetic.write_bruker_pdata(folder / "8", ppm, spec)
    ppm2, spec2 = io.read_processed(folder / "8")
    assert np.allclose(ppm, ppm2, atol=1e-6)
    assert np.corrcoef(spec, spec2)[0, 1] > 0.9999
