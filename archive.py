"""Reproduce the two archive reductions with Python, SciPy, NumPy and h5py."""
import argparse
import hashlib
import io
import zipfile

import h5py
import numpy as np
from scipy.optimize import least_squares
from scipy.signal import find_peaks


def fit_decay(time, data):
    """Time is in ns, f in cycles/ns. Solve the three linear coefficients exactly."""
    def residual(params):
        freq, tau = params
        angle = 2 * np.pi * freq * time
        env = np.exp(-time / tau)
        design = np.column_stack((np.ones_like(time), env * np.cos(angle), env * np.sin(angle)))
        coeff = np.linalg.lstsq(design, data, rcond=None)[0]
        return design @ coeff - data

    fits = [least_squares(residual, (f, 20), bounds=([0.001, 0.3], [0.74, 500]))
            for f in np.arange(0.01, 0.74, 0.02)]
    best = min(fits, key=lambda fit: fit.cost)
    return *best.x, np.sqrt(np.mean(best.fun**2))


def parity_archive(path):
    with open(path, 'rb') as stream:
        assert hashlib.file_digest(stream, 'md5').hexdigest() == '793bbed12ea13f87df551b7d1d9cfbb9'
    with zipfile.ZipFile(path) as arc:
        def dataset(suffix):
            return h5py.File(io.BytesIO(arc.read('datasets_figures/oscillations_' + suffix + '.nc')))
        with dataset('qdc_main_hres_cut') as data:
            t = data['pulse_duration_all'][:] * 1e9
            assert len(t) == 121 and np.isclose(t[-1], 80)
            contrasts = []
            for state in [0, 1]:
                same = data[f'p_{state}_cond_{state}'][:]
                other = data[f'p_{1-state}_cond_{state}'][:]
                leak = data[f'p_leakage_cond_{state}'][:]
                assert np.allclose(same + other + leak, 1)
                contrasts.append(same - other)
                print(f'initial {state}: mean conditional leakage {leak.mean():.5f}')
            for name, trace in [('initial 0', contrasts[0]), ('initial 1', contrasts[1]),
                                ('equal weight', np.mean(contrasts, axis=0))]:
                freq, tau, rms = fit_decay(t, trace)
                print(f'{name}: f {1000*freq:.2f} MHz, envelope {tau:.2f} ns, residual RMS {rms:.5f}')
        for sweep in ['L1L2', 'R1R2', 'L1R2', 'L2R1']:
            with dataset(sweep + '_main') as data:
                names = sorted(k for k in data if k.startswith('pulse_amplitude_presto_'))
                gates = np.column_stack([data[k][:] for k in names])
                pairs = np.unique(gates, axis=0)
                axes = [len(np.unique(x)) for x in gates.T]
                rank = np.linalg.matrix_rank(pairs - pairs.mean(axis=0), tol=1e-9)
                delays = len(np.unique(data['pulse_duration_all'][:]))
                assert axes == [41, 41] and len(pairs) == 41 and rank == 1 and delays == 101
                print(f'{sweep}: {len(pairs)} of {np.prod(axes)} gate pairs, rank {rank}, {delays} delays')


def spectroscopy(path):
    expected = {243: '0879e529bb7bc8040d7704c46a197e1b784cf567d0cf434392ec1da0494b63cd',
                244: 'fdc12cb0b7456cdaacb98587140c3e09219abe27aa92ad1c35876eabdf4f97b9',
                219: '2c1daa18742db8d6db10ef31e8d324d14f8c5bfc513cbb97282b9a6b29de709d'}
    with zipfile.ZipFile(path) as arc:
        for run, digest in expected.items():
            raw = arc.read(f'Kitaev3/raw_data/devA_db04_id{run}.nc')
            assert hashlib.sha256(raw).hexdigest() == digest
            with h5py.File(io.BytesIO(raw)) as data:
                gate = (data['Tridiag123'][:] / np.sqrt(3) if run == 219 else
                        data['virt_gates_diag_F1F2'][:]) * 1000
                bias = data['bias0_Vdc'][:] * 1e6
                row = int(np.argmin(abs(gate - 1)))
                line = data['lockin00_G'][row, :]
                peaks = find_peaks(line, prominence=0.002)[0]
                peaks = [f'{bias[j]:.1f}' for j in peaks if abs(bias[j]) < 25]
                zero = int(np.argmin(abs(bias)))
                print(f'run {run}: gate {gate[row]:.4f} mV, central peaks {", ".join(peaks)} uV, '
                      f'zero-bias conductance {line[zero]:.4f} in units of 2e^2/h')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parity_zip')
    parser.add_argument('spectroscopy_zip')
    args = parser.parse_args()
    parity_archive(args.parity_zip)
    spectroscopy(args.spectroscopy_zip)
