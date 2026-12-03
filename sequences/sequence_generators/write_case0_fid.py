"""Case 0: slice-selective FID with 180 refocusing pulse.

This case carries no spatial encoding at all: one slice-selective 90 degree
excitation, its rephaser, a delay, then a gradient-free readout of the free
induction decay. The whole slab contributes to every sample. A slice-selective
180 degree pulse, centred 40 ms after the excitation centre and phased 90
degrees from the excitation (CPMG), refocuses that decay, so a spin echo
forms at 80 ms. The readout is split around that pulse
and ends at 120 ms, 40 ms after the echo. Short crushers sit on either side of the 180.

What this case probes:
  * a globally conjugated signal,
  * a global amplitude scale (proton density normalisation, spins per voxel),
  * a global phase offset.

The phantom contains a fat pool shifted by -440 Hz plus a dB0 map, so water
and fat beat against each other and the magnitude oscillates. What is compared
between tools is the direction of phase evolution, the overall scale, and that
beat pattern.

Run::

    python sequences/sequence_generators/write_case0_fid.py
    python sequences/sequence_generators/write_case0_fid.py --plot
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pypulseq as pp

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import SLICE_THICKNESS, system, write_seq  # noqa: E402

# ---------------------------------------------------------------------------
# Parameters
# ---------------------------------------------------------------------------
DWELL = 20e-6  # [s]
TE = 4e-3  # [s] excitation centre to the first ADC sample
T_REF = 40e-3  # [s] excitation centre to the 180 centre
T_END = 120e-3  # [s] excitation centre to the last ADC sample


def _on_raster(value: float, raster: float) -> float:
    return round(value / raster) * raster


def _adc(n: int):
    return pp.make_adc(num_samples=n, dwell=DWELL, delay=system.adc_dead_time, system=system)


def main(plot: bool = False, write: bool = True, seq_filename: str = 'case0_fid.seq'):
    seq = pp.Sequence(system)
    raster = seq.grad_raster_time

    # 90 degree slice-selective excitation, on resonance.
    rf, gz, gz_reph = pp.make_sinc_pulse(
        flip_angle=np.pi / 2,
        duration=3e-3,
        slice_thickness=SLICE_THICKNESS,
        apodization=0.5,
        time_bw_product=4,
        system=system,
        return_gz=True,
        delay=system.rf_dead_time,
        use='excitation',
    )
    rf_ref, gz_ref, _ = pp.make_sinc_pulse(
        flip_angle=np.pi,
        duration=3e-3,
        slice_thickness=SLICE_THICKNESS,
        apodization=0.5,
        time_bw_product=4,
        system=system,
        return_gz=True,
        delay=system.rf_dead_time,
        phase_offset=np.pi / 2,
        use='refocusing',
    )
    # One cycle across the slice, played again after the 180 so the echo is rephased.
    gz_crush = pp.make_trapezoid(channel='z', area=4 / SLICE_THICKNESS, system=system)

    # TE is measured from the centre of the excitation to the first ADC sample.
    t90 = rf.delay + pp.calc_rf_center(rf)[0]
    elapsed = pp.calc_duration(gz, rf) - t90 + pp.calc_duration(gz_reph) + system.adc_dead_time
    delay_TE = _on_raster(TE - elapsed, raster)
    assert delay_TE >= 0, f'TE too short by {-delay_TE * 1e3:.3f} ms'

    t_adc1 = pp.calc_duration(gz, rf) + pp.calc_duration(gz_reph) + delay_TE
    ref_center = rf_ref.delay + pp.calc_rf_center(rf_ref)[0]
    crush = pp.calc_duration(gz_crush)
    t_crush = t90 + T_REF - ref_center - crush
    gap = t_crush - t_adc1
    n1 = int(np.floor((gap - system.adc_dead_time) / DWELL))
    adc1 = _adc(n1)
    while n1 > 0 and pp.calc_duration(adc1) > gap + raster / 2:
        n1 -= 1
        adc1 = _adc(n1)
    assert n1 > 0, 'no room for the FID readout before the 180'
    fill1 = _on_raster(gap - pp.calc_duration(adc1), raster)
    assert fill1 >= -raster / 2, 'FID readout runs into the refocusing pulse'

    t_adc2 = t_crush + crush + pp.calc_duration(gz_ref, rf_ref) + crush
    n2 = int(np.floor((t90 + T_END - (t_adc2 + system.adc_dead_time)) / DWELL)) + 1
    assert n2 > 0, 'no room for the echo readout'
    adc2 = _adc(n2)

    seq.add_block(rf, gz)
    seq.add_block(gz_reph)
    if delay_TE > 0:
        seq.add_block(pp.make_delay(delay_TE))
    seq.add_block(adc1)
    if fill1 > 0:
        seq.add_block(pp.make_delay(fill1))
    seq.add_block(gz_crush)
    seq.add_block(rf_ref, gz_ref)
    seq.add_block(gz_crush)
    seq.add_block(adc2)

    _, _, t_ex, t_ref, t_adc = seq.calculate_kspace()
    t_ex = float(np.asarray(t_ex).reshape(-1)[0])
    t_ref = float(np.asarray(t_ref).reshape(-1)[0])
    t_adc = np.asarray(t_adc, dtype=float).reshape(-1)
    echo = t_ex + 2 * (t_ref - t_ex)
    print(
        f'FID: {n1} + {n2} samples x {DWELL * 1e6:.0f} us = {t_adc.size} samples'
    )
    print(
        f'     first sample {1e3 * (t_adc[0] - t_ex):.3f} ms, '
        f'180y ({np.degrees(rf_ref.phase_offset):.0f} deg) at {1e3 * (t_ref - t_ex):.3f} ms, '
        f'echo at {1e3 * (echo - t_ex):.3f} ms, '
        f'last sample {1e3 * (t_adc[-1] - t_ex):.3f} ms'
    )

    if plot:
        seq.plot(time_range=(0.0, t_adc[-1]), plot_now=False)

    if write:
        write_seq(seq, Path(__file__).parent / seq_filename, 'case0_fid')

    return seq


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('--plot', action='store_true', help='show the sequence diagram')
    p.add_argument('--no-write', action='store_true', help='do not write the .seq file')
    args = p.parse_args()
    main(plot=args.plot, write=not args.no_write)
