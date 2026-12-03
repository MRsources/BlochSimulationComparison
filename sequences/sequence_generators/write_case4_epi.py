"""Case 4: the case 3 EPI shot with a CHESS fat-sat in front.

The imaging blocks come from ``write_case3_epi`` unchanged. This file only
adds the saturation pulse and the spoiler that follows it.

The pulse is the PyPulseq fat-sat: an 8 ms, 110 degree Gaussian whose
bandwidth is the fat offset, so water sits one bandwidth off the peak. The
offset is -440 Hz, the same shift the phantom JSON applies to fat. The
phase offset cancels the phase that this frequency ramp reaches at the
centre of the pulse. The spoiler starts when the RF block ends and dephases
transverse magnetisation within 0.1 mm.

Run::

    python sequences/sequence_generators/write_case4_epi.py
    python sequences/sequence_generators/write_case4_epi.py --plot
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pypulseq as pp

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import NX, NY, system, write_seq  # noqa: E402
from write_case3_epi import main as epi_sequence  # noqa: E402

# ---------------------------------------------------------------------------
# Parameters
# ---------------------------------------------------------------------------
FAT_HZ = -440.0  # [Hz] phantom JSON: fat dB0 is "x - 440"
SAT_DURATION = 8e-3  # [s]
SAT_FLIP = 110.0  # [deg]
SPOIL_AREA = 1 / 1e-4  # [1/m] one cycle across 0.1 mm


def main(plot: bool = False, write: bool = True, seq_filename: str = 'case4_epi.seq'):
    epi = epi_sequence(write=False)
    seq = pp.Sequence(system)

    rf_sat = pp.make_gauss_pulse(
        flip_angle=np.deg2rad(SAT_FLIP),
        duration=SAT_DURATION,
        bandwidth=abs(FAT_HZ),
        freq_offset=FAT_HZ,
        delay=system.rf_dead_time,
        system=system,
        use='saturation',
    )
    # The frequency offset is a phase ramp that is zero at the start of the
    # shape. This puts zero phase at the peak, where the fat is flipped.
    rf_sat.phase_offset = -2 * np.pi * FAT_HZ * rf_sat.center

    gz_spoil = pp.make_trapezoid(
        channel='z', system=system, delay=pp.calc_duration(rf_sat), area=SPOIL_AREA,
    )
    seq.add_block(rf_sat, gz_spoil)
    for index in epi.block_events:
        seq.add_block(epi.get_block(index))

    print(
        f'fat-sat: {SAT_FLIP:.0f} deg, {SAT_DURATION * 1e3:.0f} ms, {FAT_HZ:.0f} Hz, '
        f'spoiler starts at {gz_spoil.delay * 1e3:.2f} ms'
    )

    if plot:
        seq.plot()

    if write:
        write_seq(seq, Path(__file__).parent / seq_filename, 'case4_epi', NX, NY)

    return seq


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('--plot', action='store_true', help='show the sequence diagram')
    p.add_argument('--no-write', action='store_true', help='do not write the .seq file')
    args = p.parse_args()
    main(plot=args.plot, write=not args.no_write)
