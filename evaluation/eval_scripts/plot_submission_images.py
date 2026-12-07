"""Plot each imaging case as one figure.

Rows are submissions. Columns are k-space, magnitude, and phase, in that
order. K-space is log10 of the acquired magnitude. Magnitude is the
absolute value of the reconstruction. Phase is the angle in radians.

The FID has no readout gradient. Its real and imaginary parts are separate
plots of the raw ADC against time.

Run::

    python evaluation/eval_scripts/plot_submission_images.py
"""

from __future__ import annotations

import argparse
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager, patheffects
import numpy as np
import pypulseq as pp

# Latin Modern is the OpenType Computer Modern used as LaTeX's text face.
# matplotlib's cmr10 has no underscore or bar, so submission names would break.
_FONTS = Path(__file__).resolve().parent / 'fonts'
_LM = _FONTS / 'lmroman10-regular.otf'
_LMB = _FONTS / 'lmroman10-bold.otf'
font_manager.fontManager.addfont(str(_LM))
font_manager.fontManager.addfont(str(_LMB))
plt.rcParams.update({
    'font.family': 'Latin Modern Roman',
    'mathtext.fontset': 'cm',
})

sys.path.insert(0, str(Path(__file__).resolve().parent))

from submission_cases import (  # noqa: E402
    CASES,
    OUT,
    REPO,
    SEQUENCES,
    SUBMISSIONS,
    case_dir,
    collect_case,
    header,
    list_submissions,
)

_FIGURE = re.compile(
    r'(evaluation/case[0-4]_[A-Za-z0-9_]+/case[0-4]_[A-Za-z0-9_]+\.png)'
    r'(?:\?v=[^"\s]*)?'
)

CMAP = 'gray'
KSPACE_CMAP = 'magma'
_SPLIT_PLOTS = ('_kspace.png', '_image.png', '_phase.png')


def bold_font(size: float) -> font_manager.FontProperties:
    return font_manager.FontProperties(fname=str(_LMB), size=size)


def adc_time_s(seq_path: Path, n: int) -> np.ndarray:
    seq = pp.Sequence()
    seq.read(str(seq_path))
    times = np.asarray(seq.adc_times()[0], dtype=float).reshape(-1)
    if times.size != n:
        raise SystemExit(f'{seq_path.name}: {times.size} ADC times, signal length {n}')
    return times


def refocus_times_s(seq_path: Path) -> np.ndarray:
    """Centres of refocusing pulses, on the same clock as the ADC times."""
    seq = pp.Sequence()
    seq.read(str(seq_path))
    return np.asarray(seq.rf_times()[2], dtype=float).reshape(-1)


def _square(signal: np.ndarray, stem: str) -> np.ndarray:
    """Reshape a Cartesian ADC into a square, one readout line per row."""
    side = int(np.sqrt(signal.size))
    if side * side != signal.size:
        raise SystemExit(f'{stem}: {signal.size} samples is not a square k-space')
    return np.abs(signal).reshape(side, side)


def reorder_tse(signal: np.ndarray) -> np.ndarray:
    """Place 4 shots of 16 echoes on the 64 ky lines.

    Rows cycle through the shots in order. Shot 0 starts at ky = -30, two
    lines above ky = -32, and each later echo is four rows on, wrapping
    around the grid.
    """
    lines = signal.reshape(4, 16, -1)
    grid = np.empty((64, lines.shape[-1]), dtype=signal.dtype)
    for shot in range(4):
        row = 2 + shot
        for echo in range(16):
            grid[row] = lines[shot, echo]
            row = (row + 4) % 64
    return grid.reshape(-1)


def reorder_epi(signal: np.ndarray) -> np.ndarray:
    """Flip every odd EPI line. Those readouts run backwards in kx."""
    lines = np.array(signal, copy=True).reshape(-1, int(np.sqrt(signal.size)))
    lines[1::2] = lines[1::2, ::-1]
    return lines.reshape(-1)


def _kspace_adc(signal: np.ndarray, stem: str) -> np.ndarray:
    """ADC in ky-line order. GRE is already stored that way."""
    if stem == 'case2_tse':
        return reorder_tse(signal)
    if stem in {'case3_epi', 'case4_epi_t2star'}:
        return reorder_epi(signal)
    return signal


def _log10_magnitude(magnitude: np.ndarray) -> np.ndarray:
    """log10(|k|). Zeros stay NaN so they are not drawn as minus infinity."""
    shown = np.full(magnitude.shape, np.nan)
    positive = magnitude > 0
    shown[positive] = np.log10(magnitude[positive])
    return shown


def _panel_limits(panel: np.ndarray, fallback: tuple[float, float], *, floor: float | None) -> tuple[float, float]:
    """Color limits of one panel. ``floor`` pins the bottom, as magnitude does at 0."""
    finite = panel[np.isfinite(panel)]
    if finite.size == 0:
        return fallback
    lo = float(np.min(finite)) if floor is None else floor
    hi = float(np.max(finite))
    if hi <= lo:
        hi = lo + 1.0
    return lo, hi


def _drop_split_plots(folder: Path, stem: str) -> None:
    """The three old panels are now columns of ``<stem>.png``."""
    for suffix in _SPLIT_PLOTS:
        path = folder / f'{stem}{suffix}'
        if path.is_file():
            path.unlink()
            print(f'removed {path}')


# Open shapes and crosses, in plot order. The same index on every trace.
_FID_MARKERS = 'ox^+sD*'
_FID_MARKER_DT_MS = 1.5
_FID_FACE_ALPHA = 0.30


def _separate(ys: np.ndarray, gap: float) -> np.ndarray:
    """Push sorted values at least ``gap`` apart, then slide the group back."""
    order = np.argsort(ys)
    placed = np.array(ys, dtype=float)
    seq = placed[order].copy()
    for i in range(1, len(seq)):
        if seq[i] < seq[i - 1] + gap:
            seq[i] = seq[i - 1] + gap
    seq -= np.mean(seq) - np.mean(placed[order])
    placed[order] = seq
    return placed


def _marker_every(times_ms: np.ndarray) -> int:
    """Samples between markers. One marker per 1.5 ms of this readout."""
    dwell_ms = float(np.median(np.diff(times_ms)))
    return max(1, int(round(_FID_MARKER_DT_MS / dwell_ms)))


def _time_segments(times: np.ndarray) -> list[tuple[int, int]]:
    """Split an ADC where a gap is much longer than the dwell.

    The FID readout stops for the refocusing pulse, so one signal holds two
    trains. Each train is drawn on its own so the line does not cross the gap.
    """
    if times.size < 2:
        return [(0, int(times.size))]
    dwell = float(np.median(np.diff(times)))
    cuts = np.flatnonzero(np.diff(times) > 5 * dwell) + 1
    bounds = np.concatenate(([0], cuts, [times.size]))
    return [(int(start), int(stop)) for start, stop in zip(bounds[:-1], bounds[1:])]


def _plot_signal_trace(
    stem: str, names: list[str], signals: list[np.ndarray], seq_path: Path, folder: Path,
) -> None:
    """Real and imaginary parts versus ADC time, each in its own figure.

    The trajectory never leaves the centre, so these are the raw ADC. The
    time axis follows the sequence, including a longer readout and a gap
    around a refocusing pulse.

    """
    times_ms = adc_time_s(seq_path, signals[0].size) * 1e3
    refocus_ms = refocus_times_s(seq_path) * 1e3
    segments = _time_segments(times_ms)
    parts = (
        ('real', np.real, 'Re(signal)', 'real part', True),
        ('imag', np.imag, 'Im(signal)', 'imaginary part', True),
    )
    for suffix, component, ylabel, part_name, scientific in parts:
        fig, ax = plt.subplots(figsize=(12, 4.2))
        every = _marker_every(times_ms)
        values = []
        colors = []
        for index, (name, signal) in enumerate(zip(names, signals)):
            marker = _FID_MARKERS[index % len(_FID_MARKERS)]
            shown = component(signal)
            values.append(shown)
            lines = []
            for start, stop in segments:
                offset = (every - start % every) % every
                line, = ax.plot(
                    times_ms[start:stop], shown[start:stop], linestyle=':', linewidth=1.6,
                    marker=marker, markersize=8.2 if marker == '*' else 6.5,
                    markeredgewidth=1.15, markevery=(offset, every),
                )
                lines.append(line)
            color = lines[0].get_color()
            colors.append(color)
            for line in lines:
                line.set_color(color)
                line.set_markeredgecolor(color)
                if marker in 'x+|':
                    line.set_markerfacecolor('none')
                else:
                    line.set_markerfacecolor(matplotlib.colors.to_rgba(color, _FID_FACE_ALPHA))
        ys = np.array([float(shown[-1]) for shown in values])
        peak = max(float(np.max(np.abs(shown))) for shown in values)
        placed = _separate(ys, 0.07 * peak)
        ymin, ymax = ax.get_ylim()
        ax.set_ylim(ymin - 0.12 * (ymax - ymin), ymax)
        ax.spines['right'].set_zorder(0)
        text_x = float(times_ms[-1]) + 0.02 * float(times_ms[-1] - times_ms[0])
        for name, y, y_label, color in zip(names, ys, placed, colors):
            label = ax.annotate(
                name,
                xy=(float(times_ms[-1]), float(y)),
                xytext=(text_x, float(y_label)),
                ha='left', va='center', fontsize=8, color=color,
                annotation_clip=False, clip_on=False, zorder=10,
                bbox=dict(facecolor='white', edgecolor='none', boxstyle='square,pad=0.25'),
            )
            label.set_clip_on(False)
            label.set_path_effects([
                patheffects.SimplePatchShadow(offset=(0.3, -0.3), shadow_rgbFace='black', alpha=0.85),
                patheffects.Normal(),
            ])
            label.get_bbox_patch().set_clip_on(False)
            label.get_bbox_patch().set_zorder(10)
        ax.set_xlabel('time (ms)')
        ax.set_ylabel(ylabel)
        if scientific:
            ax.ticklabel_format(axis='y', style='sci', scilimits=(0, 0))
        for pulse_ms in refocus_ms:
            ax.axvline(float(pulse_ms), color='black', linestyle='--', linewidth=1.0, zorder=1)
            ax.annotate(
                '180° pulse',
                xy=(float(pulse_ms), 0.98),
                xytext=(4, 0),
                textcoords='offset points',
                xycoords=('data', 'axes fraction'),
                ha='left', va='top', fontsize=9, color='black',
                annotation_clip=False,
            )
        ax.set_title(f'{header(stem)}, {part_name}', fontproperties=bold_font(14))
        fig.tight_layout()
        dest = folder / f'{stem}_{suffix}.png'
        fig.savefig(dest, dpi=140)
        plt.close(fig)
        print(f'wrote {dest}')


def per_echo(
    signals: list[np.ndarray], images: list[np.ndarray],
) -> list[tuple[str, list[np.ndarray], list[np.ndarray]]]:
    """One entry per echo. A single image keeps an empty tag.

    The second GRE readout runs backwards in kx. That reversal is already in
    the trajectory, so the image is left as reconstructed. The k-space picture
    is flipped so the grid reads in the same direction as the first echo.
    """
    if images[0].ndim == 2:
        return [('', signals, images)]
    n_echo, _ny, nx = images[0].shape
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from reco_nufft import split_echoes  # noqa: E402

    sets = []
    for echo in range(n_echo):
        echo_signals = []
        for signal in signals:
            part = np.array(split_echoes(signal, n_echo, nx)[echo], copy=True)
            if echo % 2 == 1:
                part = part.reshape(-1, nx)[:, ::-1].reshape(-1)
            echo_signals.append(part)
        sets.append((f'_echo_{echo + 1}', echo_signals, [image[echo] for image in images]))
    return sets


def plot_case_grid(
    stem: str, names: list[str], signals: list[np.ndarray], images: list[np.ndarray], out: Path,
) -> None:
    """One row per submission: k-space, magnitude, phase."""
    if not names:
        return
    kspaces = [
        _log10_magnitude(_square(_kspace_adc(signal, stem), stem))
        for signal in signals
    ]
    magnitudes = [np.abs(image) for image in images]
    phases = [np.angle(image) for image in images]
    columns = (
        (kspaces, KSPACE_CMAP, 'lower', 'k-space', 'log10(|k|)', None, (-1.0, 0.0)),
        (magnitudes, CMAP, 'lower', 'magnitude', '|image|', 0.0, (0.0, 1.0)),
        (phases, 'twilight', 'lower', 'phase', 'phase (rad)', -np.pi, (-np.pi, np.pi)),
    )
    # Phase is an angle, so every phase bar still runs from −π to π.
    # K-space and magnitude take the range of that panel.
    n = len(names)
    side = 3.6
    fig_h = n * (side + 0.35) + 0.55
    tool_dy = (1 / 25.4) / fig_h  # 1 mm above the column titles
    fig, axes = plt.subplots(
        n, 3, figsize=(side * 3 + 3.1, fig_h), squeeze=False,
    )
    fig.suptitle(header(stem), fontproperties=bold_font(20), y=0.995)
    # Small inset on the left. The right margin leaves room for the last color bar.
    fig.subplots_adjust(left=0.04, right=0.88, top=0.92, bottom=0.02, wspace=0.55, hspace=0.14)
    shown = [[None, None, None] for _ in names]
    for row, name in enumerate(names):
        for col, (panels, cmap, origin, title, label, floor, fallback) in enumerate(columns):
            panel = panels[row]
            if floor == -np.pi:
                vmin, vmax = -np.pi, np.pi
            else:
                vmin, vmax = _panel_limits(panel, fallback, floor=floor)
            ax = axes[row, col]
            shown[row][col] = ax.imshow(panel, origin=origin, cmap=cmap, vmin=vmin, vmax=vmax)
            ax.set_box_aspect(1)
            ax.set_anchor('S')
            ax.set_title(title, fontsize=11)
            ax.set_xticks([])
            ax.set_yticks([])
    # Color bars use the square image box, so the bar is exactly as tall as the image.
    fig.canvas.draw()
    for row, name in enumerate(names):
        positions = [axes[row, col].get_position() for col in range(3)]
        title_top = max(
            axes[row, col].title.get_window_extent()
            .transformed(fig.transFigure.inverted()).y1
            for col in range(3)
        )
        fig.text(
            positions[0].x0, title_top + tool_dy, name,
            ha='left', va='bottom', fontproperties=bold_font(20),
        )
        for col, (*_rest, label, _floor, _fallback) in enumerate(columns):
            pos = positions[col]
            cax = fig.add_axes([pos.x1 + 0.008, pos.y0, 0.011, pos.height])
            fig.colorbar(shown[row][col], cax=cax, label=label)
    fig.savefig(out, dpi=140)
    plt.close(fig)
    print(f'wrote {out}')


def plot_echo_grid(
    stem: str, names: list[str], signals: list[np.ndarray], images: list[np.ndarray], out: Path,
) -> None:
    """One block per submission, one row per echo: k-space, magnitude, phase.

    The case name is the figure title. The tool name sits above that block,
    and each row is titled with its echo. A phase-difference square sits in a
    fourth column, centered on the top of the second echo row. Change the
    spacing names below.
    """
    row_inches = 3.3          # height of one echo row; the square sits at the bottom
    echo_gap = 0.02           # between echo 1 and echo 2 of the same tool
    tool_gap = 0.32           # between tools
    top = 0.90                # lower this for more room under the case name
    tool_dy = 0.065           # tool name above its first echo row
    echo_dy = 0.012           # echo title above its row
    fig_w = 18.5              # wide enough for the phase-difference column
    left = 0.04
    right = 0.68              # three echo columns end here
    column_gap = 0.55         # same gap between the phase column and the difference
    sets = per_echo(signals, images)
    n_echo = len(sets)
    n_tools = len(names)
    columns = (
        (0, KSPACE_CMAP, 'lower', 'k-space', 'log10(|k|)', None, (-1.0, 0.0)),
        (1, CMAP, 'lower', 'magnitude', '|image|', 0.0, (0.0, 1.0)),
        (2, 'twilight', 'lower', 'phase', 'phase (rad)', -np.pi, (-np.pi, np.pi)),
    )
    rows = []
    for tool, name in enumerate(names):
        for echo, (_tag, echo_signals, echo_images) in enumerate(sets):
            signal = echo_signals[tool]
            image = echo_images[tool]
            rows.append((
                name,
                f'echo {echo + 1}',
                _log10_magnitude(_square(_kspace_adc(signal, stem), stem)),
                np.abs(image),
                np.angle(image),
            ))
    fig = plt.figure(figsize=(fig_w, n_tools * n_echo * row_inches + 1))
    outer = fig.add_gridspec(
        n_tools, 1, left=left, right=right, top=top, bottom=0.02, hspace=tool_gap,
    )
    axes = []
    for tool in range(n_tools):
        inner = outer[tool].subgridspec(n_echo, 3, wspace=column_gap, hspace=echo_gap)
        for echo in range(n_echo):
            axes.append([fig.add_subplot(inner[echo, col]) for col in range(3)])
    fig.suptitle(header(stem), fontproperties=bold_font(20))
    shown = [[None, None, None] for _ in rows]
    for row, (_name, _echo, *panels) in enumerate(rows):
        for col, (_which, cmap, origin, title, label, floor, fallback) in enumerate(columns):
            panel = panels[col]
            if floor == -np.pi:
                vmin, vmax = -np.pi, np.pi
            else:
                vmin, vmax = _panel_limits(panel, fallback, floor=floor)
            ax = axes[row][col]
            shown[row][col] = ax.imshow(panel, origin=origin, cmap=cmap, vmin=vmin, vmax=vmax)
            ax.set_box_aspect(1)
            ax.set_anchor('S')
            ax.set_title(title, fontsize=11)
            ax.set_xticks([])
            ax.set_yticks([])
    fig.canvas.draw()
    from reco_nufft import phase_difference  # noqa: E402

    for row, (name, echo, *_panels) in enumerate(rows):
        positions = [axes[row][col].get_position() for col in range(3)]
        row_top = max(pos.y1 for pos in positions)
        fig.text(
            positions[0].x0, row_top + echo_dy, echo,
            ha='left', va='bottom', fontproperties=bold_font(14),
        )
        if row % n_echo == 0:
            fig.text(
                positions[0].x0, row_top + tool_dy, name,
                ha='left', va='bottom', fontproperties=bold_font(20),
            )
        for col, (*_rest, label, _floor, _fallback) in enumerate(columns):
            pos = positions[col]
            cax = fig.add_axes([pos.x1 + 0.008, pos.y0, 0.011, pos.height])
            fig.colorbar(shown[row][col], cax=cax, label=label)
        if row % n_echo == 1:
            phase = positions[2]
            tool = row // n_echo
            difference = phase_difference(sets[0][2][tool], sets[1][2][tool])
            x0 = phase.x1 + column_gap * phase.width
            y0 = row_top - phase.height / 2
            ax = fig.add_axes([x0, y0, phase.width, phase.height])
            image = ax.imshow(
                difference, origin='lower', cmap='twilight', vmin=-np.pi, vmax=np.pi,
            )
            ax.set_title('phase difference', fontsize=11)
            ax.set_xticks([])
            ax.set_yticks([])
            cax = fig.add_axes([x0 + phase.width + 0.008, y0, 0.011, phase.height])
            fig.colorbar(image, cax=cax, label='phase (rad)')
    fig.savefig(out, dpi=140)
    plt.close(fig)
    print(f'wrote {out}')


def plot_submission_images(folders: list[Path], out: Path, sequences: Path) -> None:
    """Write each case figure. The FID is two files. GRE keeps both echoes in one."""
    out.mkdir(parents=True, exist_ok=True)
    for index, stem, seq_name, imaging in CASES:
        seq_path = sequences / seq_name
        folder = case_dir(out, stem)
        names, signals, images = collect_case(folders, index, imaging, seq_path)
        if imaging and names:
            _drop_split_plots(folder, stem)
            if images[0].ndim == 3:
                for stale in folder.glob(f'{stem}_echo_*.png'):
                    stale.unlink()
                plot_echo_grid(stem, names, signals, images, folder / f'{stem}.png')
            else:
                plot_case_grid(stem, names, signals, images, folder / f'{stem}.png')
        elif names:
            _plot_signal_trace(stem, names, signals, seq_path, folder)
    if out.resolve() == OUT.resolve():
        refresh_readme_figures(REPO / 'README.md')


def refresh_readme_figures(readme: Path, stamp: str | None = None) -> None:
    """Change the figure query in the repository README.

    GitHub caches a README image by its URL. The plot path stays the same,
    so the query has to change before the new PNG is shown.
    """
    if not readme.is_file():
        raise SystemExit(f'{readme} is missing')
    token = stamp or datetime.now(timezone.utc).strftime('%Y%m%d%H%M%S')
    text = readme.read_text()
    updated, count = _FIGURE.subn(rf'\1?v={token}', text)
    if count == 0:
        raise SystemExit(f'{readme} has no evaluation figures to refresh')
    if updated != text:
        readme.write_text(updated)
    print(f'updated {readme} ({count} figures, v={token})')


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--submissions', type=Path, default=SUBMISSIONS,
                        help='folder of entry directories (default: submissions/)')
    parser.add_argument('--out', type=Path, default=OUT,
                        help='where to write the case folders (default: evaluation/)')
    args = parser.parse_args()
    folders = list_submissions(args.submissions)
    print(f'{len(folders)} submission(s)')
    plot_submission_images(folders, args.out, SEQUENCES)


if __name__ == '__main__':
    main()
