"""
Optical realisation of the Deutsch algorithm: OAM + polarisation qubits,
half-wave plate, Sagnac-ring oracle (mirrors + Dove prism), polariser and CCD.
Every optical element is simulated explicitly (Jones matrices on a 2D field grid).

Run from the repository root:
    python src/dj_optical.py              # saves figures/data to output/ and opens plot windows
    python src/dj_optical.py --no-show    # saves only (use this on servers / in CI)
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from scipy.special import genlaguerre, factorial

# ------------------------------------------------------------
# CONSTANTS / GRID  (acts as the CCD sensor plane)
# ------------------------------------------------------------
GRID_SIZE = 320                    # CCD pixels per side
WINDOW_SIZE = 6e-3                 # sensor width (m)
BEAM_WAIST = 1e-3
L_INDEX = 1
MIRROR_COUNT = 3                   # M3, M4, M5 in the Sagnac ring (Fig. 3 of the paper)

# Outputs go to <repo root>/output/ regardless of where the script is launched from.
REPO_ROOT = Path(__file__).resolve().parent.parent
OUTPUT_DIRECTORY = REPO_ROOT / "output"

x = np.linspace(-WINDOW_SIZE / 2, WINDOW_SIZE / 2, GRID_SIZE)
y = np.linspace(-WINDOW_SIZE / 2, WINDOW_SIZE / 2, GRID_SIZE)
X, Y = np.meshgrid(x, y)
R = np.sqrt(X**2 + Y**2)
THETA = np.arctan2(Y, X)
PIXEL_AREA = (x[1] - x[0]) * (y[1] - y[0])
EXTENT = [-WINDOW_SIZE / 2, WINDOW_SIZE / 2, -WINDOW_SIZE / 2, WINDOW_SIZE / 2]


# ------------------------------------------------------------
# LAGUERRE-GAUSSIAN MODE  (Eq. 6)
# ------------------------------------------------------------
def LG(l, p=0):
    """LG_p^l mode at the beam waist (z = 0). Amplitude is real; phase carries exp(i*l*theta)."""
    rho2 = 2 * R**2 / BEAM_WAIST**2
    lag = genlaguerre(p, abs(l))(rho2)
    coeff = np.sqrt(2 * factorial(p) / (np.pi * factorial(p + abs(l))))
    amplitude = coeff * (np.sqrt(2) * R / BEAM_WAIST) ** abs(l) * lag * np.exp(-R**2 / BEAM_WAIST**2)
    return amplitude * np.exp(1j * l * THETA)


# ------------------------------------------------------------
# JONES-MATRIX OPTICAL ELEMENTS
# Every element acts on a stacked field array of shape (2, Ny, Nx),
# where index 0 = H component, index 1 = V component, via a real
# 2x2 Jones matrix contracted with np.einsum -- literal matrix
# optics, not a pre-chosen formula.
# ------------------------------------------------------------
def apply_jones(matrix_2x2, field_stack):
    return np.einsum("ij,jkl->ikl", matrix_2x2, field_stack)


HWP_22_5 = (1 / np.sqrt(2)) * np.array([[1, 1],
                                         [1, -1]])          # Eq. B.2, fast axis at 22.5 deg


def polarizer_matrix(angle_deg):
    """Linear polariser Jones matrix with transmission axis at angle_deg."""
    theta = np.deg2rad(angle_deg)
    c, s = np.cos(theta), np.sin(theta)
    return np.array([[c * c, c * s],
                      [c * s, s * s]])


def flip_oam(field):
    """
    Physical action of ONE mirror reflection or ONE Dove-prism pass:
    inverts OAM handedness. Because LG amplitude is real, this is
    exactly complex conjugation -> l flips sign automatically.
    """
    return np.conjugate(field)


# ------------------------------------------------------------
# GATE CONFIGURATION
# Dove-prism placement copied directly from the paper's Section 3
# ("Experiment and results") wording -- NOT from Table 1:
#
#   "To realize the Identity gate we added the DP altering both
#    components... The CNOT gate was triggered by moving the DP to
#    modify only the horizontal component... the Z-CNOT gate was
#    performed by setting the DP to alter only the vertical
#    component... The NOT gate was generated when the dove prism
#    was removed from the path of both components."
# ------------------------------------------------------------
GATE_CONFIG = {
    "f1(x) = 0":        dict(dp_in_H=True,  dp_in_V=True),   # Identity
    "f2(x) = 1":        dict(dp_in_H=False, dp_in_V=False),  # NOT
    "f3(x) = x":        dict(dp_in_H=True,  dp_in_V=False),  # CNOT
    "f4(x) = x XOR 1":  dict(dp_in_H=False, dp_in_V=True),   # Z-CNOT
}
GATE_ORDER = ["f1(x) = 0", "f2(x) = 1", "f3(x) = x", "f4(x) = x XOR 1"]


# ------------------------------------------------------------
# FULL OPTICAL PATH: input -> HWP -> Sagnac ring (oracle) -> polariser -> CCD
# ------------------------------------------------------------
def input_state():
    """Eq. 9: |H> ( |+l> - |-l> ) / sqrt(2). V component is empty before the HWP."""
    S = LG(+L_INDEX) - LG(-L_INDEX)
    fieldH = S / np.sqrt(2)
    fieldV = np.zeros_like(S)
    return np.stack([fieldH, fieldV])


def apply_oracle(field_stack, config):
    """
    Splits the beam at the PBS into the H-arm (counter-clockwise) and
    V-arm (clockwise) of the Sagnac ring, applies MIRROR_COUNT literal
    mirror reflections to each arm, adds one more OAM flip in whichever
    arm physically contains the Dove prism for this gate, then
    recombines at the same PBS.
    """
    h_arm = field_stack[0].copy()
    v_arm = field_stack[1].copy()

    for _ in range(MIRROR_COUNT):
        h_arm = flip_oam(h_arm)
        v_arm = flip_oam(v_arm)

    if config["dp_in_H"]:
        h_arm = flip_oam(h_arm)
    if config["dp_in_V"]:
        v_arm = flip_oam(v_arm)

    return np.stack([h_arm, v_arm])


def ccd_capture(field_stack, angle_deg):
    """
    Simulates the polariser + CCD: applies the polariser Jones matrix,
    then returns the 2D intensity image a real camera would record.
    """
    P = polarizer_matrix(angle_deg)
    transmitted = apply_jones(P, field_stack)
    intensity = np.abs(transmitted[0]) ** 2 + np.abs(transmitted[1]) ** 2
    return intensity


def ccd_total_counts(field_stack, angle_deg):
    """Total counts a CCD would report: numerical sum (integral) over every pixel."""
    return np.sum(ccd_capture(field_stack, angle_deg)) * PIXEL_AREA


def run_gate(label, n_angles=361):
    """Full pipeline for one oracle: returns swept analyser angles and measured CCD counts."""
    config = GATE_CONFIG[label]

    state = input_state()
    state = apply_jones(HWP_22_5, state)     # Hadamard on register 1
    state = apply_oracle(state, config)      # oracle U_f, realised in the Sagnac ring

    angles = np.linspace(0, 360, n_angles)
    counts = np.array([ccd_total_counts(state, a) for a in angles])
    counts = counts / counts.max()           # CCDs report relative counts (a.u.), same as the paper's Fig. 4
    return angles, counts, state


# ------------------------------------------------------------
# FIGURE 1 — Laguerre-Gaussian beam (theory)
# ------------------------------------------------------------
def figure_lg_beam():
    lg1 = LG(+L_INDEX)

    fig, ax = plt.subplots(figsize=(6, 6))
    im = ax.imshow(np.abs(lg1) ** 2, cmap="jet", extent=EXTENT, origin="lower")
    ax.set_title(f"Laguerre-Gaussian beam, l = {L_INDEX} (theory)")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    fig.colorbar(im, ax=ax, fraction=0.046, label="Intensity")

    fig.tight_layout()
    fig.savefig(OUTPUT_DIRECTORY / "LG_beam.png", dpi=200, bbox_inches="tight")
    return fig


# ------------------------------------------------------------
# FIGURE 2 — Malus's law curves, obtained by numerically summing
# simulated CCD frames at each analyser angle (not a fitted formula)
# ------------------------------------------------------------
def figure_malus_all(results):
    fig, axes = plt.subplots(2, 2, figsize=(11, 9))
    fig.suptitle("Deutsch Algorithm — simulated CCD scan (Malus's law)", fontsize=14)

    for ax, label in zip(axes.flat, GATE_ORDER):
        angles, counts, _ = results[label]
        ax.plot(angles, counts, "k-", linewidth=2)
        ax.set_title(label)
        ax.set_xlabel("Analyser angle (deg)")
        ax.set_ylabel("CCD counts (a.u.)")
        ax.set_xlim(0, 360)
        ax.set_ylim(-0.05, 1.05)
        ax.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(OUTPUT_DIRECTORY / "Malus_all_oracles.png", dpi=200, bbox_inches="tight")
    return fig


# ------------------------------------------------------------
# NUMERIC DATA — the plotted curves as a CSV, so two runs can be
# compared number-by-number instead of by eye
# ------------------------------------------------------------
def save_curves_csv(results):
    angles = results[GATE_ORDER[0]][0]
    header = "analyser_angle_deg," + ",".join(f'"{label}"' for label in GATE_ORDER)
    table = np.column_stack([angles] + [results[label][1] for label in GATE_ORDER])
    np.savetxt(OUTPUT_DIRECTORY / "malus_curves.csv", table, delimiter=",",
               header=header, comments="", fmt="%.6f")


# ------------------------------------------------------------
# SUMMARY (constant vs balanced, read off from the SIMULATED curve)
# ------------------------------------------------------------
def print_summary(results):
    print()
    print("=" * 78)
    print("DEUTSCH ALGORITHM — RESULT READ FROM SIMULATED CCD SCAN")
    print("=" * 78)
    print(f"{'Oracle':16s} | {'DP in H-arm':11s} | {'DP in V-arm':11s} | {'Peak (mod 180)':14s} | Verdict")
    print("-" * 78)
    for label in GATE_ORDER:
        cfg = GATE_CONFIG[label]
        angles, counts, _ = results[label]
        # Malus curves are periodic in 180 deg: the peaks at theta and theta+180 tie to
        # ~1e-16, so argmax would pick between them by rounding noise (differs between
        # machines). Reducing mod 180 makes the printed result platform-independent.
        peak_angle = angles[np.argmax(counts)] % 180
        # verdict is DERIVED from the simulated peak location, not looked up:
        verdict = "constant (diagonal)" if 35 < peak_angle < 55 \
            else "balanced (anti-diagonal)"
        print(f"{label:16s} | {str(cfg['dp_in_H']):11s} | {str(cfg['dp_in_V']):11s} | "
              f"{peak_angle:10.1f} deg | {verdict}")
    print("=" * 78)
    print(f"Figures and data saved to: {OUTPUT_DIRECTORY.relative_to(REPO_ROOT)}/")
    print("=" * 78)
    print()


# ------------------------------------------------------------
# MAIN
# ------------------------------------------------------------
if __name__ == "__main__":

    parser = argparse.ArgumentParser(description="Optical Deutsch algorithm simulation")
    parser.add_argument("--no-show", action="store_true",
                        help="save outputs without opening plot windows")
    args = parser.parse_args()

    # The summary table contains an em dash; make sure Windows consoles can print it.
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")

    OUTPUT_DIRECTORY.mkdir(exist_ok=True)

    results = {label: run_gate(label) for label in GATE_ORDER}

    fig1 = figure_lg_beam()
    fig2 = figure_malus_all(results)
    save_curves_csv(results)

    print_summary(results)

    if not args.no_show:
        # Both figures were created above and never closed, so this single
        # plt.show() call displays both windows at the same time.
        plt.show()
