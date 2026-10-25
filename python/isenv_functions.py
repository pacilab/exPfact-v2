"""
Isotopic Envelope Utility Functions for HDX-MS

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Helper functions used by isotopic_envelope.py to predict and compare
    isotopic envelopes. Provides deuterium uptake/back-exchange kinetics
    for individual residues and whole peptides, combinatorial probability
    calculations for isotopic envelope generation (an exact Poisson-binomial
    convolution, fast for any peptide length), and convolution of a
    starting (natural abundance) envelope with the forward or back
    exchange distribution over time.

Inputs:
    Protection factors (ln P), intrinsic exchange rates (kint/kback),
    labeling/back-exchange times, and an initial isotopic distribution
    (fr0), supplied by the calling script.

Outputs:
    Return values only (uptake fractions, envelope probability arrays,
    convolved envelopes) — this module performs no file I/O itself.
"""

import pandas as pd
import numpy as np
import glob
import re
from sklearn.metrics import r2_score

from read import read_assignments, read_seq, read_pfact, read_time_points
from kint import calculate_kint_for_sequence
from kback import calculate_kback_for_sequence
from Hisotope import fully_protonated_envelope


def tryint(s):
    """Try to convert a string to integer, fallback to original string."""
    try:
        return int(s)
    except Exception:
        return s


def alphanum_key(s):
    """Split string into a list of strings and integers for natural sorting."""
    return [tryint(c) for c in re.split(r'([0-9]+)', s)]


def natural_sort(lst):
    """Sort list of filenames or strings in human-readable order."""
    lst.sort(key=alphanum_key)


# Times are in hours, matching kint and kback, which are in hr^-1.

def deuterium_uptake(t, kint, lnp):
    """
    Calculate total fractional deuterium uptake at time t (hours).
    """
    p = np.exp(lnp)
    total = 0.0
    count = 0
    for i in range(len(kint)):
        if kint[i] >= 0:
            count += 1
            total += np.exp(-kint[i] / p[i] * t)
    return (count - total) / count if count else 0.0


def single_deuterium_uptake(t, kint, lnp):
    """Probability that one residue has exchanged by time t (hours)."""
    p = np.exp(lnp)
    return 1 - np.exp(-kint / p * t) if kint > 0 else 0


def single_deuterium_downtake(t, kback, lnp):
    """Probability that one residue has back-exchanged by time t (hours)."""
    p = np.exp(lnp)
    return 1 - np.exp(-kback / p * t) if kback > 0 else 0


def poisson_binomial(probabilities):
    """
    Distribution of the number of exchanged residues, each an independent
    trial with its own probability: built by convolving one residue at a
    time, O(n^2) instead of enumerating all 2^n subsets.
    """
    dist = np.array([1.0])
    for q in probabilities:
        q = min(max(float(q), 0.0), 1.0)
        nxt = np.zeros(len(dist) + 1)
        nxt[:-1] += dist * (1.0 - q)
        nxt[1:] += dist * q
        dist = nxt
    return dist


def probability_uptake(k, t, kint, lnp):
    """Probability that exactly k residues exchanged at time t (forward)."""
    dist = poisson_binomial([single_deuterium_uptake(t, kint[j], lnp[j]) for j in range(len(kint))])
    return float(dist[k]) if 0 <= k < len(dist) else 0.0


def probability_downtake(k, t, kint, lnp):
    """Probability that exactly k residues exchanged at time t (back-exchange)."""
    dist = poisson_binomial([single_deuterium_downtake(t, kint[j], lnp[j]) for j in range(len(kint))])
    return float(dist[k]) if 0 <= k < len(dist) else 0.0


def isotopic_envelope(t, kint, lnp, exchange):
    """Envelope probability distribution (length 2*len(kint)) for forward or back exchange."""
    single = single_deuterium_uptake if exchange == 'f' else single_deuterium_downtake
    dist = poisson_binomial([single(t, kint[j], lnp[j]) for j in range(len(kint))])
    envelope = np.zeros(2 * len(kint))
    n = min(len(dist), len(envelope))
    envelope[:n] = dist[:n]
    return list(envelope)


def centered_isotopic_envelope(t, kint, lnp, fr0):
    """Convolves fr0 with forward isotopic exchange at time t."""
    fr = isotopic_envelope(t, kint, lnp, exchange='f')
    f = np.zeros(len(fr0))
    for i in range(len(f)):
        for j in range(i + 1):
            if i - j < len(fr0) and j < len(fr):
                f[i] += fr0[i - j] * fr[j]
    return f


def back_centered_isotopic_envelope(t, kint, lnp, fr0):
    """Convolves fr0 with back-exchange envelope at time t."""
    fr = isotopic_envelope(t, kint, lnp, exchange='b')
    f = np.zeros(len(fr0))
    for i in range(len(f)):
        for j in range(len(f) - i):
            if i + j < len(fr0) and j < len(fr):
                f[i] += fr0[i + j] * fr[j]
    return [val / sum(f) * 100 for val in f] if sum(f) != 0 else f


def predict_isotopic_envelope(ass_file, seq_file, temperature, pH,
                              lnp_file, times_file, pep, charge_state,
                              exchange, out_file, pi0_file=''):
    """
    Predict and write isotopic envelopes at all timepoints.
    Handles both forward and back-exchange.
    """
    seq = read_seq(seq_file)
    times = read_time_points(times_file)
    ass = read_assignments(ass_file)
    start_res, end_res = ass[int(pep) - 1][1:3]

    if exchange == 'f':
        kint, _ = calculate_kint_for_sequence(1, len(seq), seq, float(temperature), float(pH))
    else:
        kint, _ = calculate_kback_for_sequence(1, len(seq), seq, float(temperature), float(pH))
    # Exchange window: residues start+1..end (the first amide of a peptide
    # back-exchanges too fast to report). The natural-abundance envelope is
    # that of the whole peptide, residues start..end.
    kint = kint[start_res:end_res]
    lnP = read_pfact(lnp_file)[start_res:end_res]
    peptide_seq = seq[start_res - 1:end_res]

    if exchange == 'f':
        pi0 = fully_protonated_envelope(peptide_seq, charge_state)
        mass = list(pi0.keys())
        fr0 = list(pi0.values())
        while len(mass) <= 2 * len(kint):
            mass.append((mass[-1] + 1.00627 * charge_state) / charge_state)
            fr0.append(0.0)
    else:
        pi0 = pd.read_csv(pi0_file, skiprows=1, header=None, sep=r"\s+")
        mass = list(pi0[1])
        u_fr0 = list(pi0[2])
        fr0 = centered_isotopic_envelope(0, kint, lnP, u_fr0)

    for i, t in enumerate(times):
        if exchange == 'f':
            f1 = centered_isotopic_envelope(t, kint, lnP, fr0)
        else:
            f1 = back_centered_isotopic_envelope(t, kint, lnP, fr0)

        f1 = [val / sum(f1) * 100 for val in f1]
        with open(f"{out_file}.{i}.isot", 'w') as f:
            f.write(f"# {peptide_seq}\n")
            for j, (mz, intensity) in enumerate(zip(mass, f1)):
                rel = intensity / max(f1) * 100 if max(f1) != 0 else 0
                f.write(f"{j}\t{mz:.5f}\t{intensity:.2f}\t{rel:.2f}\n")


def generate_back_exchange_time_points(start=-5, end=5, num=500):
    """
    Generate logarithmically spaced time points for back exchange simulation.
    """
    times = np.logspace(start, end, num)
    with open("back.times", 'w') as f:
        for t in times:
            f.write(f"{t:.15f}\n")


def sticks_from_experimental_envelope(exp_env, corr_env, z):
    """
    Project experimental data into stick format by aligning with theoretical mass axis.
    """
    mass = list(corr_env[1])
    fr = np.zeros(len(mass))
    for mz, intensity in zip(exp_env[0], exp_env[1]):
        for j, ref_mz in enumerate(mass):
            if ref_mz - 0.5 < mz * z < ref_mz + 0.5:
                fr[j] += intensity
    return mass, (fr / sum(fr)) * 100 if sum(fr) > 0 else fr


def compare_predictions(fr, prefix):
    """
    Compare predictions from .isot files against a reference envelope.

    Returns
    -------
    pd.DataFrame
        DataFrame with filenames, timepoints, and R² scores.
    """
    times = read_time_points("back.times")
    files = glob.glob(prefix)
    natural_sort(files)

    scores = []
    for f in files:
        back_env = pd.read_csv(f, header=None, sep='\t', skiprows=1)
        scores.append(r2_score(fr, back_env[2]))

    return pd.DataFrame({"file": files, "time": times, "r2_score": scores})
