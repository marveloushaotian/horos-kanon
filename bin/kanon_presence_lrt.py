#!/usr/bin/env python3
"""The boundary likelihood-ratio test: is a screened plasmid record needed by the mixture?

For every plasmid-only record that passed the coverage screen, the record is
removed and only the records sharing a fragment class with it are refitted; all
others are held at the full fit. The statistic is twice the log-likelihood loss,
an upper bound on the fully refitted statistic, compared with the 95% point of
the 0.5*chi2_0 + 0.5*chi2_1 boundary mixture -- the null sits on the boundary of
the parameter space, so the usual chi2_1 point would be conservative.

A record with fragments compatible with it alone passes outright: removing it
would leave those fragments unexplained. Virus, chromosome and multi-category
records are not assessed, because the virus catalogue keeps near-identical
copies the test cannot separate.
"""

import argparse
import csv
import gzip
import json
import math
from pathlib import Path

import numpy as np

LRT_FIELDS = ['reference_id', 'shared_records', 'unique_fragments', 'statistic',
              'critical_value', 'converged', 'passes_boundary_lrt']


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--evidence', type=Path, required=True)
    p.add_argument('--quantify', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--critical-value', type=float, required=True)
    p.add_argument('--tolerance', type=float, required=True)
    p.add_argument('--max-updates', type=int, required=True)
    a = p.parse_args()
    if a.critical_value <= 0 or a.tolerance <= 0 or a.max_updates <= 0:
        p.error('Invalid critical value, tolerance or update cap')
    return a


class Mixture:
    """The same likelihood kanon_em fits: a class has probability sum_n theta_n * m_n / L_n."""

    def __init__(self, classes, lengths):
        classes = [row for row in classes if float(row['count']) > 0]
        self.names = sorted({n for row in classes for n, _m in row['members']})
        self.index = {n: i for i, n in enumerate(self.names)}
        sizes = [len(row['members']) for row in classes]
        self.counts = np.array([float(row['count']) for row in classes])
        self.target = np.array([self.index[n] for row in classes for n, _m in row['members']], dtype=np.int64)
        self.row = np.repeat(np.arange(len(classes)), sizes)
        self.likelihood = np.array([float(m) / lengths[n] for row in classes for n, m in row['members']])
        self.size = np.array(sizes)
        self.total = float(self.counts.sum())

    def update(self, theta):
        weighted = theta[self.target] * self.likelihood
        denom = np.bincount(self.row, weights=weighted, minlength=len(self.counts))
        if np.any(denom <= 0):
            return None
        return np.bincount(self.target, weights=weighted * (self.counts / denom)[self.row],
                           minlength=len(self.names)) / self.total

    def loglik(self, theta):
        den = np.bincount(self.row, weights=theta[self.target] * self.likelihood, minlength=len(self.counts))
        return float(self.counts @ np.log(den)) if np.all(den > 0) else -math.inf

    def unique_fragments(self):
        """Fragments compatible with one object only, per object."""
        only = self.size[self.row] == 1
        return dict(zip(self.names, np.bincount(self.target[only], weights=self.counts[self.row[only]],
                                                minlength=len(self.names))))

    def neighbours(self, name):
        """Objects sharing a class with `name`."""
        i = self.index[name]
        rows = set(self.row[self.target == i].tolist())
        mask = np.isin(self.row, list(rows))
        return {self.names[j] for j in set(self.target[mask].tolist())} - {name}


def squarem(mixture, theta, free, tolerance, max_updates):
    """The production solver, capped by EM updates rather than iterations.

    `free` is the mask of objects the refit may move; the rest keep their value.
    """
    theta = theta.copy()
    calls = 0
    bound = 1.0
    residual = math.inf

    def step(x):
        nonlocal calls
        out = mixture.update(x)
        calls += 1
        if out is None:
            return None
        held = np.where(free, out, x)
        total = held.sum()
        return held / total if total > 0 else None

    while calls < max_updates:
        one = step(theta)
        if one is None:
            raise ValueError('A fragment class has zero likelihood')
        residual = float(np.abs(one - theta).sum())
        if residual < tolerance:
            return one, dict(converged=True, updates=calls, residual=residual)
        two = step(one)
        if two is None:
            raise ValueError('A fragment class has zero likelihood')
        r, v = one - theta, (two - one) - (one - theta)
        vv = float(v @ v)
        alpha = min(bound, max(1.0, math.sqrt(float(r @ r) / vv))) if vv else 1.0
        baseline = mixture.loglik(two)
        candidate = two
        attempted = alpha
        while alpha > 1.0 + 1e-6:
            proposal = theta + 2 * alpha * r + alpha * alpha * v
            if np.all(proposal[two > 0] > 0) and np.all(proposal >= 0):
                proposal /= proposal.sum()
                stabilized = step(proposal)
                if stabilized is not None and mixture.loglik(stabilized) >= baseline:
                    candidate = stabilized
                    break
            alpha = (alpha + 1.0) / 2.0
        if attempted >= bound:
            bound *= 4.0
        theta = candidate
    return theta, dict(converged=False, updates=calls, residual=residual)


def main():
    a = parse_args()
    with gzip.open(a.evidence / 'classes.json.gz', 'rt') as f:
        data = json.load(f)
    with gzip.open(a.quantify / 'abundance.tsv.gz', 'rt') as f:
        abundance = {r['reference_id']: r for r in csv.DictReader(f, delimiter='\t')}
    with gzip.open(a.quantify / 'first.json.gz', 'rt') as f:
        start = json.load(f)['assigned']

    mixture = Mixture(data['classes'], data['lengths'])
    if not mixture.names:
        with gzip.open(a.output, 'wt') as out:
            csv.writer(out, delimiter='\t', lineterminator='\n').writerow(LRT_FIELDS)
        return

    theta = np.array([max(start.get(n, 0.0), 0.0) for n in mixture.names])
    theta = theta / theta.sum() if theta.sum() > 0 else np.full(len(mixture.names), 1 / len(mixture.names))
    full, full_state = squarem(mixture, theta, np.ones(len(mixture.names), dtype=bool),
                               a.tolerance, a.max_updates)
    full_ll = mixture.loglik(full)
    unique = mixture.unique_fragments()

    tested = [n for n, r in abundance.items()
              if r['high_coverage_screen'] == '1' and r['categories'] == 'plasmid'
              and n in mixture.index]

    with gzip.open(a.output, 'wt') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(LRT_FIELDS)
        for name in tested:
            i = mixture.index[name]
            if unique.get(name, 0) > 0:
                writer.writerow([name, 0, f'{unique[name]:.3f}', 'NA', a.critical_value, 'true', '1'])
                continue
            neighbours = mixture.neighbours(name)
            free = np.zeros(len(mixture.names), dtype=bool)
            for other in neighbours:
                free[mixture.index[other]] = True
            reduced = full.copy()
            reduced[i] = 0.0
            if reduced.sum() <= 0:
                writer.writerow([name, len(neighbours), '0', 'NA', a.critical_value, 'true', '1'])
                continue
            reduced /= reduced.sum()
            try:
                fitted, state = squarem(mixture, reduced, free, a.tolerance, a.max_updates)
            except ValueError:
                # Removing it leaves a class with no explanation at all
                writer.writerow([name, len(neighbours), '0', 'inf', a.critical_value, 'true', '1'])
                continue
            fitted[i] = 0.0
            statistic = 2 * (full_ll - mixture.loglik(fitted))
            converged = full_state['converged'] and state['converged']
            writer.writerow([
                name, len(neighbours), f'{unique.get(name, 0):.3f}', f'{statistic:.6f}',
                a.critical_value, 'true' if converged else 'false',
                ('1' if statistic >= a.critical_value else '0') if converged else 'not_determined',
            ])


if __name__ == '__main__':
    main()
