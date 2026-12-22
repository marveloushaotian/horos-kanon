#!/usr/bin/env python3
"""The fragment-mixture EM of Kanon, with monotone SQUAREM extrapolation.

A fragment compatibility class is a set of reference objects a fragment aligns
to equally well, with a multiplicity `m` per object (the number of distinct
placements). The mixture gives a class the probability

    P(class) = sum_n theta_n * m_n / length_n

and EM allocates each class's fragments across its members in proportion to it.
Extrapolated steps are accepted only when they are no worse than two ordinary
EM updates, so the fit stays monotone in the likelihood.

Reference: Varadhan and Roland (2008), doi:10.1111/j.1467-9469.2007.00585.x.

This file is a library; kanon_quantify.py and kanon_presence_lrt.py import it.
"""

import math


def fit(classes, lengths, allowed=None, max_iterations=20000, tolerance=1e-7, initial=None):
    """Allocate fragments over the objects of `classes`.

    classes:  [{'count': float, 'members': [(object, multiplicity), ...]}, ...]
    lengths:  {object: length in bases}
    allowed:  objects the refit may use; the rest are held out
    initial:  a starting point, e.g. the first fit's assignment

    Returns the assignment, the fit's state, and what it does not prove.
    """
    import numpy as np

    kept = []
    discarded = 0.0
    for row in classes:
        count = float(row['count'])
        if not math.isfinite(count) or count < 0:
            raise ValueError('Invalid class count')
        members = [(n, float(m)) for n, m in row['members'] if allowed is None or n in allowed]
        if len({n for n, _m in members}) != len(members):
            raise ValueError('A class lists one object twice')
        if any(n not in lengths or lengths[n] <= 0 or m <= 0 or not math.isfinite(m) for n, m in members):
            raise ValueError('A class member has no length or no multiplicity')
        if members and count:
            kept.append((count, members))
        else:
            # A fragment whose every object was held out is unassignable, and
            # stays counted as such rather than being dropped
            discarded += count

    names = sorted({n for _c, members in kept for n, _m in members})
    if not names:
        return dict(assigned={}, density={}, assignable_fragments=0.0,
                    unassignable_fragments=discarded, iterations=0, converged=True,
                    log_likelihood=None, em_updates=0, residual=0.0)

    index = {n: i for i, n in enumerate(names)}
    total = sum(c for c, _m in kept)
    target = np.array([index[n] for _c, members in kept for n, _m in members], dtype=np.int64)
    row_index = np.repeat(np.arange(len(kept)), [len(members) for _c, members in kept])
    likelihood = np.array([m / lengths[n] for _c, members in kept for n, m in members])
    counts = np.array([c for c, _m in kept])

    theta = (np.full(len(names), 1 / len(names)) if initial is None
             else np.array([max(initial.get(n, 0.0), 0.0) for n in names], dtype=float))
    if theta.sum() <= 0:
        theta = np.full(len(names), 1 / len(names))
    theta /= theta.sum()

    calls = 0

    def update(x):
        nonlocal calls
        weighted = x[target] * likelihood
        denom = np.bincount(row_index, weights=weighted, minlength=len(kept))
        if np.any(denom <= 0):
            return None
        calls += 1
        return np.bincount(target, weights=weighted * (counts / denom)[row_index],
                           minlength=len(names)) / total

    def loglik(x):
        den = np.bincount(row_index, weights=x[target] * likelihood, minlength=len(kept))
        return float(counts @ np.log(den)) if np.all(den > 0) else -math.inf

    converged = False
    accepted = rejected = 0
    bound = 1.0
    residual = math.inf
    iteration = 0
    for iteration in range(1, max_iterations + 1):
        one = update(theta)
        if one is None:
            raise ValueError('A fragment class has zero likelihood')
        residual = float(np.abs(one - theta).sum())
        if residual < tolerance:
            theta = one
            converged = True
            break
        two = update(one)
        r = one - theta
        v = (two - one) - r
        vv = float(v @ v)
        alpha = min(bound, max(1.0, math.sqrt(float(r @ r) / vv))) if vv else 1.0
        baseline = loglik(two)
        candidate = two
        attempted = alpha
        # Keep positive components: clipping an extrapolation to zero can create
        # an absorbing, suboptimal boundary that still passes the residual test
        while alpha > 1.0 + 1e-6:
            proposal = theta + 2 * alpha * r + alpha * alpha * v
            if np.all(proposal[two > 0] > 0) and np.all(proposal >= 0):
                proposal /= proposal.sum()
                stabilized = update(proposal)
                if stabilized is not None and loglik(stabilized) >= baseline:
                    candidate = stabilized
                    accepted += 1
                    break
            rejected += 1
            alpha = (alpha + 1.0) / 2.0
        if attempted >= bound:
            bound *= 4.0
        theta = candidate

    assigned = {n: float(theta[i]) * total for n, i in index.items()}
    if not math.isclose(sum(assigned.values()), total, rel_tol=1e-9, abs_tol=1e-7):
        raise ValueError('Fragment mass was lost')
    return dict(
        assigned=assigned,
        density={n: c / lengths[n] for n, c in assigned.items()},
        assignable_fragments=total,
        unassignable_fragments=discarded,
        iterations=iteration,
        converged=converged,
        log_likelihood=loglik(theta),
        em_updates=calls,
        residual=residual,
        accepted_extrapolations=accepted,
        rejected_extrapolations=rejected,
        solver='monotone_squarem',
        limitation='A point estimate does not prove molecular identifiability',
    )


def identifiability(classes, lengths, assigned):
    """Group objects the data cannot separate.

    Objects that only ever appear together in the same classes are one
    component: their fragments can be moved between them without changing the
    likelihood. Such a component keeps its uncertainty and is never removed for
    being below a fragment threshold -- the estimate is of the group, not of a
    member.
    """
    signature = {}
    for i, row in enumerate(classes):
        if not float(row['count']):
            continue
        for n, _m in row['members']:
            if n in lengths:
                signature.setdefault(n, set()).add(i)
    components = {}
    for name, classes_of in signature.items():
        components.setdefault(frozenset(classes_of), []).append(name)
    out = []
    deficient = []
    for members in components.values():
        members = sorted(members)
        status = 'full_rank' if len(members) == 1 else 'confounded'
        if status != 'full_rank':
            deficient.extend(members)
        out.append(dict(members=members, status=status,
                        assigned=[n in assigned for n in members]))
    return out, deficient
