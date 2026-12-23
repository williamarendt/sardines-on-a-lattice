"""Exact Brent cycle finding for rule 3240 on a finite torus.

Returns the minimal eventual period and the minimal transient length.
Only a constant number of board states are retained.
Budget exhaustion means UNKNOWN, not absence of a cycle.
"""

import time

import numpy as np

from sardines.rule3240 import RULE_ID, step_torus


class BudgetExhausted(Exception):
    pass


def find_cycle(initial, max_evaluations=None, max_seconds=None):
    initial = np.asarray(initial, dtype=bool).copy()
    if initial.ndim != 2 or min(initial.shape) < 5:
        raise ValueError("Both torus dimensions must be at least 5.")
    started = time.monotonic()
    evaluations = 0
    period_proved = None

    def advance(state):
        nonlocal evaluations
        if max_evaluations is not None and evaluations >= max_evaluations:
            raise BudgetExhausted("evaluation_limit")
        if max_seconds is not None and time.monotonic() - started >= max_seconds:
            raise BudgetExhausted("time_limit")
        evaluations += 1
        return step_torus(state)

    try:
        power = period = 1
        tortoise = initial.copy()
        hare = advance(initial)
        while not np.array_equal(tortoise, hare):
            if power == period:
                tortoise = hare.copy()
                power *= 2
                period = 0
            hare = advance(hare)
            period += 1
        period_proved = period
        tortoise = initial.copy()
        hare = initial.copy()
        for _ in range(period):
            hare = advance(hare)
        transient = 0
        while not np.array_equal(tortoise, hare):
            tortoise = advance(tortoise)
            hare = advance(hare)
            transient += 1
        report = {
            "rule": RULE_ID,
            "status": "proved",
            "shape": list(initial.shape),
            "transient_mu": transient,
            "minimal_period_p": period,
            "first_fixed_point_time": transient if period == 1 else None,
            "hits_any_fixed_point": period == 1,
            "evaluations": evaluations,
            "elapsed_seconds": time.monotonic() - started,
            "method": "Brent with exact full-state comparisons",
        }
        return report, tortoise
    except BudgetExhausted as error:
        return {
            "rule": RULE_ID,
            "status": "unknown",
            "reason": str(error),
            "shape": list(initial.shape),
            "period_if_already_proved": period_proved,
            "transient_mu": None,
            "evaluations": evaluations,
            "elapsed_seconds": time.monotonic() - started,
        }, None
