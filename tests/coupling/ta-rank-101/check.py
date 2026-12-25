#!/usr/bin/env python3
"""ta-rank-101: time-accurate block mode, the runs of tools/ta_rank.py (its docstring gives the rules), and the
ballistic leg (ta_rank.ballistic: step-events-e1 at 2 ranks against the closed forms of free flight).

Usage: check.py <mpiexec> <numproc-flag> <stepdrive>"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
from ta_rank import ballistic, named, run_case  # noqa: E402

run_case(named("ta-rank-101"), sys.argv, extra=ballistic)
