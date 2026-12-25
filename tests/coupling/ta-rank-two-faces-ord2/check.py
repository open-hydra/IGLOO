#!/usr/bin/env python3
"""ta-rank-two-faces-ord2: time-accurate block mode, the runs of tools/ta_rank.py (its docstring gives the rules).

Usage: check.py <mpiexec> <numproc-flag> <stepdrive>"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
from ta_rank import named, run_case  # noqa: E402

run_case(named("ta-rank-two-faces-ord2"), sys.argv)
