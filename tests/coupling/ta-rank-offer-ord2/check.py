#!/usr/bin/env python3
"""ta-rank-offer-ord2: ta-rank-offer at gas order 2 (its docstring)."""
import os
import runpy
import sys

sys.argv.append("--ord2")
runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "ta-rank-offer", "check.py"), run_name="__main__")
