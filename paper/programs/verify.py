"""Run the exact rational checks described in the reproducibility appendix.

Python 3.10 or later (tested with 3.10 and 3.13), standard library only.
Usage, from the source directory: python3 programs/verify.py
"""
import os
import runpy

runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "exact_checks.py"),
               run_name="__main__")
