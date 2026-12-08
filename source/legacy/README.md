# The Python version (reference)

`BiaxialFlexuralStrengthCalculator.py` is the earlier Python/tkinter version of the calculator, unchanged.

`legacy_engine.py` holds its calculation classes (`StrengthCalculator`, `WeibullAnalysis`) copied verbatim (lines 152–264). The tests in `source/tests/fuzz/` run them side by side with the new engine to prove the results are the same.
