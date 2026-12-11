# data/

`lundberg_tables.py` holds reference values from

> R. E. Lundberg, P. A. McCuen, W. C. Reynolds, "Heat transfer in annular passages. Hydrodynamically developed
> laminar flow with arbitrarily prescribed wall temperatures or heat fluxes",
> Int. J. Heat Mass Transfer 6, 495-529 (1963).  (`Literature/Lundberg 1963.pdf`)

## Provenance

- Transcribed by eye from page images (150-260 dpi renders made with `tools/render_pdf_pages.py`).
  The PDF text layer was not used for numbers: it is badly garbled.
- Tables included: 2, 4, 5 (eigenvalues), 11 (first kind, inner step), 18 (fourth kind, outer wall heated).
- Printed dashes are stored as `None`. Printed "x_bar = infinity" rows use `float("inf")`.
  Paper notation "0.0_3 3921" (subscript 3) is stored as `3.921e-4`.

## Quality control

1. `tests/test_reference_data.py` checks lambda vs lambda^2, the Nusselt definition (Lundberg eq. 47), the
   small-x heat balance (eq. 46) and terminal values, directly on the transcribed numbers.
2. `tests/test_lundberg_analytical.py` compares the independent SciPy solution against the same numbers.
3. Rows that contradict the paper's own relations are listed in `KNOWN_INCONSISTENCIES` (kept as printed, with the
   verdict of the SciPy solution in the note). Decisive typographical fixes are listed in `PAPER_MISPRINTS`
   (corrected value stored).

## Not transcribed

Tables 1, 3, 6-10, 12-17 and the eigen-constant columns of Tables 2-5. Add them here when a later phase needs them.
