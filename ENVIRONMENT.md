# Project Environment Notes

## Python / FEniCSx Setup

- **No `venv` is used for this project.** Building the required libraries (FEniCSx stack: dolfinx, basix, petsc4py, mpi4py) is not feasible in a virtual environment on this machine, so a **local conda install of FEniCSx** is used instead.
- This computer is an **Intel Mac** running **FEniCSx version 0.11**.

## Interpreter

All commands must use the full interpreter path:

```
/Users/jwager/miniforge3/envs/fenicsx-011/bin/python
```

- Python 3.12.13 (conda env `fenicsx-011`, under miniforge3)

## Verified package versions

| Package  | Version |
|----------|---------|
| dolfinx  | 0.11.0  |
| basix    | 0.11.0  |
| petsc4py | 3.25.4  |
| numpy    | 2.5.2   |
| scipy    | 1.18.0  |
| matplotlib | 3.11.1 |
| gmsh     | 4.15.2  |
| pyvista  | 0.48.4  |
| meshio   | 5.3.5   |

## Notes

- Cantera is **not** needed for this project.
- Do not attempt to create a local `venv` or `pip install` the FEniCSx stack — use the conda env above.

## Additions (session 1)

- **PyMuPDF** (`import pymupdf`) was installed into `fenicsx-011` with mamba/conda-forge. It is used only by
  `tools/render_pdf_pages.py` to render PDF pages (the OCR text layer of the Lundberg PDF is unreliable).
- **pytest 9.1.1** is available in `fenicsx-011`. Run tests from the project root:
  `/Users/jwager/miniforge3/envs/fenicsx-011/bin/python -m pytest tests -q`.
- `larch2024` (`/Users/jwager/miniforge3/envs/larch2024`) was inspected and **rejected**: it has no dolfinx, basix,
  gmsh, petsc4py, mpi4py or pytest. It is not used by this project.
- The Pylance warning "Import pytest could not be resolved" in the editor only means VS Code is pointing at another
  interpreter. Select `fenicsx-011` as the interpreter to clear it. It does not affect the test runs above.
