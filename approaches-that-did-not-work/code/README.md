# Programs

Small check programs and their recorded outputs, grouped by the note they belong to. They were written by AI (Claude, Anthropic) in December 2026 and are published as they were used, with file paths made relative. Licence: MIT (`LICENSE` in this folder).

Each program states its usage in its first lines. Most are plain Python 3 with `numpy`; some need `scipy` (LP with HiGHS), `sympy`, `mpmath`, `python-flint`, `python-sat` (PySAT) or `ortools` (CP-SAT). C/C++ files are compiled with any C compiler (`gcc -O2 file.c -o file`). Outputs (`*.out`, `*.txt`, `*.log`, `*.json`) are the ones recorded at the time; they were not all regenerated for this collection.

| folder | note | contents |
|---|---|---|
| `order18-far-fields/` | [order-18-meta-principle-and-far-fields](../notes/order-18-meta-principle-and-far-fields.md) | p-adic twins, Krein conditions, small checks |
