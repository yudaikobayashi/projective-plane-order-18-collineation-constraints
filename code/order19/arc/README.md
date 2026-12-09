# Invariant maximal arcs of degree 3 (order 19), Theorem "no sigma-invariant maximal arc of degree 3"

Case a = 1 of the paper (a = 0 is Proposition nohyp19). Two programs, written independently.

| File | What |
|---|---|
| `arc19r.cpp` | Program 1: enumerates the base classes with a = 1 up to multipliers (455 subtasks) and tests each (stage 1: every block lies in an admissible set; stage 2: exact cover of the 180 translates by 15 admissible sets). |
| `driver_arc19r.py` | Resumable parallel driver for program 1 (`run_<tag>/done.txt`). |
| `done_arc19r.txt` | Record of the complete run of program 1 (455 subtask lines, plus one line `INCOMPLETE timeout` whose subtask was re-run alone). |
| `av.cpp` | Program 2: enumerates the O_k part first (canonical under multipliers), attaches the O_i part by one exact cover, and for each base class lists all admissible sets (rejects if fewer than 15, else exact cover). |
| `driver_av.py` | Resumable driver for program 2: a seeded 5% sample in `check` mode, the rest in `count` mode; `full` checks every subtask. |
| `done_av.txt`, `sample_av.txt` | Record of the run of program 2 (2101 subtasks, 106 of them checked) and the sample. |
| `den.py` | Positive control: Denniston arcs in PG(2,16) invariant under a collineation of order 17, in the input format of `av`. |

## Build

```
g++ -O2 -o arc19r.exe arc19r.cpp
g++ -O2 -o av.exe av.cpp
```

The drivers expect the executables next to them (Windows names `*.exe`; they start the workers with BelowNormal priority).

## Reproduce

```
python driver_arc19r.py 14 a1        # program 1, about 40 core hours in total
python driver_av.py 14               # program 2: count everything, check the 5% sample (about 80 core hours)
python driver_av.py 14 full          # program 2: check every subtask (about 540 core hours)
```

Expected numbers:

- Program 1: 455 subtasks; the sum of `canon` over the subtask lines is **107,592,864**; `stage1 0 stage2 0` on every line; all `surv_*` files empty.
- Program 2: 2101 subtasks; the sum of `canon` is **107,592,864** (same as program 1); the `check` lines (106 in the sample run) have `checked` summing to **5,431,732**, `covall 0 pass2 0`, and the histogram `hist` of the number of admissible sets per base class has maximum **10** (15 are needed).

Summing the records shipped here:

```
awk '!/INCOMPLETE/{for(i=1;i<=NF;i++){if($i=="canon")c+=$(i+1);if($i=="stage1")s+=$(i+1)}} END{print c, s}' done_arc19r.txt   # 107592864 0
awk '{for(i=1;i<=NF;i++){if($i=="canon")c+=$(i+1);if($i=="checked")k+=$(i+1)}} END{print NR, c, k}' done_av.txt                 # 2101 107592864 5431732
```

Status (9 December 2026): the complete check by program 2 (`full`) is in progress; the paper states the 5.05% sample.

## Controls

- p = 13 (planes of order 12): both programs give 1210 base classes with a = 1 up to multipliers, and reject all base classes (in accordance with Janko and van Trung).
- PG(2,16) with a collineation of order 17: `python den.py ctrl` writes the base classes of Denniston arcs (degree 4, and the regular hyperoval, degree 2) in the input format of `av checkfile`; program 1 has the generic mode `arc19r check p D file` (see the usage lines at the top of each program). For the arc of degree 4 both programs find exactly the 12 admissible sets of the plane and the cover.
