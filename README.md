# A finite criterion for non-percolation of the planar contact process and the bound lambda_p > 0.444

Zenodo: [doi:10.5281/zenodo.24944212](https://doi.org/10.5281/zenodo.24944212) (all versions).

Yitzchak Shmalo

`main.tex` and [`main.pdf`](main.pdf) are the paper. `code/` and `data/` hold the computations of Section 6.

- `code/skeleton.py` enumerates the skeleton steps of the proof of Theorem 1.1; output `data/skeleton.txt`.
- `code/boundary_relations.cpp` computes the rounded 4x4 wired-tile law after 500 updates from the upward-rounded product measure of density 2/3; `boundary_relations 4 444 1000 500 --source src.tsv` writes the source relation masses.
- `python3 -B code/offset_square.py src.tsv data/offset_profile_0444.txt 55599 100000 off` builds the two comparisons (C1) and (C2) of Section 5 with the cell law of `data/offset_profile_0444.txt` and runs the single-site-addition flow; `code/boundary_full_order.cpp` runs the Dinic flow on all covering pairs of the relation order.
- `code/verify_offset_source.py 444 1000 500 <source>` recomputes the source masses by summing incoming transitions on configuration orbits.
- `data/offset_square_flows.txt` records the totals: at rate 444/1000 both flows transport 31464158593377206 units in (C1) and 18318232809908605 units in (C2), and all 1105 source relation masses agree between the two methods.

The C++ programs compile with `g++ -O2 -std=c++17`; the Python scripts need Python 3 with NumPy.
All commands above were rerun from these files; they reproduce the totals in data/offset_square_flows.txt and data/skeleton.txt exactly.
