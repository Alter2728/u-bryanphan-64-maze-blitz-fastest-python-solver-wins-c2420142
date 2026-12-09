# 64-Maze Blitz: Fastest Python Solver Wins

[![make.fun · u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/Alter2728/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/Alter2728/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

Entry for make.fun bounty `u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142`.

A batch maze solver in Python 3.13, standard library only. It reads the
batch of mazes from the single file in `/input` and writes one line per
maze to `/output`: the minimum number of 4-directional steps from `S`
to `E`, or `-1` if unreachable.

## How it works

- **Bit-parallel BFS** — each maze becomes one big integer with one bit
  per cell (stride `C+1`, the newline column acting as a wall that stops
  left/right wrap). One BFS layer is four shifts and an AND against the
  unseen-open mask, executed in C; layers run four at a time between
  checks for the exit.
- **C-speed parsing** — `bytes.translate` maps walls to 0 and open cells
  to 1, `int.from_bytes` lifts that to an integer, and three mask/shift
  stages pack the open bits to one bit per cell.
- **Corridor fallback** — bit-parallel layers cost the same however thin
  the frontier is, so when the search is deep and the frontier has shrunk
  to a few cells (serpentine or perfect mazes with thousand-step paths),
  the solver switches to a per-cell BFS from the frontier, or, for a
  frontier of at most two cells, to Dijkstra over junction cells walking
  corridors with `bytes.find` run jumps. Both continuations are exact.

## Run it

```sh
python3 main.py
```

Input: `/input/<id>.in` — first line `T`, then per maze `R C` followed
by `R` lines of `.`, `#`, `S`, `E`. Output: `/output/<id>.out`, one
shortest-path length (or `-1`) per line. With no `/input` directory it
reads standard input and writes standard output, so the public sample
can be piped through it.
