# Four-state kinetics

**Question:** How accurately can we estimate a committor or mean first-passage time under a fixed trajectory budget?

This is an organiser-created continuous-time Markov chain with exact answers. It is not LJ38, Gen-COMPAS or molecular dynamics.

```sh
python3 challenges/toy-kinetics/benchmark.py
python3 -m unittest discover -s challenges/toy-kinetics -p "test_*.py"
```

Use the row-source convention with time in arbitrary units. Compute the probability of reaching 3 before 0 and the mean first-passage time to 3. Compare the linear solves with independent event-driven trajectories. Normalise uncertainty by the amount of sampling, hold out seeds and report unsuccessful attempts. Do not change the physical generator when claiming a more efficient estimator.

Exact checks: the committor is `[0, 1/6, 20/21, 1]` and the mean first-passage time from state 0 is `79/11` time units. Doubling every rate leaves the committor unchanged and halves the MFPT. Treat this as an open calibration task, not a blind test.
