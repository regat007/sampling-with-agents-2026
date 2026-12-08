# Rare Events from Kinetic Transition Networks with Discrete Path Sampling

**Question:** How efficiently can we converge the rates for a rare event?

## Running the examples

You need the PATHSAMPLE and OPTIM executables in your path. 
Both programs can be compiled using cmake from the tarball source.

There are four databases, all started from an initial path between the lowest
fcc and icosahedral minima for LJ38 treated in the OPTIM examples.

```sh
expand.CONNECTUNC expand the database by connecting unconnected minima
expand.UNTRAP expand the database by removing frustration
expand.SHORTCUT expand the database by shortcut attempts based on distance
expand.SHORTCUT.BARRIER expand the database by shortcut attempts to remove barriers
```

In each case you cd to the chosen directory and run PATHSAMPLE. The number of cycles
and cores is set in the pathdata file.

The current landscape can be visualised by running the disconnectionDPS program in the
directory containing the PATHSAMPLE database (compilation from source in the tarball).
The resulting disconnectivity graph will be found in tree.ps and can be inspected using gv
or any other PostScript viewer.

The progress of the kinetics can be checked in each directory using gnuplot and loading
the file NGT.plot (NGT stands for new graph transformation, which is used to get the mean
first passage time within a Markov assumption).

The current fastest path for the SHORTCUT runs can be seen with gnuplot by loading
Epath.plot.

The free energy (harmonic vibrational normal mode approximation) for the fastest discrete
path can be visualised by running the script makefree.sh and then running gnuplot
and loading free.plot.
