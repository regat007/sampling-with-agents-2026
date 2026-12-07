# Global Optimisation with basin-hopping using GMIN

**Question:** How long does it take to find the global minimum of the target system?

## Running the examples

You need the GMIN executable in your path. 
GMIN can be compiled using cmake from the tarball source.
The script stats.sh requires the random coordinate generation program rancoords, and the
post-processing to produce the mean first-encounter probability statistics requires
program gminconv2.

rancoords.f90 and gminconv2.f90 are in the current directory can be compiled with gfortran.

cd to the chosen directory and run the
script stats.sh. The script has three arguments, the data file extension (default example1),
the random number seed (default 1), and the number of random starting configurations (default 10).
All the data files supplied are named data.example1.

