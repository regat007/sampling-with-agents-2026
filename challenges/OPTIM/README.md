# Calculating Pathways with OPTIM

**Question:** How efficiently can we calculate a connected path between target configurations?

## Running the examples

You need the OPTIM executable in your path. 
OPTIM can be compiled using cmake from the tarball source.

There are several subdirectories for the LJ38 cluster involving different end minima
or search scenarios:


```sh
one.ts a connection attempt for two minima linked by a single transition state
perm.15.initial.images connection attempt between lowest fcc and icosahedral minima with 15 initial images
perm.21.initial.images connection attempt between lowest fcc and icosahedral minima with 21 initial images
noperm connection attempt between lowest fcc and icosahedral minima without permutational alignment
```

In each case you cd to the chosen directory and run OPTIM. 
The workflow is described in the slide OPTIM.workflow.pdf.

