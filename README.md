# J-integral-sensivity-for-Li6.25Al0.25La3Zr2O12-A-MD-study
Input file example for the PCCP paper;
The in.txt file is input file for MD simulation;
After opening it, you need to set the replicate number for the unit cell (initial structure relaxed by VASP), such as 2x40x100 for this work;
Then relax the structure until energy is stable;
Then you need to define a cubic region in the center of the plate, such as 1 nm width and 12 nm length;
After you obtain the strucure, you need to adjust the atom number, such as delete frame atoms (Zr, O), to make sure the charge neutral
Then run the relaxation with 10000 steps;
Then fix deform to generate the stress and displacement fields.
