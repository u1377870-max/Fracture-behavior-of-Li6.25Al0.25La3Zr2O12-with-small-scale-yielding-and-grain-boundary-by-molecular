# Fracture mechanics and conventional mechanics methods for the paper
NOTICE: The loading-unloading is at the strain of 0.032, but the JIc, displacement map, stress map used the information at the strain of being 0.031. At 0.031, the crack is going to propagate. The 0.031 in the loading-unloading part should be 0.032 (0.031 is for consistency of words). The 0.031 loading-unloading Figure is in this drive above. The main conclusion does not change, including deviating from linear elastic, and residual strain=0.0011-0.0012. In my opinion, in this case (different case may have a bit of difference), the crack at strain=0.032 propagated a bit, which results in a larger Hysteresis loop, but when the unloading process, the crack surfaces contact with each other and the structure becomes solid again, and the cohesive zone is still there, which results in the residual strain which is similar to the case the crack does not propagate. People would like to see Zr lattice for the crack propagation information, but Zr lattice has large lattice space and people may not see it clearly. I would like to recommend that people could see the small crack propagation process with all of the atoms in the structure rather than only one type of atom, but large crack propagation, such as crack-grain boundary interaction, we could see it in Zr lattice.

The in.txt file is input file for MD simulation;
After opening it, you need to set the replicate number for the unit cell (initial structure relaxed by VASP), such as 2x40x100 for this work; Polycrystalline structure could be constructed by ATOMSK software, as mentioned in the paper;
Then relax the structure until energy is stable;
Then you need to define a rectangle region in the center of the plate, such as 1 nm width and 12 nm length; for both single-crystalline and polycrystalline;
After you obtain the structure, you need to adjust the atom number, such as delete frame atoms (Zr, O), to make sure the charge neutral;
Then run the relaxation with 10000 steps;
Then fix deform to generate the stress and displacement fields for single crystalline, or stress-strain data for polycrystalline;
I did not include the structure files in this drive because they are large, and you may construct the structure by yourself and use the method in the input files here to see the reproducibility. Or you may contact me, and I could share it with you.
Let me know if you have more questions or suggestions, and thank you for your attention.

