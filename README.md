# TiltedDetector

This project contains the source codes for the upcoming tilted detector Medical Physics paper. Inside you will find two folders:

1. mc_sims is a GEANT4 project
2. matlab_analysis contains the codes to analyze the output of mc_sims

If you are interested in reproducing the results of this paper, I encourage to first download GEANT4 and compile and build some of the example applications. Once that is done, you can make and run the mc_sims project, which will produce log files in an output/ folder. The mc_sims project is itself branched from an older Med Phys paper and some of the code still has dangling references to this old project. Key files to check out include DetectorConstruction (which configures the GOS detector geometry) and PrimaryGeneratorAction (which does some of the file logging).