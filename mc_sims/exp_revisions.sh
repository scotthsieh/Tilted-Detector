
# Main results at 60 & 120 keV

# Inputs are 
#   detector choice (0, 1, 9): sets the pitch to 1 mm, 0.5 mm, or 0.75 mm respectively
#   x offset for focal spot, mm [note that z is fixed at 1 meter away]
#   y offset for focal spot, mm
#   source generation selection: 0 for random, 3 for raster scan *
#   output file name 
# 
# Raster scan mode is used for MTF-related measurements, and hardcores the number of events. 
# For tilt, 0.1 mm reflector / 3 mm depth * 1000 mm = 33.33
# Then 0.08 mm / 1.5 mm * 1000 mm = 80

~/geant4_workdir/bin/Darwin-clang/tiltfom mono60_36k_events.mac 0 0.0 0.0 3 output/60keV_conv_1_scan.out &
~/geant4_workdir/bin/Darwin-clang/tiltfom mono60_36k_events.mac 1 0.0 0.0 3 output/60keV_conv_0p5_scan.out &
~/geant4_workdir/bin/Darwin-clang/tiltfom mono60_36k_events.mac 1 53.3333 53.3333 3 output/60keV_tilt_0p5_scan.out &

~/geant4_workdir/bin/Darwin-clang/tiltfom mono120_36k_events.mac 0 0.0 0.0 3 output/120keV_conv_1_scan.out &
~/geant4_workdir/bin/Darwin-clang/tiltfom mono120_36k_events.mac 1 0.0 0.0 3 output/120keV_conv_0p5_scan.out &
~/geant4_workdir/bin/Darwin-clang/tiltfom mono120_36k_events.mac 1 53.3333 53.3333 3 output/120keV_tilt_0p5_scan.out 

# '
# Auxiliary analyses: DQE with ASG

# fast version

~/geant4_workdir/bin/Darwin-clang/tiltfom mono120_3600_events.mac 0 0.0 0.0 0 output/dqe0_conv_1_scan.out &
~/geant4_workdir/bin/Darwin-clang/tiltfom mono120_3600_events.mac 1 0.0 0.0 0 output/dqe0_conv_0p5_scan.out &
~/geant4_workdir/bin/Darwin-clang/tiltfom mono120_3600_events.mac 1 53.3333 53.3333 0 output/dqe0_tilt_0p5_scan.out 

# real version

~/geant4_workdir/bin/Darwin-clang/tiltfom macro_120.mac 0 0.0 0.0 0 output/dqe0_conv_1_scan.out &
~/geant4_workdir/bin/Darwin-clang/tiltfom macro_120.mac 1 0.0 0.0 0 output/dqe0_conv_0p5_scan.out &
~/geant4_workdir/bin/Darwin-clang/tiltfom macro_120.mac 1 53.3333 53.3333 0 output/dqe0_tilt_0p5_scan.out 

~/geant4_workdir/bin/Darwin-clang/tiltfom macro_120.mac 9 53.33 53.33 0 output/dqe0_tilt_075_scan.out &
~/geant4_workdir/bin/Darwin-clang/tiltfom macro_120.mac 1 80.0 80.0 0 output/dqe0_15xtilt_5_scan.out &
~/geant4_workdir/bin/Darwin-clang/tiltfom macro_120.mac 1 106.66 106.66 0 output/dqe0_20xtilt_5_scan.out &

~/geant4_workdir/bin/Darwin-clang/tiltfom mono60_36k_events.mac 1 50.0 50.0 3 output/60keV_tilt15x_scan.out &
~/geant4_workdir/bin/Darwin-clang/tiltfom mono60_36k_events.mac 1 66.66 66.66 3 output/60keV_tilt20x_scan.out &
~/geant4_workdir/bin/Darwin-clang/tiltfom mono60_36k_events.mac 9 33.33 33.33 3 output/60keV_tilt_75_scan.out &

'