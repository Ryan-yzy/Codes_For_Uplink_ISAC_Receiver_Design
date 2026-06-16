Codes for uplink ISAC receiver design
=====================================

This repository contains the Simul_PAR / Angle Estimation MATLAB package for
uplink ISAC joint communication detection, radar channel estimation, and
AoA/AoD angle estimation.

Main entry scripts
------------------
- Simul_PAR.m
  - Active path: EXPP communication-symbol detection plus radar channel
    estimation.
  - Default setup: simulationtime = 100, Nt = 8, Mr = 8, Mt = 4, L = 16.
  - Radar waveform: random complex Gaussian matrix.
  - Main outputs: average runtime, BER_EXPP, Estim_err_ProEXPP, PER1, and
    estimation error on correctly detected blocks.

- Simul_Angle_Estimation.m
  - Active path: EXPP detection plus CS/OMP-based 2D angle estimation.
  - Default setup: simulationtime = 20000, Nt = 8, Mr = 8, Mt = 8, L = 16.
  - Radar waveform: first Mt rows of a normalized L x L DFT matrix.
  - Pc = 0 in the current script, so the active setup is mainly a sensing-only
    angle-estimation test.
  - Main outputs: BER_EXPP, average RMSE, percentage of RMSE < 2 degrees,
    average RMSE for samples below 5 degrees, and RMSE min/max/median/std.

Active dependencies
-------------------
- Shared setup:
  - Gray_map.m
  - generateRadarChannel.m

- Used by Simul_PAR.m:
  - Mixed_Integer_Detection_EXPP_Tradeoff.m
  - HOTML_iterative_Rand.m

- Used by Simul_Angle_Estimation.m:
  - Mixed_Integer_Detection_CS.m
  - HOTML_iterative_Rand.m
  - extractAnglesCS.m
  - calculateAngleRMSE.m
  - plotSimpleAngleComparison.m

Function notes
--------------
- Mixed_Integer_Detection_EXPP_Tradeoff.m
  - Projects out the unknown radar-channel component and uses
    HOTML_iterative_Rand.m for EXPP detection.
  - epsilon is optional and defaults to 0.05.

- Mixed_Integer_Detection_CS.m
  - Runs EXPP communication detection, estimates the radar channel from the
    residual, and then performs sparse 2D angle recovery.
  - Calls extractAnglesCS.m on an AoA/AoD grid over [-60, 60] degrees.
  - Current internal settings: P = 2 paths and grid_size = 360.
  - Opens an angle-comparison figure through plotSimpleAngleComparison.m on
    each call.

- extractAnglesCS.m
  - Builds a Kronecker AoA/AoD dictionary and uses the local OMP_2D helper to
    recover path angles and gains.

- calculateAngleRMSE.m
  - Matches true and estimated angles by angular similarity, then returns
    AoA_RMSE and AoD_RMSE.

Retained alternative or experimental branches
---------------------------------------------
The following files are not on the active path of the two main scripts, but are
kept for comparison experiments or future recovery:
- Mixed_Integer_Detection_MUSIC.m
- Mixed_Integer_Detection_EXPP2.m
- Mixed_Integer_Detection_SDR.m
- Mixed_Integer_Detection_SDR2.m
- SDR_QPSK.m
- SDR_QPSK2.m
- SDR_SIC.m
- QPSK_Decode.m
- HOTML.m
- Estimation.m
- GetviaGauss.m
- GetviaSVD.m

How to run
----------
1. Open MATLAB and switch to this directory.
2. Run the communication detection/channel-estimation simulation:
   Simul_PAR
3. Run the angle-estimation simulation:
   Simul_Angle_Estimation

Citation
--------
If you find this package useful for your work, please consider citing:

- Zhiyuan Yu, Hong Ren, Cunhua Pan, Gui Zhou, Dongming Wang, and Jiangzhou Wang,
  "A Framework for Uplink ISAC Receiver Designs: Performance Analysis and
  Algorithm Development," IEEE Transactions on Wireless Communications, 2026.

- Zhiyuan Yu, Hong Ren, Cunhua Pan, Gui Zhou, Ruizhe Wang, Mengyu Liu, and
  Jiangzhou Wang, "Addressing the Mutual Interference in Uplink ISAC Receivers:
  A Projection Method," IEEE Wireless Communications Letters, 2024.

Notes
-----
- Simul_Angle_Estimation.m uses dftmtx to build the radar waveform. This often
  requires the Signal Processing Toolbox.
- Simul_Angle_Estimation.m defaults to simulationtime = 20000 and opens one
  figure per simulation through Mixed_Integer_Detection_CS.m. For long batch
  runs, consider temporarily commenting out plotSimpleAngleComparison.m or
  saving and closing figures automatically.
- SDR-related branches require CVX to be installed and available on the MATLAB
  path.
- GetviaGauss.m uses mvnrnd, which requires the Statistics and Machine Learning
  Toolbox.
- This directory does not contain Simul_MUSIC.m. The current angle-estimation
  entry point is Simul_Angle_Estimation.m.
- Some legacy Chinese comments in the MATLAB files appear with encoding issues;
  this README is kept ASCII-only to avoid the same display problem.
