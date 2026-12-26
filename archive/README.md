# PC-12424. Roper resonance pole from coupled πN and ππN lattice QCD

Roper pole extraction benchmark. Couple a P wave to an effective inelastic channel with increasing strength. The latter compresses three-body phase space to one cut.

Dimensionless two-channel K matrix Kij = cij + gi gj/(m−E), phase spaces k1^(2l+1) and k2 with shifted threshold d. Model array is [m,d,g1,g2,c11,c22,c12,l]. Solve the cleared determinant on four momentum-sign branches. Report [sign1,sign2,Re E,Im E,residual]. Verify scattering unitarity above both thresholds. Reject canceled poles, and identify physical sheets using Im k in each channel. The 40-step paths are synthetic tests of numerical pole tracking, without QCD input or physical mass calibration.

See run.sbatch for all parameters. Each task writes results_<index>.json with separate Slurm logs. Check convergence and run length before using any estimates. These are exploratory calculations.
