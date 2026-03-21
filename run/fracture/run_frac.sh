#!/bin/sh

mkdir -p data

cat > data/lognormal.in << EOF
 &system_param
   distribution = 'lognormal',
   N = 5000,
   L = 1.0e-2,
   mean = 2.00e-4,
   deviation = 0.5e-4,
   dt = 1e-7,
   z_max = 1.0e-2,
   young_modulus = 72E2,
   young_modulus_b = 72E2,
   density = 3000,
   tensile_strength = 1E2,
   wall_velocity = 0.0,
   file_name = 'lognormal_N5k_L1_mean_035_std_01_1_test.txt',
   prev_data_file = 'data/lognormal/lognormal_N5k_L1_mean_035_std_01_1.txt',
   tot_steps = 5
 /
EOF
echo "Running for lognormal distribution."
./genfrac.x < data/lognormal.in #> data/lognormal_frac.out &
echo "Done"