#!/bin/bash

mkdir -p data

for conf in {1..1}; do
cat > data/uniform.in << EOF
 &system_param
   distribution = 'uniform',
   N = 100,
   L = 1.0e-2,
   r_min = .05e-4,
   r_max = 6.0e-4,
   dt = 1e-5,
   deposit_each_time = 400,
   young_modulus = 72E2,
   density = 3000,
   file_name = 'uniform_N30k_L2_rmax_005_rmin_06_$conf.txt'
 /
EOF
# To generate samples with uniform radial distribution uncomment the two lines bellow
#echo "Running for uniform distribution."
#./gensam.x < data/uniform.in > data/uniform_$conf.out &

cat > data/normal.in << EOF
 &system_param
   distribution = 'normal',
   N = 30000,
   L = 1.0e-2,
   mean = 2.0e-4,
   deviation = 1e-4,
   dt = 1e-5,
   deposit_each_time = 400,
   young_modulus = 72E2,
   density = 3000,
   file_name = 'normal_N30k_L1_mean_02_std_01_$conf.txt'
   from_scratch = .false.
   prev_data_file = 'data/normal/normal_N30k_L1_mean_02_std_01_${conf}.txt'
 /
EOF
# To generate samples with normal radial distribution uncomment the two lines bellow
#echo "Running for normal distribution. Configuration:${conf}"
#./gensam.x < data/normal.in > data/normal_$conf.out &


cat > data/lognormal.in << EOF
 &system_param
   distribution = 'lognormal',
   N = 500,
   L = .250e-2,
   mean = 2.00e-4,
   deviation = 0.5e-4,
   dt = 1e-5,
   deposit_each_time = 50,
   young_modulus = 72E2,
   density = 3000,
   file_name = 'lognormal_N1k_L1_mean_02_std_015$conf.txt'
   from_scratch = .true.
   prev_data_file = 'data/lognormal/lognormal_N1k_L1_mean_02_std_015_${conf}.txt'
 /
EOF
echo "Running for lognormal distribution. Configuration:${conf}"
./gensam.x < data/lognormal.in #> data/lognormal_$conf.out &
#./bond_test.x < data/lognormal.in
done
echo "Done"
