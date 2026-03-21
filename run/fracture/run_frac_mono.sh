#!/bin/sh

mkdir -p data

cat > data/mono.in << EOF
 &system_param
   distribution = 'mono_dispersed',
   N = 1024,
   L = 0.576e-2,
   mean = 3.60e-4,
   deviation = 0.5e-4,
   dt = 1e-7,
   z_max = 0.9178163e-2,
   young_modulus = 72E6,
   young_modulus_b = 72E6,
   density = 2630,
   tensile_strength = 72E6,
   wall_velocity = 0,
   file_name = 'rect_Y72e6_T72e6_v0_t100_tr10.txt',
   prev_data_file = 'data/mono_dispersed/mono_dispersed_particles_rect.txt',
   tot_steps = 1000,
   t_relx = 10,
   g(1) = 0.,
   g(2) = 0.,
   g(3) = 0.
 /
EOF
#echo "Running for spheres in hex grid."
./mono_genfrac.x < data/mono.in #> data/hex_frac.out &
echo "Done"
