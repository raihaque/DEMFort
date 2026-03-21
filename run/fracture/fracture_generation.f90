program main

    !using types_defined and core subroutines
    use dem_elements
    use dem_core
    use generate_particles
    
    implicit none
    
    type(sphere), dimension(:), allocatable :: spheres
    type(wall), dimension(2) :: walls
    type(bond), dimension(:), allocatable :: bonds
    type(boundary_side_bonds) :: bds_bonds
    integer :: i, j, N, deposit_each_time, tot_steps
    integer :: frac_count(2), frac_count1(2), frac, tot_frac
    real :: r_min, r_max, density, young_modulus, L, mean, deviation, z_max
    real :: dt, t, total_t, t1, t2, t3, lower_lim, upper_lim, h, v, x, y, z, r
    real :: phi, stress(3,3), stress_val, wall_posz, strain_val, poisson_ratio_bn
    !real, allocatable :: stress_strain_data(:,:)
    integer :: num_parcol_clus, ii
    integer, allocatable :: parcolating_clusters(:), cluster_sizes(:)
    character(len=50) :: file_name, distribution, crack_data_file, str
    character(80) :: command, output, output_tmp, prev_data_file, output_bn
    character(80) :: file_clust, file_stress_strain, output_dir
    logical :: from_scratch = .true.
    real :: tensile_strength, shear_strength, young_modulus_b, wall_velocity
    real, allocatable :: xs(:), ys(:), zs(:), radii(:)
    namelist  /system_param/ distribution, N, L, r_min, r_max, mean, deviation, young_modulus_b, &
                         dt, z_max, young_modulus, density, tensile_strength, wall_velocity, &
                         file_name, prev_data_file, tot_steps
    
    
    ! Read all the variables of the namelist
    read(*,system_param)
    shear_strength = tensile_strength
    poisson_ratio_bn = 2.5
    
    ! Create spheres and store them
    allocate(xs(0), ys(0), zs(0), radii(0))
        print*, 'Reading data from previous data file...'
        open(unit=1,file=prev_data_file, status='old')
        read(1,*)
        read(1,*)
        read(1,*)
        do i = 1, N
            read(1,*) x, y, z, r
            if (z+r < z_max) then
                xs = (/xs, x/)
                ys = (/ys, y/)
                zs = (/zs, z/)
                radii = (/radii, r/)
            end if
        end do
        print*,'Done.'
        print*,N,'particles recored.'
        close(1)
        
        N = size(xs)
        allocate(spheres(N))
        do i = 1, N
            spheres(i) = sphere(position=(/xs(i), ys(i), zs(i)/), radius=radii(i), id=i)
        end do
        print*,N,'particles restored.'
        deallocate(xs, ys, zs, radii)
    
    ! Find total volume of the spheres
    v = 0.0
    do i = 1, N
        v = v + (spheres(i)%radius)**3
    end do
    v = v*4*3.14159/3
    print*,'Total volume:',v
    phi = v/(L*L*z_max)
    
    ! Define walls
    walls(1) = wall(origin=(/0.,0.,0./), side='BOTTOM', id=1)
    !walls(2) = wall(origin=(/0.,0.,0./), side='LEFT', id=2)
    !walls(3) = wall(origin=(/0.,L,0./), side='RIGHT', id=3)
    !walls(4) = wall(origin=(/L,0.,0./), side='FRONT', id=4)
    !walls(5) = wall(origin=(/0.,0.,0./), side='BACK', id=5)
    walls(2) = wall(origin=(/0.,0.,z_max/), side='TOP', id=2)
    print*, 'Wall velocity =', wall_velocity
    
    output_dir = "data/"//trim(distribution)//"/"
    command = 'mkdir -p'//output_dir//'cluster_sizes/'
    output = output_dir//file_name
    i = index(output,'.')
    output_tmp = output(1:i-1)
    output_tmp = trim(output_tmp)//'_tmp.txt'
    output_bn = output(1:i-1)
    output_bn = trim(output_bn)//'_pre.txt'
    file_stress_strain = output_dir//"stress_strain_data.txt"
    
    ! Create dirs to store data
    call system(command)
    
    !print*, 'installing bonds'
    call install_bonds(bonds, bds_bonds, spheres, L, L, z_max, tensile_strength, shear_strength)
    open(unit=3, file=output_dir//'bonded_between_2.txt', status='replace')
    do i = 1, size(bonds)
        write(3,*) bonds(i)%bonded_between(1), bonds(i)%bonded_between(2)
    end do
    close(3)
    ! Write to file.
    print*, 'Writing to file...'
    open(unit=1, file=output_bn, status='replace')
    write(1, "(A,A)")"# Distrbution:", distribution
    if (distribution == 'uniform') then
        write(1, "(A,ES10.3,A,ES10.3,A,F5.3,A,ES10.4,A,ES10.3)")"# r_min =", r_min, ", r_max =", r_max, ", L =", L, &
        ", density =", density, ", young modulus =", young_modulus
    else
        write(1, "(A,ES10.3,A,ES10.3,A,F5.3,A,ES10.4,A,ES10.3)")"# mean =", mean, ", std =", deviation, ", L = ", L, &
        ", density =", density, ", young modulus =", young_modulus
    end if
    write(1, "(A)")'# x           y          z         radius'
    do i = 1, N
        write(1,*) spheres(i)%position(1), spheres(i)%position(2), spheres(i)%position(3), spheres(i)%radius
    end do
    close(1)
    
    call cpu_time(t1)
    !do while (t < total_t)
    print*, 'Running simulation....'
    !young_modulus_b = young_modulus*10
    
    !tot_steps = 1500
    print*, 'total steps: ', tot_steps
    print*, 'dt = ',dt
    !allocate(stress_strain_data(tot_steps,5))
    t = 0
    
    open(unit=12, file=file_stress_strain, status='replace')
    write(12, "(A)")"# time   strain    stress    micro_cracks(tensile, shear)    num_parcol_clus"
    tot_frac = 0
    do i = 1, tot_steps
        t = t + dt
        wall_posz = z_max - t*wall_velocity 
        print*,'i:',i, 'wall pos:', wall_posz
        walls(2)%origin = (/0., 0., wall_posz/)
        
        frac_count = (/0,0/)
        do ii = 1, 50
            call calculate_contact_force(spheres, walls, dt, young_modulus=young_modulus)
            call calculate_bond_force(bonds, spheres, dt, young_modulus_b, poisson_ratio_bn, frac_count)
            !frac_count(:) = frac_count(:) + frac_count1(:)
            call update_state(spheres, walls, dt, density, alpha=0.7, use_bond_force=.true.)
        end do
        tot_frac = tot_frac + frac_count(1) + frac_count(2)
        
        call get_stress(spheres, stress, phi)
        !call get_strain(spheres, strain)
        call get_fracture_connectivity2(bonds, bds_bonds, spheres, num_parcol_clus, parcolating_clusters, cluster_sizes)
        
        strain_val = (z_max - wall_posz)/z_max
        stress_val = sqrt(stress(1,1)**2 + stress(2,2)**2 + stress(3,3)**2)
        
        write(12, *) t, strain_val, stress_val, frac_count, num_parcol_clus
        
        write (str, "(I5)") i
        file_clust = output_dir//"cluster_sizes/cluster_sizes_"//trim(str)//".txt"
        open(unit=3, file=file_clust, status='replace')
        write(3,"(A)") "# cluster size distribution"
        write(3,*) cluster_sizes
        close(3)
    end do
    close(12)
    crack_data_file = output_dir//"micro_cracks_data.txt"
    call extract_crack_data(bonds, spheres, crack_data_file)
    
    
    print*, 'Done.'
    print*, 'z_max:', z_max
    call cpu_time(t2)
    print*, 'Total bonds:', size(bonds)
    print*, 'Bonds fractured:', tot_frac
    !print*, 'Tensile failure: ', frac_count(1)
    !print*, 'Shear failure: ', frac_count(2)
    
    
    ! Write to file.
    print*, 'Writing to file...'
    open(unit=1, file=output, status='replace')
    write(1, "(A,A)")"# Distrbution:", distribution
    if (distribution == 'uniform') then
        write(1, "(A,ES10.3,A,ES10.3,A,F5.3,A,ES10.4,A,ES10.3)")"# r_min =", r_min, ", r_max =", r_max, ", L =", L, &
        ", density =", density, ", young modulus =", young_modulus
    else
        write(1, "(A,ES10.3,A,ES10.3,A,F5.3,A,ES10.4,A,ES10.3)")"# mean =", mean, ", std =", deviation, ", L = ", L, &
        ", density =", density, ", young modulus =", young_modulus
    end if
    write(1, "(A)")'# x           y          z         radius'
    do i = 1, N
        write(1,*) spheres(i)%position(1), spheres(i)%position(2), spheres(i)%position(3), spheres(i)%radius
    end do
    write(1,*)'# Total cpu time:', t2-t1
    close(1)
    
    print*, 'Done.'
    
    print*,'Total cpu time:', t2-t1

end program main


