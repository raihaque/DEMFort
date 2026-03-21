program main

    !using types_defined and core subroutines
    use dem_elements
    use dem_core
    use generate_particles
    
    implicit none
    
    type(sphere), dimension(:), allocatable :: spheres
    type(wall), dimension(5) :: walls
    integer :: i, j, N, deposit_each_time, tot_steps
    real :: r_min, r_max, density, young_modulus, L, mean, deviation, z_max
    real :: dt, t, total_t, t1, t2, t3, lower_lim, upper_lim, h, v, x, y, z, r
    character(len=50) :: file_name, distribution
    character(80) :: command, output, output_tmp, prev_data_file
    logical :: from_scratch = .true.
    namelist  /system_param/ distribution, N, L, r_min, r_max, mean, &
                         deviation, deposit_each_time, &
                         dt, young_modulus, density, file_name, from_scratch, prev_data_file
    
    ! These values will be used if not provided via namelist
    !N = 5000  ! total number of particles
    !L = 1.0 !0.03 !3*10**(-2) ! Box size
    !r_min = 0.006 !0.0006 !6*10**(-4)
    !r_max = 0.010 !0.0010 !10*10**(-4)
    !deposit_each_time = 500 !100 !500
    !young_modulus = 72E8
    !density = 3000 !2630
    !dt = 1e-6
    !file_name = 'test_data.txt'
    !mean = 0.0
    !zoom = 1
    
    ! Read all the variables of the namelist
    read(*,system_param)
    
    ! Create spheres and store them
    allocate(spheres(N))
    if (from_scratch) then
        if (distribution == 'uniform') then
            print*,'depos:', deposit_each_time
            call generate_particles_uniform(spheres=spheres, r_min=r_min, r_max=r_max, &
                                            deposit_each_time=deposit_each_time, box_size=L)
        else if(distribution == 'normal') then
            !print*, mean, deviation
            lower_lim = mean/5.0
            upper_lim = mean*4.0
            call generate_particles_normalx(spheres=spheres, mean=mean, deviation=deviation, &
                                            deposit_each_time=deposit_each_time, box_size=L, &
                                            lower_lim=lower_lim, upper_lim=upper_lim)
        else if(distribution == 'lognormal') then
            lower_lim = mean/5.0
            upper_lim = mean*4.0
            print*, mean, deviation
            print*,'depos:', deposit_each_time
            print*,'ulim:', upper_lim
            call generate_particles_lognormalx(spheres=spheres, mean=mean, deviation=deviation, &
                                               deposit_each_time=deposit_each_time, box_size=L, &
                                               lower_lim=lower_lim, upper_lim=upper_lim)
        else
            print*,"Enter a valid distribution."
        end if
    else
        print*, 'Reading data from previous data file...'
        open(unit=1,file=prev_data_file, status='old')
        read(1,*)
        read(1,*)
        read(1,*)
        z_max = 0.0
        do i = 1, N
            read(1,*) x, y, z, r
            if (z > z_max) z_max = z
            spheres(i) = sphere(position=(/x, y, z/), radius=r, id=i)
        end do
        print*,'Done.'
        print*,N,'particles restored.'
        close(1)
    end if
    
    ! Find total volume of the spheres
    v = 0.0
    do i = 1, N
        v = v + (spheres(i)%radius)**3
    end do
    v = v*4*3.14159/3
    print*,'Total volume:',v
    
    ! Define walls
    walls(1) = wall(origin=(/0.,0.,0./), site='BOTTOM', id=1)
    walls(2) = wall(origin=(/0.,0.,0./), site='LEFT', id=2)
    walls(3) = wall(origin=(/0.,L,0./), site='RIGHT', id=3)
    walls(4) = wall(origin=(/L,0.,0./), site='FRONT', id=4)
    walls(5) = wall(origin=(/0.,0.,0./), site='BACK', id=5)
    
    if (distribution == 'uniform') then
        h = 2*r_max*int(N/deposit_each_time + 1)
    else
        h = 2*upper_lim*int(N/deposit_each_time + 1)
    endif
    if (.not. from_scratch) h = z_max
    !t = 0.0
    total_t = sqrt(2*h/((1.0-0.7)*9.8)) ! t = sqrt(2h/a)
    !print*,'total_time needed to deposit:',total_t 
    tot_steps = int(total_t/dt) + 5000
    print*, 'total steps: ', tot_steps
    print*, 'dt = ',dt
    
    command = 'mkdir -p data/'//distribution
    output = "data/"//trim(distribution)//"/"//file_name
    i = index(output,'.')
    output_tmp = output(1:i-1)
    output_tmp = trim(output_tmp)//'_tmp.txt'
    
    ! Create dirs to store data
    call system(command)
    
    print*, 'Depositing...'
    call cpu_time(t1)
    !do while (t < total_t)
    do i = 1, tot_steps
        ! fall under gravity
        call calculate_contact_force(spheres, walls, dt, young_modulus=young_modulus)
        call update_state(spheres, walls, dt, density, alpha=0.7, calculate_bond_force=.false.)
        !t = t + dt
        ! save tmp data
        if(mod(i,tot_steps/10) .eq. 0)then
            call cpu_time(t3)
            print*, 'Writing to temp file...'
            open(unit=2, file=output_tmp, status='replace')
            write(2, "(A,A)")"# Distrbution:", distribution
            if (distribution == 'uniform') then
                write(2, "(A,ES10.3,A,ES10.3,A,F5.3,A,ES10.4,A,ES10.3)")"# r_min =", r_min, ", r_max =", r_max, ", L =", L, &
                ", density =", density, ", young modulus =", young_modulus
            else
                write(2, "(A,ES10.3,A,ES10.3,A,F5.3,A,ES10.4,A,ES10.3)")"# mean =", mean, ", std =", deviation, ", L = ", L, &
                ", density =", density, ", young modulus =", young_modulus
            end if
            write(2, "(A)")'# x           y          z         radius'
            do j = 1, N
                write(2,*) spheres(j)%position(1), spheres(j)%position(2), spheres(j)%position(3), spheres(j)%radius
            end do
            write(2,*)'# Total cpu time:', t3-t1, ', i/tot_steps:', i,'/',tot_steps
            close(2)
        end if
    end do
    print*, 'Done.'
    call cpu_time(t2)
    
    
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


