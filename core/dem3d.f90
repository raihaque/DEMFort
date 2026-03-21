!!*********************************************!!
! Distinct Element Model (DEM).                 !
! Core functions: calculate_contact_force,      !
!                 bond_force and update_state   !
!                                               !
! Written by Ruhul Amin Ibne Haque.             !
!                (Dec 2023)                     !
!!*********************************************!!


module types_defined
    implicit none
    
    type, public :: dict  ! dictionary. Allows to store data in key-value pair.
        integer, dimension(:), allocatable :: keys
        real, dimension(:,:), allocatable  :: values
        
        !contains
        !    procedure, pass :: append
        !    procedure, pass :: del
        !    procedure, pass :: get_value
    end type dict
    
    contains
        subroutine append(this, key, val)
            ! Appends a value 'val' to the dict 'this'  corresponds to the key 'key'.
            implicit none
            class(dict), intent(inout) :: this
            integer, intent(in) :: key
            real, dimension(3), intent(in) :: val
            real, dimension(:), allocatable :: x,y,z
            real, dimension(:,:), allocatable :: new_vals
            
            if (.not. allocated(this%keys)) then
                allocate(this%keys(0), this%values(1,3))
                this%values(1,:) = val
                this%keys = (/key/)
            else
                if (.not. any(this%keys == key)) then
                    this%keys = (/this%keys, key/)
                    
                    x = (/this%values(:,1), val(1)/)
                    y = (/this%values(:,2), val(2)/)
                    z = (/this%values(:,3), val(3)/)
                
                    allocate(new_vals(size(x),3))
                    new_vals(:,1) = x
                    new_vals(:,2) = y
                    new_vals(:,3) = z
                    this%values = new_vals
                    deallocate(new_vals)
                else
                    print*, 'Warning! Can not append as the key,', key, ' is already present!'
                    error stop 'key Error'
                end if
            end if
            
        end subroutine append
        
        subroutine del(this, key)
            ! Deletes value from the dict 'this'  corresponds to the key 'key'.
            implicit none
            class(dict), intent(inout) :: this
            integer, intent(in) :: key
            real, dimension(:), allocatable :: x,y,z
            real, dimension(:,:), allocatable :: new_vals
            integer :: i, i_dummy(1)
            
            if (.not. allocated(this%keys)) then
                error stop 'Empty dictionary.'
            else if (.not. any(this%keys == key)) then
                print*,'Warning! key,', key, ' is not present in keys.'
                error stop 'key Error'
            else if (size(this%keys)==1) then
                deallocate(this%keys, this%values)
            else
                i_dummy = findloc(this%keys, key) ! findloc returns an array 
                i = i_dummy(1)
                this%keys = (/this%keys(:i-1),this%keys(i+1:)/)
                x = (/this%values(:i-1,1), this%values(i+1:,1)/)
                y = (/this%values(:i-1,2), this%values(i+1:,2)/)
                z = (/this%values(:i-1,3), this%values(i+1:,3)/)
                
                allocate(new_vals(size(x),3))
                new_vals(:,1) = x
                new_vals(:,2) = y
                new_vals(:,3) = z
                this%values = new_vals
                deallocate(new_vals)
            end if
        end subroutine del
        
        function get_value(this, key)
            ! Gets value from the dict 'this'  corresponds to the key 'key'.
            
            ! N.B: if key is not present the findloc return 0 value.
            !      values(0) returns wrong array.
            implicit none
            class(dict), intent(in) :: this
            integer, intent(in) :: key
            integer :: i, i_dummy(1)
            real, ALLOCATABLE :: get_value(:)
            
            i_dummy = findloc(this%keys, key)
            i = i_dummy(1)
            if (i == 0) then
                print*, 'ERROR! The key', key,'is not present to get the corresponding value.'
                error stop ': KEY ERROR'
            else
                get_value = this%values(i,:)
            endif
            
        end function get_value
        

end module types_defined

module random
    !===================================================================!
    ! Contains functions that can generate random numbers from uniform, !
    ! normal and lognormal probability distributions.                   !
    ! normalx and lognormalx returns normal and lognormal random numbers!
    ! respectively with upper and lower limits.                         !
    !===================================================================!
    
    implicit none
    
    contains
    
    function random_uniform(r_min, r_max)

        implicit none
        real, intent(in) :: r_min, r_max
        real :: random_uniform, r
    
        call random_number(r)  ! generates random number between 0 and 1 with uniform probability.
    
        random_uniform = r_min + (r_max - r_min)*r  ! convert the limits to r_min and r_max respectively

    end function random_uniform
    
    function random_normal(mean, sigma) result(fn_val)

        ! Adapted from the following Fortran 77 code
        !      ALGORITHM 712, COLLECTED ALGORITHMS FROM ACM.
        !      THIS WORK PUBLISHED IN TRANSACTIONS ON MATHEMATICAL SOFTWARE,
        !      VOL. 18, NO. 4, DECEMBER, 1992, PP. 434-435.
    
        !  The function random_normal() returns a normally distributed pseudo-random
        !  number with mean miu and variance sigma**2.
    
        !  The algorithm uses the ratio of uniforms method of A.J. Kinderman
        !  and J.F. Monahan augmented with quadratic bounding curves.
    
        implicit none
        real :: fn_val, mean, sigma
    
        ! local variables
        real     :: s = 0.449871, t = -0.386595, a = 0.19600, b = 0.25472,    &
                    r1 = 0.27597, r2 = 0.27846, u, v, x, y, q
    
        ! generate p = (u,v) uniform in rectangle enclosing acceptance region
    
        do
            call random_number(u)
            call random_number(v)
            v = 1.7156 * (v - 0.5)
    
            ! evaluate the quadratic form
            x = u - s
            y = abs(v) - t
            q = x**2 + y*(a*y - b*x)
    
            ! accept p if inside inner ellipse
            if (q < r1) exit
            ! reject p if outside outer ellipse
            if (q > r2) cycle
            ! reject p if outside acceptance region
            if (v**2 < -4.0*log(u)*u**2) exit
        end do
    
        ! return ratio of p's coordinates as the normal deviate
        fn_val = v/u*sigma + mean
        return
        
    end function random_normal

    function random_lognormal(mean, sigma)

        implicit none
        real, intent(in) :: mean, sigma
        real :: random_lognormal, mean_n, sigma_n
        
        mean_n = log(mean**2/sqrt(mean**2 + sigma**2))
        sigma_n = sqrt(log(sigma**2/mean**2 + 1))
        
        random_lognormal = exp(random_normal(mean_n, sigma_n))
    
    end function random_lognormal

    recursive function random_normalx(mean, sigma, lower_lim, upper_lim) result(fn_val)
        ! random normal with upper and lower limits
        implicit none
        real, intent(in) :: mean, sigma
        real, intent(in), optional :: upper_lim, lower_lim
        real :: fn_val, u, v, x, y, q, ulim, llim
        !     Local variables
        real     :: s = 0.449871, t = -0.386595, a = 0.19600, b = 0.25472,    &
                    r1 = 0.27597, r2 = 0.27846

    
        if (present(upper_lim)) then
            ulim = upper_lim
        else
            ulim = 4*mean
        endif
    
        if (present(lower_lim)) then
            llim = lower_lim
        else
            llim = mean/5
        endif
    
        ! Generate P = (u,v) uniform in rectangle enclosing acceptance region
        do
          call random_number(u)
          call random_number(v)
          v = 1.7156 * (v - 0.5)
        
        ! Evaluate the quadratic form
          x = u - s
          y = abs(v) - t
          q = x**2 + y*(a*y - b*x)
    
        ! Accept P if inside inner ellipse
          if (q < r1) exit
        ! Reject P if outside outer ellipse
          if (q > r2) cycle
        ! Reject P if outside acceptance region
          if (v**2 < -4.0*log(u)*u**2) exit
        end do
        ! Return ratio of P's coordinates as the normal deviate
        fn_val = v/u*sigma + mean
        
        ! if not in the given limit then call the function recursively.
        if ((llim < fn_val) .and. (ulim > fn_val)) then
            return
        else
            fn_val = random_normalx(mean, sigma, upper_lim, lower_lim)
        endif
        !return

    end function random_normalx
    
    recursive function random_lognormalx(miu, sigma, lower_lim, upper_lim) result(res)
        ! random lognormal with upper and lower limits
        implicit none
        real, intent(in) :: miu, sigma
        real, intent(in), optional :: upper_lim, lower_lim
        real :: res, miu_n, sigma_n, ulim, llim
        
        if (present(upper_lim)) then
            ulim = upper_lim
        else
            ulim = 4*miu
        endif
        
        if (present(lower_lim)) then
            llim = lower_lim
        else
            llim = miu/5
        endif
    
        miu_n = log(miu**2/sqrt(miu**2 + sigma**2))
        sigma_n = sqrt(log(sigma**2/miu**2 + 1))
        
        res = exp(random_normal(miu_n, sigma_n))
        
        if ((llim < res) .and. (res < ulim)) then
            return
        else
            res = random_lognormalx(miu, sigma, upper_lim, lower_lim)
        endif
    end function random_lognormalx

end module random

module linalg
    implicit none
    integer, parameter :: dp = kind(0.0d0)
contains
    subroutine lufact( A, L, U, P )
        !... P * A = L * U
        !... http://www.netlib.org/lapack/explore-3.1.1-html/dgetrf.f.html
        !... (note that the definition of P is opposite to that of the above page)

        real(dp), intent(in) :: A(3,3)
        real(dp), dimension(3,3), intent(out) :: L, U, P
        integer  :: ipiv(3)
        real(dp) :: row(3)
        integer :: i, n, info

        n = 3 !size( A, 1 )
        !allocate( L( n, n ), U( n, n ), P( n, n ), ipiv( n ), row( n ) )

        L = A
        call DGETRF( n, n, L, n, ipiv, info )
        if ( info /= 0 ) stop "lufact: info /= 0"

        U = 0.0d0
        P = 0.0d0
        do i = 1, n
            U( i, i:n ) = L( i, i:n )
            L( i, i:n ) = 0.0d0
            L( i, i )   = 1.0d0
            P( i, i )   = 1.0d0
        enddo

        !... Assuming that P = P[ipiv(n),n] * ... * P[ipiv(1),1]
        !... where P[i,j] is a permutation matrix for i- and j-th rows.
        do i = 1, n
            row = P( i, : )
            P( i, : ) = P( ipiv(i), : )
            P( ipiv(i), : ) = row
        enddo
    end subroutine
    
    subroutine solve_lineqn(L, U, P, b, x)
        implicit none
        real(dp), intent(in) :: L(3,3), U(3,3), P(3,3), b(3)
        real(dp), intent(out) :: x(3)
        real(dp) :: c(3), y(3)
        
        c = matmul(P, b)
        y = forward_sub(L, b)
        x = back_sub(U, y)
        
    end subroutine solve_lineqn
    
    function forward_sub(L, b) result(y)
        !! solves for y using forward substitution method: Ly = b
        !! where L is lower triangle matrix of shape 3x3 and b is an array of len 3.
        implicit none
        real(dp), dimension(3,3) :: L
        real(dp), dimension(3) :: b, y
        real :: tmp
        integer :: i, j, n
        
        n = 3
        y = 0.0
        do i = 1, n
            tmp = b(i)
            do j = 1, i-1
                tmp = tmp - L(i,j)*y(j)
            end do
            y(i) = tmp/L(i,i)
        end do
        
    end function forward_sub
    
    function back_sub(U, y) result(x)
        !! solves for x using backward substitution method: Ux = y
        !! where U is upper triangle matrix of shape 3x3 and y is an array of len 3.
        implicit none
        real(dp), dimension(3,3) :: U
        real(dp), dimension(3) :: y, x
        real :: tmp
        integer :: i, j, n
        
        n = 3
        x = 0.0
        do i = n, 1, -1
            tmp = y(i)
            do j = i+1, n
                tmp = tmp - U(i,j)*x(j)
            end do
            x(i) = tmp/U(i,i)
        end do
        
    end function back_sub
end module

module dem_elements
    !=====================================================================!
    ! # DEM elements sphere and wall are defined here.                    !
    ! sphere :: mandatory arguments: id, position, radius                 !
    !    @arguments : (information of the elements)                       !
    !    id : Identification number of the sphere                         !
    !    position: 1d array. Position of the sphere.                      !
    !    radius: real. Radius of the sphere.                              !
    !    linear_velocity: 1d array. Linear velocity of the sphere.        !
    !    angular_velocity: 1d array. Angular velocity of the sphere.      !
    !    normal_contact_force: 1d array. Normal contact force due to      !
    !                          all the spheres that are in_contact_with.  !
    !    shear_contact_force: type dictionary. Contains the shear forces  !
    !                      due to all the spheres that are                !
    !                      in_contact_with this sphere.                   !
    !    normal_bond_force: 1d array. Normal contact force due to         !
    !                          all the bonds that are bonded_with it.     !
    !    shear_bond_force: type dictioary. Contains the shear forces      !
    !                      due to all the bonds that are                  !
    !                      bonded_with this sphere.                       !
    !    in_contact_el/wall: 1d array. contains the ids of the spheres    !
    !                        that are in contact with this sphere.        !
    !    old_contact: 1d array. holds in_contact_el/wall array of the     !
    !                 prev time step.                                     !
    !    bonded_with: contains the ids of the spheres that are bonded     !
    !                 with this sphere. 1d array.                         !
    !    stress :     stress acting on the particle due to the particles  !
    !                  in contact. 3x3 array.                             !
    ! wall :: mandatory arguments: id, side, origin                       !
    !=====================================================================!
    
    use types_defined
    implicit none
    
    type, public :: sphere
        integer :: id
        real :: radius
        real, dimension(3) :: position, normal_contact_force=(/0.,0.,0./), normal_bond_force = (/0.,0.,0./)
        real, dimension(3) :: linear_velocity=(/0.,0.,0./), angular_velocity=(/0.,0.,0./), acceleration=(/0.,0.,0./)
        type(dict) :: shear_contact_force_el, shear_contact_force_wall, shear_bond_force, torque_b
        integer, dimension(:), allocatable :: in_contact_el, old_contact_el, in_contact_wall, old_contact_wall  ! list
        integer, dimension(:), allocatable :: bonded_with  ! list
        real, dimension(3,3) :: stress=0, strain_rate=0
    end type sphere
    
    type, public :: wall
        integer :: id
        character*6 :: side
        real, dimension(3) :: origin
    end type wall
    
    type, public :: bond
        integer :: id, cluster_no = -1 
        integer, dimension(2) :: bonded_between
        integer, dimension(:), allocatable :: nn_bonds
        logical :: broken = .false.
        real :: length, tensile_strength, shear_strength
        real, dimension(3) :: normal_moment=(/0.,0.,0./), shear_moment=(/0.,0.,0./)
    end type bond
    
    type, public :: boundary_side_bonds
        integer, dimension(:), allocatable :: top_side_bonds, right_side_bonds, front_side_bonds
        integer, dimension(:), allocatable :: bottom_side_bonds, left_side_bonds, back_side_bonds
    end type boundary_side_bonds
    
    type, public :: vbox
        integer, dimension(:), allocatable :: el_ids
    end type vbox
    
    contains
        function cross(a,b)
            implicit none
            real :: a(3), b(3), cross(3)
            cross = (/(a(2)*b(3)-a(3)*b(2)), (a(3)*b(1)-a(1)*b(3)), (a(1)*b(2)-a(2)*b(1))/)
        end function
        
        function dot(a,b)
            implicit none
            real :: a(3), b(3), dot
            dot = a(1)*b(1) + a(2)*b(2) + a(3)*b(3)
        end function
        
        function tensor_product(a, b)
            implicit none
            real :: a(3), b(3), tensor_product(3,3)
            integer :: i, j
            do i = 1,3
                do j = 1,3
                    tensor_product(i,j) = a(i)*b(j)
                end do
            end do
        end function
        
        function length(a)
            implicit none
            real :: a(3), length
            length = sqrt(a(1)**2 + a(2)**2 + a(3)**2)
        end function
        
        function cylinders_intersect(c1, w1, h1, r1, c2, w2, h2, r2)
            implicit none
            real :: r1, r2, h1, h2
            real, dimension(3) :: c1, c2, w1, w2, Delta, w3
            real :: len_Delta, len_w3, rr1, rr2, val
            logical :: cylinders_intersect
            
            rr1 = sqrt(r1**2 + h1**2/4)
            rr2 = sqrt(r2**2 + h2**2/4)
            Delta = c2 - c1
            len_Delta = length(Delta)
            w3 = cross(w1,w2)
            len_w3 = length(w3)
            cylinders_intersect=.true.
            
            if (len_Delta .eq. 0)then !centers coinside
                return
            end if
            
            ! check for enclosing spheres
            if (rr1 + rr2 .lt. len_Delta) then
                cylinders_intersect = .false.
                return
            end if
            
            ! parallel cylinders
            if (len_w3 .eq. 0) then
                ! Test for separation by height.
                if((h1+h2)/2 - abs(dot(Delta, w1)) .ge. 0) then
                    cylinders_intersect = .true.
                    return
                end if
                
                ! Test for separation radially.
                if(r1 + r2 - length(cross(Delta, w1)) .ge. 0) then
                    cylinders_intersect = .true.
                    return
                end if
            
            ! non-parallel cylinders
            else
                !Test for separation by W1
                if(r2*len_w3 + h1/2 + (h2/2)*abs(dot(w1,w2)) - abs(dot(w1,Delta)) .lt. 0) then
                    cylinders_intersect = .false.
                    return
                end if
                !Test for separation by W2
                if(r1*len_w3 + h2/2 + (h1/2)*abs(dot(w1,w2)) - abs(dot(w2,Delta)) .lt. 0) then
                    cylinders_intersect = .false.
                    return
                end if
                !Test for separation by W3
                if(r1*length(cross(w3,w1)) + r2*length(cross(w3,w2)) - abs(dot(w3,Delta)) .lt. 0) then
                    cylinders_intersect = .false.
                    return
                end if
                !Test for separation by Delta
                val = r1*length(cross(Delta,w1)) + r2*length(cross(Delta,w2)) + (h1/2)*abs(dot(Delta,w1)) 
                val = val + + (h2/2)*abs(dot(Delta,w2)) - abs(dot(Delta,Delta))
                if(val .lt. 0) then
                    cylinders_intersect = .false.
                    return
                end if
            end if
            
            !print*, 'All tests failed!'
        end function
        
        subroutine dict_append(this, key, val)
            implicit none
            class(dict), intent(inout) :: this
            integer, intent(in) :: key
            real, dimension(3), intent(in) :: val
            real, dimension(:), allocatable :: x,y,z
            real, dimension(:,:), allocatable :: new_vals
            
            
            if (.not. allocated(this%keys)) then
                allocate(this%keys(0), this%values(1,3))
                this%values(1,:) = val
                this%keys = (/key/)
            else
                if (.not. any(this%keys == key)) then
                    this%keys = (/this%keys, key/)
                    
                    x = (/this%values(:,1), val(1)/)
                    y = (/this%values(:,2), val(2)/)
                    z = (/this%values(:,3), val(3)/)
                
                    allocate(new_vals(size(x),3))
                    new_vals(:,1) = x
                    new_vals(:,2) = y
                    new_vals(:,3) = z
                    this%values = new_vals
                    deallocate(new_vals)
                else
                    print*, 'Warning! Can not append as this key is already present!'
                end if
            end if
            
        end subroutine dict_append
        
        
end module dem_elements

module generate_particles

    use dem_elements
    use random
    contains
    
    subroutine generate_particles_uniform(spheres, r_min, r_max, deposit_each_time, box_size, pre_deposited)
        
        implicit none
    
        type(sphere), dimension(:), intent(inout) :: spheres
        integer, intent(in)  :: deposit_each_time
        real, intent(in) :: r_min, r_max
        real, intent(in), optional :: box_size
        integer, intent(in), optional :: pre_deposited
        integer :: N, layers, i, j, k, deposition_counter, deposit_end_layer, deposit_each_time_
        real :: tmp_x, tmp_y, tmp_r, z, L !, random_uniform
        real, dimension(:), allocatable :: x, y, r
        logical :: add
    
        N = size(spheres)  ! number of particles
        layers = int(N/deposit_each_time) + 1
        deposit_end_layer = mod(N, deposit_each_time)
        z = 0.0
        
        deposition_counter = 0
        deposit_each_time_ = deposit_each_time
        L = 1.0
        if (present(box_size)) L = box_size
        if (present(pre_deposited)) deposition_counter = pre_deposited
        
        ! Generate particles in layer by layer and append them to spheres
        do i = 1, layers
            print*, 'Generating layer:', i
            
            if (allocated(x)) deallocate(x, y, r)
            allocate(x(0), y(0), r(0))
            if (i == layers) deposit_each_time_ = deposit_end_layer !!
            
            z = z + 2*r_max
            ! Generate a layer of non over-lapping particles
            do while (size(x) < deposit_each_time_)
                tmp_r = random_uniform(r_min, r_max)
                tmp_x = random_uniform(r_max, L-r_max)
                tmp_y = random_uniform(r_max, L-r_max)
                add = .true.
                !
                do j = 1, size(x)
                    if (sqrt((tmp_x-x(j))**2 + (tmp_y-y(j))**2) < (tmp_r + r(j))) then
                        add = .false.
                        exit
                    endif
                end do
                
                if (add) then
                    x = (/x,tmp_x/)
                    y = (/y,tmp_y/)
                    r = (/r,tmp_r/)
                endif
            end do
            
            ! Create spherical particles
            do k = 1, size(x)
                deposition_counter = deposition_counter + 1
                spheres(deposition_counter) = sphere(position=(/x(k), y(k), z/), radius=r(k), id=deposition_counter)
            end do
            
        enddo
        
        print*, N, 'particles generated.'
    
    end subroutine generate_particles_uniform
    
    subroutine generate_particles_normalx(spheres, mean, deviation, deposit_each_time, &
                                          box_size, pre_deposited, lower_lim, upper_lim)
        
        implicit none
    
        type(sphere), dimension(:), intent(inout) :: spheres
        integer, intent(in)  :: deposit_each_time
        real, intent(in) :: mean, deviation
        real, intent(in), optional :: box_size, lower_lim, upper_lim
        integer, intent(in), optional :: pre_deposited
        integer :: N, layers, i, j, k, deposition_counter, deposit_end_layer, deposit_each_time_
        real :: tmp_x, tmp_y, tmp_r, z, L, llim, ulim
        real, dimension(:), allocatable :: x, y, r
        logical :: add
    
        N = size(spheres)  ! number of particles
        layers = int(N/deposit_each_time) + 1
        deposit_end_layer = mod(N, deposit_each_time)
        z = 0.0
        
        deposition_counter = 0
        deposit_each_time_ = deposit_each_time
        L = 1.0
        llim = mean/5.0
        ulim = mean*4.0
        
        if (present(box_size)) L = box_size
        if (present(pre_deposited)) deposition_counter = pre_deposited
        if (present(lower_lim)) llim = lower_lim
        if (present(upper_lim)) ulim = upper_lim
        
        ! Generate particles in layer by layer and append them to spheres
        do i = 1, layers
            print*, 'Generating layer:', i
            
            if (allocated(x)) deallocate(x, y, r)
            allocate(x(0), y(0), r(0))
            if (i == layers) deposit_each_time_ = deposit_end_layer !!
            
            z = z + 2.0*ulim
            ! Generate a layer of non over-lapping particles
            do while (size(x) < deposit_each_time_)
                tmp_r = random_normalx(mean, deviation, llim, ulim)
                tmp_x = random_uniform(tmp_r, L-tmp_r)
                tmp_y = random_uniform(tmp_r, L-tmp_r)
                add = .true.
                
                do j = 1, size(x)
                    if (sqrt((tmp_x-x(j))**2 + (tmp_y-y(j))**2) < (tmp_r + r(j))) then
                        add = .false.
                        exit
                    endif
                end do
                
                if (add) then
                    x = (/x,tmp_x/)
                    y = (/y,tmp_y/)
                    r = (/r,tmp_r/)
                endif
            end do
            
            ! Create spherical particles
            do k = 1, size(x)
                deposition_counter = deposition_counter + 1
                spheres(deposition_counter) = sphere(position=(/x(k), y(k), z/), radius=r(k), id=deposition_counter)
            end do
            
        enddo
        
        print*, N, 'particles generated.'
    
    end subroutine generate_particles_normalx
    
    subroutine generate_particles_lognormalx(spheres, mean, deviation, deposit_each_time, &
                                          box_size, pre_deposited, lower_lim, upper_lim)
        
        implicit none
    
        type(sphere), dimension(:), intent(inout) :: spheres
        integer, intent(in)  :: deposit_each_time
        real, intent(in) :: mean, deviation
        real, intent(in), optional :: box_size, lower_lim, upper_lim
        integer, intent(in), optional :: pre_deposited
        integer :: N, layers, i, j, k, deposition_counter, deposit_end_layer, deposit_each_time_
        real :: tmp_x, tmp_y, tmp_r, z, L, llim, ulim
        real, dimension(:), allocatable :: x, y, r
        logical :: add
    
        N = size(spheres)  ! number of particles
        layers = int(N/deposit_each_time) + 1
        deposit_end_layer = mod(N, deposit_each_time)
        z = 0.0
        
        deposition_counter = 0
        deposit_each_time_ = deposit_each_time
        L = 1.0
        llim = mean/5.0
        ulim = mean*4.0
        
        if (present(box_size)) L = box_size
        if (present(pre_deposited)) deposition_counter = pre_deposited
        if (present(lower_lim)) llim = lower_lim
        if (present(upper_lim)) ulim = upper_lim
        
        ! Generate particles in layer by layer and append them to spheres
        do i = 1, layers
            print*, 'Generating layer:', i
            
            if (allocated(x)) deallocate(x, y, r)
            allocate(x(0), y(0), r(0))
            if (i == layers) deposit_each_time_ = deposit_end_layer !!
            
            z = z + 2.0*ulim
            ! Generate a layer of non over-lapping particles
            do while (size(x) < deposit_each_time_)
                tmp_r = random_lognormalx(mean, deviation, llim, ulim)
                tmp_x = random_uniform(tmp_r, L-tmp_r)
                tmp_y = random_uniform(tmp_r, L-tmp_r)
                add = .true.
                
                do j = 1, size(x)
                    if (sqrt((tmp_x-x(j))**2 + (tmp_y-y(j))**2) < (tmp_r + r(j))) then
                        add = .false.
                        exit
                    endif
                end do
                
                if (add) then
                    x = (/x,tmp_x/)
                    y = (/y,tmp_y/)
                    r = (/r,tmp_r/)
                endif
            end do
            
            ! Create spherical particles
            do k = 1, size(x)
                deposition_counter = deposition_counter + 1
                spheres(deposition_counter) = sphere(position=(/x(k), y(k), z/), radius=r(k), id=deposition_counter)
            end do
            
        enddo
        
        print*, N, 'particles generated.'
    
    end subroutine generate_particles_lognormalx


end module generate_particles

!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%!!
!!                                                       !!
!!                 Module dem_core                       !!
!!                                                       !!
!!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%!!

module dem_core

    use dem_elements
    use linalg
    implicit none
    
    contains
    
    function hash(vb, grid)
        implicit none
        integer :: vb(3), grid, hash
        
        hash = (vb(1) + 1) + grid*(vb(2) + vb(3))
    end function hash
    
    !subroutine check_contact(elements, walls, grid, R_max, bs_x, bs_y, bs_z)
    !    !! using virtual box
    !    implicit none
    !    type(sphere), dimension(:), intent(inout) :: elements
    !    type(wall), dimension(:), intent(in) :: walls
    !    real, intent(in) :: R_max, bs_x, bs_y, bs_z
    !    integer, intent(in) :: grid
    !    type(vbox), dimension(grid*grid*grid) :: vboxes
    !    integer :: n, i, j, k, ii, jj, kk, ib, vb(3), vr(3)
    !    real :: xx, yy, zz
    !    real :: pos1(3), pos2(3), r1, r2, dsq
    !    
    !    !bs_x = sample_size(1)/grid
    !    !bs_y = sample_size(2)/grid
    !    !bs_z = sample_size(3)/grid
    !    do n = 1, size(elements)
    !        pos1 = elements(n)%position
    !        r1 = elements(n)%radius
    !        i = int(pos1(1)/bs_x)
    !        if (i > grid - 1) then
    !            i = grid - 1
    !        else if (i < 0) then
    !            i = 0
    !        j = int(pos1(2)/bs_y)
    !        if (j > grid - 1) then
    !            j = grid - 1
    !        else if (j < 0) then
    !            j = 0
    !        k = int(pos1(3)/bs_z)
    !        if (k > grid - 1) then
    !            k = grid - 1
    !        else if (k < 0) then
    !            k = 0
    !        
    !        xx = mod(pos1(1), bs_x)
    !        if (xx < R_max + r1) then
    !            ii = -1
    !        else if (xx >= bs_x - R_max -r1) then
    !            ii = 1
    !        else
    !            ii = 0
    !        end if
    !        
    !        yy = mod(pos1(2), bs_y)
    !        if (yy < R_max + r1) then
    !            jj = -1
    !        else if (yy >= bs_y - R_max -r1) then
    !            jj = 1
    !        else
    !            jj = 0
    !        end if
    !        
    !        zz = mod(pos1(3), bs_z)
    !        if (zz < R_max + r1) then
    !            kk = -1
    !        else if (zz >= bs_z - R_max -r1) then
    !            kk = 1
    !        else
    !            kk = 0
    !        end if
    !        
    !        ib = hash((/i, j, k/), grid)
    !        !! first initialize vboxes(ib)%el_ids outside the loop
    !        vboxes(ib)%el_ids = (/vboxes(ib)%el_ids, n/)
    !        elements(n)%vbox = (/i, j, k/)
    !        elements(n)%vrank = (/ii, jj, kk/)
    !    end do
    !    
    !    do n = 1, size(elements)
    !        vb = elements(n)%vbox
    !        i = vb(1)
    !        j = vb(2)
    !        k = vb(3)
    !        vr = elements(n)%vrank
    !        rank = sum(abs(vb)) !! abs ?
    !        ib = hash(i, j, k, grid)
    !        nnvb = (/ib/)
    !        ii = i + vr(1)
    !        jj = j + vr(2)
    !        kk = k + vr(3)
    !        vbijk(:,1) = (/ii, j, k/)
    !        vbijk(:,2) = (/i, jj, k/)
    !        vbijk(:,3) = (/i, j, kk/)
    !        vbijk(:,4) = (/ii, jj, k/)
    !        vbijk(:,5) = (/ii, j, kk/)
    !        vbijk(:,6) = (/i, jj, kk/)
    !        vbijk(:,7) = (/ii, jj, kk/)
    !        do p = 1, 7
    !            if (.not. (any(vbijk(:,p) < 0) .or. any(vbijk(:,p) >= grid)) )then
    !                ib = hash(vbijk(:,p), grid)
    !                if (.not. any(nnvb == ib)) nnvb = (/nnvb, ib/)
    !            end if
    !        end do
    !        neighbours = (//)  ! valid syntax?
    !        do p = 1, size(nnvb)
    !            ib = nnvb(p)
    !            neighbours = (/neighbours, vboxes(ib)%el_ids/)
    !        end do
    !        
    !        ! contact checking
    !        nn_el = (//)  ! valid syntax?
    !        pos1 = elements(n)%position
    !        r1 = elements(n)%radius
    !        do m = 1, size(neighbours)
    !            pos2 = elements(m)%position
    !            r1 = elements(m)%radius
    !            dsq = sum((pos1 - pos2)**2)
    !            if (dsq <= (r1 + r2)**2) nn_el = (/nn_el, m/)
    !        end do
    !        do l = 1, size(walls)  ! element-wall contact
    !            side = walls(l)%side
    !            wall_pos = walls(l)%origin
    !            nn_wall = (//)  ! valid syntax?
    !            if (side == 'TOP') then  ! top (z-axis)
    !                if (pos1(3)+r1 >= wall_pos(3)) then
    !                    nn_wall = (/nn_wall, l/)
    !                endif
    !            else if (side == 'BOTTOM') then  ! bottom (z-axis)
    !                if (pos1(3)-r1 <= wall_pos(3)) then
    !                    nn_wall = (/nn_wall, l/)
    !                endif
    !            end if
    !            if (side == 'LEFT') then  ! left (y-axis)
    !                if (pos1(2)-r1 <= wall_pos(2)) then
    !                    nn_wall = (/nn_wall, l/)
    !                endif
    !            else if (side == 'RIGHT') then  ! right (y-axis)
    !                if (pos1(2)+r1 >= wall_pos(2)) then
    !                    nn_wall = (/nn_wall, l/)
    !                endif
    !            end if
    !            if (side == 'FRONT') then  ! front (x-axis)
    !                if (pos1(1)+r1 >= wall_pos(1)) then
    !                    nn_wall = (/nn_wall, l/)
    !                endif
    !            else if (side == 'BACK') then  ! back (x-axis)
    !                if (pos1(1)-r1 <= wall_pos(1)) then
    !                    nn_wall = (/nn_wall, l/)
    !                endif
    !            end if
    !            !else
    !            !    print*, 'Error! Only (TOP,BOTTOM,LEFT,RIGHT,FRONT,BACK) side names are allowed.'
    !            !endif
    !        end do
    !        
    !    end do
    !    
    !end subroutine check_contact

    subroutine calculate_contact_force(elements, walls, dt, timestep, young_modulus, poisson_ratio, friction, calculate_stress)

        !*******************************************************
        !* Uses Displacement Law. Checks for elements that are *
        !* in contact to each-other and calculates contact     *
        !* forces through the displacements of the contact     *
        !* points and updates them.                            *
        !*******************************************************
    
        implicit none
        type(sphere), dimension(:), intent(inout) :: elements
        type(wall), dimension(:), intent(in) :: walls
        real, intent(in) ::  dt
        integer, intent(in) :: timestep
        logical, intent(in), optional :: calculate_stress  
        real, intent(in), optional :: poisson_ratio, friction
        logical :: cal_stress
        real :: young_modulus
        real, dimension(3) :: pos1, pos2, v1, v2, omega1, omega2, n, wall_pos
        real, dimension(3) :: v1_c, v2_c, v_c_rel, v_c_rel_t, dF_s, f_s, v_c, v_c_t
        real :: d, r1, r2, F_nj, F, F_nk, k_n, k_s, dx_n, kn1, kn2, ks1, ks2, d_sq
        real :: miu, poi_rat, r_mean, kn_w, ks_w, Rc, fc(3), stress_c(3,3)
        integer, dimension(:), allocatable :: elements_in_contact, walls_in_contact
        integer :: i, j, k, number_of_particles, old_i, old_id, id_wall, id_el
        integer :: jj, kk, jj_demi(1), kk_demi(1)
        character*6 :: side
        type(sphere) :: element_i, element_j
        
        poi_rat = 2.5 
        miu = 0.5
        cal_stress = .false.
        if (present(poisson_ratio)) poi_rat = poisson_ratio
        if (present(friction)) miu = friction
        if (present(calculate_stress)) cal_stress = calculate_stress
        
        !********************* Check contact *********************!
        number_of_particles = size(elements)  ! number of particles
        
        do i = 1, number_of_particles  ! reset contact lists
            element_i = elements(i)  ! to reduce accessing a large array repeatedly
            if (allocated(element_i%in_contact_el)) deallocate(element_i%in_contact_el)
            allocate(element_i%in_contact_el(0))
            
            if (allocated(element_i%in_contact_wall)) deallocate(element_i%in_contact_wall)
            allocate(element_i%in_contact_wall(0))
            elements(i) = element_i
        end do
    
        do i = 1, number_of_particles
            element_i = elements(i)
            pos1 = element_i%position 
            r1 = element_i%radius
            do j = i+1,number_of_particles  ! element-element contact
                pos2 = elements(j)%position
                r2 = elements(j)%radius
                d_sq = (pos1(1)-pos2(1))**2 + (pos1(2)-pos2(2))**2 + (pos1(3)-pos2(3))**2 ! use d_sq to optimize
                if (d_sq <= (r1 + r2)**2) then
                    element_i%in_contact_el = (/ element_i%in_contact_el, j /)
                    elements(j)%in_contact_el = (/ elements(j)%in_contact_el, i /)
                endif
            enddo
        
            do k = 1, size(walls)  ! element-wall contact
                side = walls(k)%side
                wall_pos = walls(k)%origin
                
                if (side == 'TOP') then  ! top (z-axis)
                    if (pos1(3)+r1 >= wall_pos(3)) then
                        element_i%in_contact_wall = (/element_i%in_contact_wall, k/)
                    endif
                else if (side == 'BOTTOM') then  ! bottom (z-axis)
                    if (pos1(3)-r1 <= wall_pos(3)) then
                        element_i%in_contact_wall = (/element_i%in_contact_wall, k/)
                    endif
                else if (side == 'LEFT') then  ! left (y-axis)
                    if (pos1(2)-r1 <= wall_pos(2)) then
                        element_i%in_contact_wall = (/element_i%in_contact_wall, k/)
                    endif
                else if (side == 'RIGHT') then  ! right (y-axis)
                    if (pos1(2)+r1 >= wall_pos(2)) then
                        element_i%in_contact_wall = (/element_i%in_contact_wall, k/)
                    endif
                else if (side == 'FRONT') then  ! front (x-axis)
                    if (pos1(1)+r1 >= wall_pos(1)) then
                        element_i%in_contact_wall = (/element_i%in_contact_wall, k/)
                    endif
                else if (side == 'BACK') then  ! back (x-axis)
                    if (pos1(1)-r1 <= wall_pos(1)) then
                        element_i%in_contact_wall = (/element_i%in_contact_wall, k/)
                    endif
                else
                    print*, 'Error! Only (TOP,BOTTOM,LEFT,RIGHT,FRONT,BACK) side names are allowed.'
                endif
            enddo
            elements(i) = element_i
        enddo
    
        !*************** Calculate contact force ***************!
        
        r_mean = sum((/ (elements(i)%radius, i=1,size(elements)) /)) / size(elements)
        kn_w = 1.1 * 4.0*r_mean*young_modulus  ! wall stiffness is slightly greater than avg particle stiffness.
        ks_w = kn_w/poi_rat
        
        ! Particle-Particle contact force
        do i = 1, number_of_particles
            element_i = elements(i)  ! to reduce accessing a large array repeatedly
            elements_in_contact = element_i%in_contact_el
            walls_in_contact = element_i%in_contact_wall
            if (allocated(element_i%old_contact_el)) then
            do old_i = 1, size(element_i%old_contact_el)  ! remove shear forces for old contacts that are not currently in contact.
                old_id = element_i%old_contact_el(old_i)
                if (.not. any(elements_in_contact == old_id)) then
                    call del(element_i%shear_contact_force_el, old_id)  ! remove shear force due to old_id th element 
                endif
            enddo
            endif
        
            if (allocated(element_i%old_contact_wall)) then
            do old_i = 1, size(element_i%old_contact_wall)
                old_id = element_i%old_contact_wall(old_i)
                if (.not. any(walls_in_contact == old_id)) then
                    call del(element_i%shear_contact_force_wall, old_id)  ! remove shear force due to old_id th wall
                endif
            enddo
            endif
        
            pos1 = element_i%position
            r1 = element_i%radius
            v1 = element_i%linear_velocity
            omega1 = element_i%angular_velocity
            element_i%normal_contact_force = (/0.,0.,0./) ! reset normal contact force
            
            kn1 = 4.0*r1*young_modulus  ! normal stiffness const.
            ks1 = kn1/poi_rat  ! shear stiffness const.
            do j = 1,size(elements_in_contact)  ! circle-circle contact force
                id_el = elements_in_contact(j)
                element_j = elements(id_el)
                if (allocated(element_i%old_contact_el)) then
                    if (.not. any(element_i%old_contact_el == id_el)) then
                        call append(element_i%shear_contact_force_el, id_el, (/0.,0.,0./))  ! initiate shear force for new contact
                    endif
                else
                    call append(element_i%shear_contact_force_el, id_el, (/0.,0.,0./))
                end if
                
                pos2 = element_j%position
                r2 = element_j%radius
                v2 = element_j%linear_velocity
                omega2 = element_j%angular_velocity
                kn2 = 4.0*r2*young_modulus
                ks2 = kn2/poi_rat
                
                d = sqrt((pos1(1)-pos2(1))**2 + (pos1(2)-pos2(2))**2 + (pos1(3)-pos2(3))**2)
                n = (pos1 - pos2)/d
                
                v1_c = v1 + cross(omega1,n)*(-r1) ! contact point velocity of particle 1
                v2_c = v2 + cross(omega2,n)*(r2)  ! contact point velocity of particle 2
                v_c_rel = v2_c - v1_c  ! relative contact velocity
                v_c_rel_t = v_c_rel - (v_c_rel(1)*n(1) + v_c_rel(2)*n(2) + v_c_rel(3)*n(3))*n  ! tangential component of v_c_rel
                k_n = kn1*kn2/(kn1 + kn2)
                k_s = ks1*ks2/(ks1 + ks2)
                
                F_nj = k_n * (r1 + r2 - d)  ! U^n = r1 + r2 - d
                dF_s = k_s * v_c_rel_t * dt
    
                element_i%normal_contact_force = element_i%normal_contact_force + F_nj*n
                jj_demi = findloc(element_i%shear_contact_force_el%keys, id_el)  ! findloc returns an array
                jj = jj_demi(1)
                if (jj == 0) error stop 'jj_demi findloc error'
                
                element_i%shear_contact_force_el%values(jj,:) = element_i%shear_contact_force_el%values(jj,:) + dF_s  ! TODO: check the operation 
                f_s = element_i%shear_contact_force_el%values(jj,:)
                F = sqrt(f_s(1)*f_s(1) + f_s(2)*f_s(2) + f_s(3)*f_s(3))
                
                ! splipping condition
                if (F > miu*F_nj) then
                    element_i%shear_contact_force_el%values(jj,:) = miu*F_nj*f_s/F  ! f_s/F gives the direction of the shear force
                end if
                
                if (cal_stress) then
                    fc = element_i%shear_contact_force_el%values(jj,:) + F_nj*n
                    Rc = (r1 - r2 + d)/2  ! distance of the contact point
                    stress_c = tensor_product(-n, fc) * Rc
                    element_i%stress = element_i%stress + stress_c
                end if
            enddo
            
            ! Particle-Wall contact force
            do k = 1, size(walls_in_contact) 
                id_wall = walls_in_contact(k)
                if (allocated(element_i%old_contact_wall)) then
                    if (.not. any(element_i%old_contact_wall == id_wall)) then
                        call append(element_i%shear_contact_force_wall, id_wall, (/0.,0.,0./))  ! initiate shear force for new contact
                    end if
                else
                    call append(element_i%shear_contact_force_wall, id_wall, (/0.,0.,0./))
                endif
                wall_pos = walls(id_wall)%origin
                
                side = walls(id_wall)%side
                if (side == 'BOTTOM') then
                    n = (/0, 0, 1/)
                    dx_n = wall_pos(3) - pos1(3) + r1
                else if (side == "TOP") then
                    n = (/0, 0, -1/)
                    dx_n = pos1(3) + r1 - wall_pos(3)
                else if (side == "LEFT") then
                    n = (/0, 1, 0/)
                    dx_n = wall_pos(2) - pos1(2) + r1
                else if (side == "RIGHT") then
                    n = (/0, -1, 0/)
                    dx_n = pos1(2) + r1 - wall_pos(2)
                else if (side == "FRONT") then
                    n = (/-1, 0, 0/)
                    dx_n = pos1(1) + r1 - wall_pos(1)
                else if (side == "BACK") then
                    n = (/1, 0, 0/)
                    dx_n = wall_pos(1) - pos1(1) + r1
                
                end if
                
                v_c = -(v1 + cross(n,omega1)*(-r1))  ! contact point velocity
                v_c_t = v_c - (v_c(1)*n(1) + v_c(2)*n(2) + v_c(3)*n(3))*n  ! tangential component of v_c
                k_n = kn1*kn_w/(kn1 + kn_w)  
                k_s = ks1*ks_w/(ks1 + ks_w)
                F_nk = k_n*dx_n 
                dF_s = k_s*v_c_t*dt
                
                ! update contact forces
                element_i%normal_contact_force = element_i%normal_contact_force + F_nk*n
                kk_demi = findloc(element_i%shear_contact_force_wall%keys, id_wall)  ! findloc returns an array
                kk = kk_demi(1)
                element_i%shear_contact_force_wall%values(kk,:) = element_i%shear_contact_force_wall%values(kk,:) + dF_s !*
                f_s = element_i%shear_contact_force_wall%values(kk,:)
                F = sqrt(f_s(1)*f_s(1) + f_s(2)*f_s(2) + f_s(3)*f_s(3))
                
                ! splipping condition
                if (F > miu*F_nk) then
                    element_i%shear_contact_force_wall%values(kk,:) = miu*F_nk*f_s/F
                end if 
            enddo
            
            ! update old contact list
            element_i%old_contact_el = elements_in_contact
            element_i%old_contact_wall = walls_in_contact
            
            elements(i) = element_i
        enddo
        
    end subroutine calculate_contact_force
        
    subroutine install_bonds(bonds, bds_bonds, elements, Lx, Ly, Lz, tensile_strength, shear_strength)
        
        implicit none
        
        type(bond), dimension(:), allocatable, intent(out) :: bonds
        type(sphere), dimension(:), intent(inout) :: elements
        type(boundary_side_bonds), intent(out) :: bds_bonds ! boundary sided bond ids
        real, intent(in) :: tensile_strength, shear_strength  !! TODO: use array with diff strengths
        real, intent(in) :: Lx, Ly, Lz
        integer :: i, j, ib, N_bonds, ib_loc(1)
        integer, allocatable :: contact_pair(:,:), contact_list(:), nn_bonds(:)
        real, allocatable :: bn_lengths(:)
        real :: d, r1, r2, pos1(3), pos2(3), length
        real, parameter :: epsilon=0.05
        
        allocate(contact_list(0), bn_lengths(0), nn_bonds(0))
        do i = 1, size(elements)
            allocate(elements(i)%bonded_with(0))
            pos1 = elements(i)%position
            r1 = elements(i)%radius
            do j = i+1, size(elements)
                pos2 = elements(j)%position
                r2 = elements(j)%radius
                d = sqrt((pos1(1)-pos2(1))**2 + (pos1(2)-pos2(2))**2 + (pos1(3)-pos2(3))**2)
                length = (r1 + r2)*(1 + epsilon)
                if (d <= length) then
                    contact_list = (/contact_list,i,j/)
                    bn_lengths = (/bn_lengths, d/)
                endif
            end do
        end do
        N_bonds = size(contact_list)/2
        contact_pair = reshape(contact_list, (/2,N_bonds/))
        
        allocate(bonds(N_bonds))
        do ib = 1, N_bonds
            ! create bond element
            bonds(ib) = bond(id=ib, bonded_between=contact_pair(:,ib), length=bn_lengths(ib), &
                             tensile_strength=tensile_strength, shear_strength=shear_strength)
            i = contact_pair(1,ib)
            j = contact_pair(2,ib)
            ! append bond id to the corresponding paired elements' 'bonded_with' array.
            elements(i)%bonded_with = (/elements(i)%bonded_with, ib/)
            elements(j)%bonded_with = (/elements(j)%bonded_with, ib/)
            ! Initiate shear force for each bond 
            call append(elements(i)%shear_bond_force, ib, (/0.,0.,0./))
            call append(elements(j)%shear_bond_force, ib, (/0.,0.,0./))
            !Initiate torque for each bond
            call append(elements(i)%torque_b, ib, (/0.,0.,0./))
            call append(elements(j)%torque_b, ib, (/0.,0.,0./))
        end do
        
        ! Find neighbouring bonds 
        do ib = 1, N_bonds
            i = bonds(ib)%bonded_between(1)
            j = bonds(ib)%bonded_between(2)
            nn_bonds = (/elements(i)%bonded_with, elements(j)%bonded_with/)
            ib_loc = findloc(nn_bonds,ib) ! the ib-th bond is present in nn_bonds twice
            nn_bonds = (/nn_bonds(:ib_loc(1)-1), nn_bonds(ib_loc(1)+1:)/) ! remove first ib
            ib_loc = findloc(nn_bonds,ib) 
            nn_bonds = (/nn_bonds(:ib_loc(1)-1), nn_bonds(ib_loc(1)+1:)/) ! remove second ib
            bonds(ib)%nn_bonds = nn_bonds
        end do
        deallocate(contact_list, contact_pair, bn_lengths, nn_bonds)
        
        print*, 'Total bonds installed:', N_bonds
        
        ! Define side bonds (close to walls)
        allocate(bds_bonds%top_side_bonds(0), bds_bonds%right_side_bonds(0), bds_bonds%front_side_bonds(0))
        allocate(bds_bonds%bottom_side_bonds(0), bds_bonds%left_side_bonds(0), bds_bonds%back_side_bonds(0))
        do ib = 1, N_bonds
            i = bonds(ib)%bonded_between(1)
            j = bonds(ib)%bonded_between(2)
            pos1 = elements(i)%position
            r1 = elements(i)%radius
            pos2 = elements(j)%position
            r2 = elements(j)%radius
            ! TOP side
            if ((pos1(3)+r1 >= Lx) .or. (pos2(3)+r2 >= Lx)) then
                bds_bonds%top_side_bonds = (/bds_bonds%top_side_bonds, ib/)
            end if
            ! RIGHT side
            if ((pos1(2)+r1 >= Ly) .or. (pos2(2)+r2 >= Ly)) then
                bds_bonds%right_side_bonds = (/bds_bonds%right_side_bonds, ib/)
            end if
            ! FRONT side
            if ((pos1(1)+r1 >= Lz) .or. (pos2(1)+r2 >= Lz)) then
                bds_bonds%front_side_bonds = (/bds_bonds%front_side_bonds, ib/)
            end if
            ! BOTTOM side
            if ((pos1(3)-r1 <= 0) .or. (pos2(3)-r2 <= 0)) then
                bds_bonds%bottom_side_bonds = (/bds_bonds%bottom_side_bonds, ib/)
            end if
            ! LEFT side
            if ((pos1(2)-r1 <= 0) .or. (pos2(2)-r2 <= 0)) then
                bds_bonds%left_side_bonds = (/bds_bonds%left_side_bonds, ib/)
            end if
            ! BACK side
            if ((pos1(1)-r1 <= 0) .or. (pos2(1)-r2 <= 0)) then
                bds_bonds%back_side_bonds = (/bds_bonds%back_side_bonds, ib/)
            end if
        end do
        
    end subroutine install_bonds


    subroutine calculate_bond_force(bonds, elements, dt, timestep, young_modulus_bn, poisson_ratio_bn, frac_count)
    
        !**********************************************
        !* Calculates bond forces between each bonded *
        !* pairs, maximum stress on them and breaks a *
        !* bond if stress on it is greater than its   *
        !* strength.                                  *
        !**********************************************
        
        implicit none
        type(sphere), dimension(:), intent(inout) :: elements
        type(bond), dimension(:), intent(inout) :: bonds
        !integer, intent(out) ::  tot_frac 
        integer, intent(inout) :: frac_count(2)
        real, intent(in) :: dt, young_modulus_bn
        real, intent(in), optional :: poisson_ratio_bn
        integer :: ib, i, j, iib, jjb, iib_dummy(1), jjb_dummy(1)
        real, parameter :: PI=3.1415926536
        real :: poiso_bn, r1, r2, d, lambda, R_b, A, lin_moment, pol_moment, k_b_n, k_b_s
        real :: dx_b_n, f_b_n, M_n, M_s, Fbs, bn_length, Rc1, Rc2
        real :: tensile_strength, shear_strength, tensile_stress_max, shear_stress_max
        real, dimension(3) :: pos1, pos2, v1, v2, n, v1_c, v2_c, v_c_rel, v_c_rel_t
        real, dimension(3) :: omega1, omega2, omega_rel, omega_rel_n, omega_rel_s, dtheta_n, dtheta_s
        real, dimension(3) :: dM_n, dM_s, moment_n, moment_s, df_b_s, f_b_s, tau1, tau2
        type(sphere) :: element_i, element_j
        real :: fc1(3), stress1(3,3), stress2(3,3)
        integer, intent(in) :: timestep
        
        if (present(poisson_ratio_bn)) then
            poiso_bn = poisson_ratio_bn
        else
            poiso_bn = 2.5
        end if
        
        do i = 1, size(elements)
            elements(i)%normal_bond_force = 0.
        end do
        
        !frac_count = (/0,0/)
        !tot_frac = 0
        do ib = 1, size(bonds)
            if (.not. bonds(ib)%broken) then
                i = bonds(ib)%bonded_between(1)
                j = bonds(ib)%bonded_between(2)
                bn_length = bonds(ib)%length
                element_i = elements(i)
                element_j = elements(j)
                
                pos1 = element_i%position
                r1 = element_i%radius
                v1 = element_i%linear_velocity
                omega1 = element_i%angular_velocity
                
                pos2 = element_j%position
                r2 = element_j%radius
                v2 = element_j%linear_velocity
                omega2 = element_j%angular_velocity
                
                d = sqrt((pos2(1)-pos1(1))**2 + (pos2(2)-pos1(2))**2 + (pos2(3)-pos1(3))**2)
                n = (pos1-pos2)/d
                lambda = 1.0   ! bond-radius multiplier.
                R_b = min(r1, r2) * lambda
                
                A = PI * R_b**2  ! cross-sectional area of the bond
                lin_moment = PI/4.0 * R_b**4  ! moment of inertia 
                pol_moment = PI/2.0 * R_b**4  ! polar moment of inertia
                k_b_n = young_modulus_bn/(r1 + r2)  ! normal bond stiffness
                k_b_s = k_b_n/poiso_bn  ! shear bond stiffness
                dx_b_n = d - bn_length
                f_b_n = -k_b_n * dx_b_n * A  !  normal bond force 
                
                v1_c = v1 + cross(omega1,n)*(-r1) ! contact point velocity of particle 1
                v2_c = v2 + cross(omega2,n)*(r2)  ! contact point velocity of particle 2
                v_c_rel = v2_c - v1_c  ! relative contact velocity
                v_c_rel_t = v_c_rel - (v_c_rel(1)*n(1) + v_c_rel(2)*n(2) + v_c_rel(3)*n(3)) * n  ! tangential component of relative contact velocity
                
                df_b_s = k_b_s*A*v_c_rel_t*dt  ! increment in shear bond force
                iib_dummy = findloc(element_i%shear_bond_force%keys, ib)
                iib = iib_dummy(1)
                jjb_dummy = findloc(element_j%shear_bond_force%keys, ib)
                jjb = jjb_dummy(1)
                f_b_s = element_i%shear_bond_force%values(iib,:) + df_b_s  !
                Fbs = sqrt(f_b_s(1)*f_b_s(1) + f_b_s(2)*f_b_s(2) + f_b_s(3)*f_b_s(3))
                
                omega_rel = omega1 - omega2
                omega_rel_n = (omega_rel(1)*n(1) + omega_rel(2)*n(2) + omega_rel(3)*n(3))*n
                omega_rel_s = omega_rel - omega_rel_n
                dtheta_n = omega_rel_n*dt
                dtheta_s = omega_rel_s*dt
                dM_n = -k_b_s*pol_moment*dtheta_n ! change in moment normal component
                dM_s = -k_b_n*lin_moment*dtheta_s ! change in moment shear component
                moment_n = bonds(ib)%normal_moment + dM_n
                moment_s = bonds(ib)%shear_moment + dM_s
                M_n = sqrt(moment_n(1)*moment_n(1) + moment_n(2)*moment_n(2) + moment_n(3)*moment_n(3))
                M_s = sqrt(moment_s(1)*moment_s(1) + moment_s(2)*moment_s(2) + moment_s(3)*moment_s(3))
                
                tensile_stress_max = (-f_b_n/A) + M_s*R_b/lin_moment
                shear_stress_max = Fbs/A + M_n*R_b/pol_moment 
                tensile_strength = bonds(ib)%tensile_strength
                shear_strength = bonds(ib)%shear_strength
                
                ! check for bond break here.
                if (tensile_stress_max .gt. tensile_strength) then
                    call del(element_i%shear_bond_force, ib)  ! remove shear force for broken bonds
                    call del(element_j%shear_bond_force, ib)
                    call del(element_i%torque_b, ib)  ! remove torque for broken bonds
                    call del(element_j%torque_b, ib)
                    print*, 'Tensile failure ::', ib, ':', i, j
                    bonds(ib)%broken = .true.
                    frac_count(1) = frac_count(1) + 1
                    !tot_frac = tot_frac + 1
                    !print*,tot_frac
                else if (shear_stress_max .gt. shear_strength) then
                    call del(element_i%shear_bond_force, ib)  ! remove shear force for broken bonds
                    call del(element_j%shear_bond_force, ib)
                    call del(element_i%torque_b, ib)  ! remove torque for broken bonds
                    call del(element_j%torque_b, ib)
                    print*, 'shear failure ::', ib, ':', i, j
                    bonds(ib)%broken = .true.
                    frac_count(2) = frac_count(2) + 1
                    !tot_frac = tot_frac + 1
                    !print*,tot_frac
                else
                    element_i%normal_bond_force = element_i%normal_bond_force + f_b_n*n  ! add to bond_force if bond is not broken.
                    element_i%shear_bond_force%values(iib,:) = f_b_s
                    element_j%normal_bond_force = element_j%normal_bond_force - f_b_n*n 
                    element_j%shear_bond_force%values(jjb,:) = - f_b_s  !
                    bonds(ib)%normal_moment = moment_n
                    bonds(ib)%shear_moment = moment_s
                    
                    ! update torque due to shear bond force
                    Rc1 = (r1 - r2 + d)/2.0
                    Rc2 = (r2 - r1 + d)/2.0
                    tau1 = cross(n,f_b_s)*(-Rc1)
                    tau2 = cross(n,-f_b_s)*(Rc2)
                    element_i%torque_b%values(iib,:) = tau1
                    element_j%torque_b%values(jjb,:) = tau2
                    
                    ! update stress due to bond force
                    fc1 = f_b_n*n + f_b_s 
                    stress1 = Rc1 * tensor_product(-n, fc1)
                    stress2 = (Rc2/Rc1) * stress1  ! fc2 = - fc1, n2 = -n1 =>> tensor_product(n1, fc1) == tensor_product(n2, fc2)
                    element_i%stress = element_i%stress + stress1
                    element_j%stress = element_j%stress + stress2
                endif
                elements(i) = element_i
                elements(j) = element_j
            endif
            !print*,frac_count
            !tot_frac = frac_count(1) + frac_count(2)
        end do
    
    end subroutine calculate_bond_force


    subroutine update_state(elements, walls, dt, density, alpha, gravity, use_bond_force)
                                   
        !*********************************************
        !* Apply Newton's Law to get the change in   *
        !* velocity and positions and update them.   *
        !*********************************************

        implicit none
        type(sphere), dimension(:), intent(inout) :: elements
        type(wall), dimension(:), intent(in) :: walls
        real, intent(in) :: dt, density, alpha
        real, intent(in), optional :: gravity(3)
        logical, intent(in), optional :: use_bond_force
        logical :: cal_bond
        integer :: number_of_particles, i
        real, dimension(3) :: g , f_g, f_b, f_n, f, torque, velocity, dv, dpos, d_omega, a, v1_2
        real :: radius, mass
        real(kind=4) :: inertia
        type(sphere) :: element_i

        number_of_particles = size(elements)
        g = (/0.,0.,0./)  ! gravity
        cal_bond = .true.
        if(present(gravity)) g = gravity
        if(present(use_bond_force)) cal_bond = use_bond_force
        do i = 1, number_of_particles
            element_i = elements(i)
            radius = element_i%radius
            mass = (4.0/3)*3.1415926536*(radius**3)*density  ! pi = 3.1415926536
            velocity = element_i%linear_velocity
            inertia = (2.0/5) * mass * radius**2  ! I = (2/5)*M*R**2
            
            ! get forces and torques
            f_g = mass*g  ! gravitational force
            f_n = element_i%normal_contact_force
            f = f_g + f_n
            if (cal_bond) then
                f_b = element_i%normal_bond_force
                f = f + f_b
            endif
            f = f - alpha*abs(f)*signs(velocity)  ! damping
            
            ! calculate change in velocity and positions and update changes  
            ! using leave frog method.
            a = f/mass
            v1_2 = element_i%linear_velocity + element_i%acceleration*dt/2 ! velocity at (i+1/2)th step        
            element_i%position = element_i%position + v1_2*dt
            element_i%linear_velocity = v1_2 + a*dt/2
            element_i%acceleration = a
            
            torque = get_torque(elements, walls, i, cal_bond)
            d_omega = torque*dt/inertia
            element_i%angular_velocity = element_i%angular_velocity + d_omega
            elements(i) = element_i
        end do
    
    end subroutine

    function get_torque(elements, walls, id, cal_bond)
        ! Calculates total torque acting on the id'th element of the given elements
        ! due to all other elements and walls that are in contact with it.
        
        implicit none
        type(sphere), dimension(:), intent(in) :: elements
        type(wall), dimension(:), intent(in) :: walls
        integer, intent(in) :: id
        logical, intent(in), optional :: cal_bond
        real,dimension(3) :: pos1, pos2, shear_force, get_torque, torque_i, wall_pos, n
        real :: r1, r2, d, Rc, dx_n
        character(len=6) :: side
        integer :: j, k, key, ib
        type(sphere) :: element_id
        logical :: cal_bond_torque
        
        if(present(cal_bond)) then
            cal_bond_torque = cal_bond
        else
            cal_bond_torque = .true.
        endif
        
        element_id = elements(id)
        r1 = element_id%radius
        pos1 = element_id%position
        get_torque = (/0.,0.,0./)
        
        do j = 1, size(element_id%in_contact_el)  ! claculating torque due to the elements in contact
            key = element_id%shear_contact_force_el%keys(j)
            pos2 = elements(key)%position
            r2 = elements(key)%radius
            d = sqrt((pos2(1)-pos1(1))**2 + (pos2(2)-pos1(2))**2 + (pos2(3)-pos1(3))**2)
            n = (pos1 - pos2)/d
            Rc = (r1 - r2 + d)/2  ! distance of the contact point
            shear_force = element_id%shear_contact_force_el%values(j,:)  ! TODO: consider_shear_bond forces also. !**urgent
            torque_i = cross(n, shear_force)*(-Rc)
            get_torque = get_torque + torque_i   
        end do
    
        do k = 1, size(element_id%in_contact_wall)  ! claculating torque due to the walls in contact
            key = element_id%shear_contact_force_wall%keys(k)
            side = walls(key)%side
            wall_pos = walls(key)%origin
            if (side == 'BOTTOM') then
                n = (/0, 0, 1/)
                dx_n = wall_pos(3) - pos1(3) + r1
            else if (side == "TOP") then
                n = (/0, 0, -1/)
                dx_n = pos1(3) + r1 - wall_pos(3)
            else if (side == "LEFT") then
                n = (/0, 1, 0/)
                dx_n = wall_pos(2) - pos1(2) + r1
            else if (side == "RIGHT") then
                n = (/0, -1, 0/)
                dx_n = pos1(2) + r1 - wall_pos(2)
            else if (side == "FRONT") then
                n = (/-1, 0, 0/)
                dx_n = pos1(1) + r1 - wall_pos(1)
                else if (side == "BACK") then
                n = (/1, 0, 0/)
                dx_n = wall_pos(1) - pos1(1) + r1
            end if
            
            Rc = r1 - dx_n/2.0
            shear_force = element_id%shear_contact_force_wall%values(k,:)
            torque_i = cross(n,shear_force)*(-Rc)
            get_torque = get_torque + torque_i 
        end do
        if (cal_bond_torque) then
            if (allocated(element_id%torque_b%keys)) then
                do ib = 1, size(element_id%torque_b%keys)
                    get_torque = get_torque + element_id%torque_b%values(ib,:)
                end do
            endif
        endif
        
    end function get_torque
    
    function signs(a)
        ! Returns signs of each elements of an array a
        implicit none
        real, dimension(3), intent(in) :: a
        integer :: signs(3), i
        
        do i = 1,3
            if (a(i) == 0) then
                signs(i) = 0
            else if (a(i) > 0) then
                signs(i) = 1
            else
                signs(i) = -1
            end if
        end do
        
    end function
    
    subroutine get_stress(elements, stress, phi)
        implicit none
        type(sphere), dimension(:), intent(in) :: elements
        real, intent(in) :: phi  ! porosity
        real, dimension(3,3), intent(out) :: stress
        real :: v
        integer :: i
        
        !! reset stress at each step before calling the subroutines 
        !! calculate_contact_force and calculate_bond_force.
        v = 0.0
        stress = 0.0
        do i = 1, size(elements)
            v = v + (elements(i)%radius)**3
            stress = stress + elements(i)%stress
        end do
        v = v*4*3.14159/3
        stress = -((1-phi)/v)*stress
    end subroutine
    
    subroutine get_strain(elements, strain)
        implicit none
        type(sphere), dimension(:), intent(in) :: elements
        real, dimension(3,3), intent(out) :: strain
        integer :: N, i
        real(dp), dimension(3) :: v_avg, vel, pos, pos_avg, VX1, VX2, VX3, sigma1, sigma2, sigma3
        real(dp), dimension(3,3) :: XX, sigma, L, U, P, strain_rate
        real(dp) :: x11, x21, x31, x12, x22, x32, x13, x23, x33
        real(dp) :: v1x1, v2x1, v3x1, v1x2, v2x2, v3x2, v1x3, v2x3, v3x3
        
        N = size(elements)
        v_avg = 0.0d0
        pos_avg = 0.0d0
        do i = 1, N
            v_avg = v_avg + elements(i)%linear_velocity
            pos_avg = pos_avg + elements(i)%position
        end do
        v_avg = v_avg/N
        pos_avg = pos_avg/N
        
        x11 = 0.0d0
        x21 = 0.0d0
        x31 = 0.0d0
        
        x12 = 0.0d0
        x22 = 0.0d0
        x32 = 0.0d0
        
        x13 = 0.0d0
        x23 = 0.0d0
        x33 = 0.0d0
        
        v1x1 = 0.0d0
        v2x1 = 0.0d0
        v3x1 = 0.0d0
        
        v1x2 = 0.0d0
        v2x2 = 0.0d0
        v3x2 = 0.0d0
        
        v1x3 = 0.0d0
        v2x3 = 0.0d0
        v3x3 = 0.0d0
        
        do i = 1, N
            pos = elements(i)%position - pos_avg
            vel = elements(i)%linear_velocity - v_avg
            
            x11 = x11 + pos(1)*pos(1)
            x21 = x21 + pos(2)*pos(1)
            x31 = x31 + pos(3)*pos(1)
        
            x12 = x12 + pos(1)*pos(2)
            x22 = x22 + pos(2)*pos(2)
            x32 = x32 + pos(3)*pos(2)
        
            x13 = x13 + pos(1)*pos(3)
            x23 = x23 + pos(2)*pos(3)
            x33 = x33 + pos(3)*pos(3)
        
            v1x1 = v1x1 + vel(1)*pos(1)
            v2x1 = v2x1 + vel(2)*pos(1)
            v3x1 = v3x1 + vel(3)*pos(1)
        
            v1x2 = v1x2 + vel(1)*pos(2)
            v2x2 = v2x2 + vel(2)*pos(2)
            v3x2 = v3x2 + vel(3)*pos(2)
        
            v1x3 = v1x3 + vel(1)*pos(3)
            v2x3 = v2x3 + vel(2)*pos(3)
            v3x3 = v3x3 + vel(3)*pos(3)
        end do
        XX(1,:) = (/x11, x21, x31/) 
        XX(2,:) = (/x12, x22, x32/)
        XX(3,:) = (/x13, x23, x33/)
        
        VX1 = (/v1x1, v1x2, v1x3/) 
        VX2 = (/v2x1, v2x2, v2x3/)
        VX3 = (/v3x1, v3x2, v3x3/)
        
        call lufact(XX, L, U, P)
        
        call solve_lineqn(L, U, P, VX1, sigma1)
        call solve_lineqn(L, U, P, VX2, sigma2)
        call solve_lineqn(L, U, P, VX3, sigma3)
        
        sigma(1, :) = sigma1  
        sigma(2, :) = sigma2
        sigma(3, :) = sigma3
        
        strain_rate = (sigma + transpose(sigma))/2
        
    end subroutine !<<< ToDo: recheck
    
    subroutine get_fracture_connectivity(bonds, bds_bonds, fractured)
        ! Returns TRUE if a parcolating fracture is formed else returns FALSE
        implicit none
        type(bond), dimension(:), intent(inout) :: bonds
        type(boundary_side_bonds), intent(in) :: bds_bonds
        logical, intent(out) :: fractured
        logical :: new
        integer :: ib, nclus, i, ib2, cluster_id
        
        nclus = 0
        do ib = 1, size(bonds)
            if (bonds(ib)%broken) then
                new = .true.
                do i = 1, size(bonds(ib)%nn_bonds)
                    ib2 = bonds(ib)%nn_bonds(i)
                    if((ib2 < ib) .and. (bonds(ib2)%broken)) then
                        bonds(ib)%cluster_no = bonds(ib2)%cluster_no
                        new = .false.
                        exit
                    end if
                end do
                if(new) then
                    nclus = nclus + 1
                    bonds(ib)%cluster_no = nclus
                end if
            end if
        end do
        
        fractured = .false.
        do cluster_id = 1, nclus
            if ((any(bds_bonds%top_side_bonds==cluster_id)) .and.(any(bds_bonds%bottom_side_bonds==cluster_id))) then
                fractured = .true.
                exit
            end if
            if ((any(bds_bonds%right_side_bonds==cluster_id)) .and.(any(bds_bonds%left_side_bonds==cluster_id))) then
                fractured = .true.
                exit
            end if
            if ((any(bds_bonds%front_side_bonds==cluster_id)) .and.(any(bds_bonds%back_side_bonds==cluster_id))) then
                fractured = .true.
                exit
            end if
        end do
        
    end subroutine get_fracture_connectivity
    
    subroutine get_fracture_connectivity2(bonds, bds_bonds, elements, num_parcol_clus, parcolating_clusters, cluster_sizes)
        ! Returns TRUE if a parcolating fracture is formed else returns FALSE
        ! check crack intersections
        implicit none
        type(bond), dimension(:), intent(inout) :: bonds
        type(sphere), dimension(:), intent(in) :: elements
        type(boundary_side_bonds), intent(in) :: bds_bonds
        integer, intent(out) :: num_parcol_clus
        integer, allocatable, intent(out) :: parcolating_clusters(:), cluster_sizes(:)
        integer :: ib, nclus, i, j, cluster_id, iib, jjb
        integer, allocatable :: x(:), a(:)
        integer :: nsite, nsite1, itime, isize, i_el, j_el
        real, dimension(3) :: pos1, pos2, dir, w1, w2, c1, c2
        real :: rad1, rad2, r1, r2, h1, h2, d
        integer, allocatable :: top_side(:), bottom_side(:), left_side(:)
        integer, allocatable :: front_side(:), back_side(:), right_side(:)
        
        !reset cluster no
        do ib = 1, size(bonds)
            bonds(ib)%cluster_no = -1
        end do
        
        nclus = 0
        allocate(cluster_sizes(0))
        do ib = 1, size(bonds)
            if ((bonds(ib)%broken).and. (bonds(ib)%cluster_no .eq. -1)) then
                !new = .true.
                nclus = nclus + 1
                bonds(ib)%cluster_no = nclus
                nsite = 1
                itime = 0
                isize = 0
                x = (/ib/)
         32     itime = itime + 1
                isize = isize + nsite
                nsite1 = 0
                if (allocated(a)) deallocate(a)
                allocate(a(0))
                do i = 1, nsite
                    iib = x(i)
                    i_el = bonds(iib)%bonded_between(1)
                    j_el = bonds(iib)%bonded_between(2)
                    pos1 = elements(i_el)%position
                    rad1 = elements(i_el)%radius
                    pos2 = elements(j_el)%position
                    rad2 = elements(j_el)%radius
                    dir = pos2 - pos1
                    d = length(dir)
                    w1 = dir/d
                    c1 = pos1 + w1*(d + rad1 - rad2)/2
                    r1 = min(rad1,rad2)
                    h1 = r1/4
                    do j = 1, size(bonds(iib)%nn_bonds) 
                        jjb = bonds(iib)%nn_bonds(j)
                        if((bonds(jjb)%broken) .and. (bonds(jjb)%cluster_no .eq. -1)) then 
                            i_el = bonds(jjb)%bonded_between(1)
                            j_el = bonds(jjb)%bonded_between(2)
                            pos1 = elements(i_el)%position
                            rad1 = elements(i_el)%radius
                            pos2 = elements(j_el)%position
                            rad2 = elements(j_el)%radius
                            dir = pos2 - pos1
                            d = length(dir)
                            w2 = dir/d
                            c2 = pos1 + w2*(d + rad1 - rad2)/2
                            r2 = min(rad1,rad2)
                            h2 = r2/4
                            ! check crack intersection
                            if (cylinders_intersect(c1, w1, h1, r1, c2, w2, h2, r2)) then
                                bonds(jjb)%cluster_no = nclus
                                a = (/a,jjb/)
                                nsite1 = nsite1 + 1
                            end if
                        end if
                    end do ! j loop
                end do ! i loop
                if (nsite1 .gt. 0) then
                    nsite = nsite1
                    x = a
                    goto 32
                end if
                cluster_sizes = (/cluster_sizes,isize/)
                !print*,'nclus:', nclus, 'isize:', isize
            end if
        end do ! ib loop
        
        allocate(top_side(0),bottom_side(0),left_side(0),right_side(0),front_side(0),back_side(0))
        do i = 1, size(bds_bonds%top_side_bonds)
            ib = bds_bonds%top_side_bonds(i)
            if (bonds(ib)%cluster_no .ne. -1) then
                top_side = (/top_side,bonds(ib)%cluster_no/)
            end if
        end do
        do i = 1, size(bds_bonds%bottom_side_bonds)
            ib = bds_bonds%bottom_side_bonds(i)
            if (bonds(ib)%cluster_no .ne. -1) then
                bottom_side = (/bottom_side,bonds(ib)%cluster_no/)
            end if
        end do
        do i = 1, size(bds_bonds%left_side_bonds)
            ib = bds_bonds%left_side_bonds(i)
            if (bonds(ib)%cluster_no .ne. -1) then
                left_side = (/left_side,bonds(ib)%cluster_no/)
            end if
        end do
        do i = 1, size(bds_bonds%right_side_bonds)
            ib = bds_bonds%right_side_bonds(i)
            if (bonds(ib)%cluster_no .ne. -1) then
                right_side = (/right_side,bonds(ib)%cluster_no/)
            end if
        end do
        do i = 1, size(bds_bonds%front_side_bonds)
            ib = bds_bonds%front_side_bonds(i)
            if (bonds(ib)%cluster_no .ne. -1) then
                front_side = (/front_side,bonds(ib)%cluster_no/)
            end if
        end do
        do i = 1, size(bds_bonds%back_side_bonds)
            ib = bds_bonds%back_side_bonds(i)
            if (bonds(ib)%cluster_no .ne. -1) then
                back_side = (/back_side,bonds(ib)%cluster_no/)
            end if
        end do
        num_parcol_clus = 0
        allocate(parcolating_clusters(0))
        do cluster_id = 1, nclus
            if ((any(top_side==cluster_id)) .and.(any(bottom_side==cluster_id))) then
                num_parcol_clus = num_parcol_clus + 1
                parcolating_clusters = (/parcolating_clusters, cluster_id/)
            else if ((any(right_side==cluster_id)) .and.(any(left_side==cluster_id))) then
                num_parcol_clus = num_parcol_clus + 1
                parcolating_clusters = (/parcolating_clusters, cluster_id/)
            else if ((any(front_side==cluster_id)) .and.(any(back_side==cluster_id))) then
                num_parcol_clus = num_parcol_clus + 1
                parcolating_clusters = (/parcolating_clusters, cluster_id/)
            end if
        end do
        deallocate(top_side, bottom_side, left_side, right_side, front_side, back_side)
        
    end subroutine get_fracture_connectivity2
    
    subroutine extract_crack_data(bonds, elements, file_name)
        implicit none
        type(bond), dimension(:), intent(in) :: bonds
        type(sphere), dimension(:), intent(in) :: elements
        character(len=50), intent(in) :: file_name
        integer :: ib, i_el, j_el
        real :: pos1(3), pos2(3), w(3), dir(3), c(3), d, r, h, rad1, rad2
        
        print*, 'Writing to file...'
        open(unit=1, file=file_name, status='replace')
        write(1, "(A)")"# cx    cy    cz    wx    wy    wz    r    h    clus_id"
        do ib = 1, size(bonds)
            if (bonds(ib)%broken) then
                i_el = bonds(ib)%bonded_between(1)
                j_el = bonds(ib)%bonded_between(2)
                pos1 = elements(i_el)%position
                rad1 = elements(i_el)%radius
                pos2 = elements(j_el)%position
                rad2 = elements(j_el)%radius
                dir = pos2 - pos1
                d = length(dir)
                w = dir/d
                c = pos1 + w*(d + rad1 - rad2)/2
                r = min(rad1,rad2)
                h = r/4
                write(1,*) c(1), c(2), c(3), w(1), w(2), w(3), r, h, bonds(ib)%cluster_no
            end if
        end do
        close(1)
    end subroutine extract_crack_data

end module dem_core
